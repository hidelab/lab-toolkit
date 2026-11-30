#!/usr/bin/env python3
"""
Convert single-cell count matrices to AnnData (.h5ad).

Supported --format values:
  10x_3p         10x Genomics 3' Gene Expression (Cell Ranger mtx dir or .h5)
  splitseq       SPLiT-seq / Parse Bio–style gene × cell matrices (10x-like mtx,
                 dense/sparse CSV/TSV, or .h5)
  splitseq-zhou  Zhou et al. SPLiT-seq GEO-style gene×cell .txt(.gz) matrices
                 (optional: full AHN Zhou study build via --ahn-zhou)
  multiome       10x Multiome (Gene Expression + ATAC peaks); write RNA/ATAC/both
  rds            Seurat or SingleCellExperiment .rds → h5ad (requires R + anndataR)

Examples:
  python convert_to_h5ad.py --format 10x_3p \\
    --input /path/to/filtered_feature_bc_matrix --output sample.h5ad

  python convert_to_h5ad.py --format splitseq \\
    --input /path/to/DGE_filtered --output sample.h5ad

  python convert_to_h5ad.py --format splitseq-zhou \\
    --input /path/to/GSM*_Sample1*.txt.gz --output sample.h5ad --sample Sample1

  python convert_to_h5ad.py --format rds \\
    --input sample.rds --output sample.h5ad --sample DatasetID

  python convert_to_h5ad.py --format multiome \\
    --input /path/to/filtered_feature_bc_matrix.h5 \\
    --output sample --modality both

  # Prefixed GEO MTX triplet (auto-detected or via --prefix)
  python convert_to_h5ad.py --format multiome \\
    --input /path/to/disouky2026_hip --output disouky --modality both

  python convert_to_h5ad.py --format 10x_3p \\
    --input /path/to/dir --prefix GSE186538_Human_ --output franjic.h5ad

  # All MTX triplets in a folder (one h5ad per prefix)
  python convert_to_h5ad.py --format 10x_3p \\
    --input /path/to/raw_files --output /path/to/out_dir --all-triplets

  # Attach cell metadata to an existing .h5ad (no re-conversion)
  python convert_to_h5ad.py --attach-meta \\
    --input sample.h5ad --cell-meta cell_meta.txt.gz \\
    --output sample_with_meta.h5ad
"""

from __future__ import annotations

import argparse
import gzip
import re
import shutil
import subprocess
import sys
import tempfile
from contextlib import contextmanager
from pathlib import Path
from typing import Iterator, List, Optional, Sequence, Set, Tuple

FORMATS = ("10x_3p", "splitseq", "splitseq-zhou", "multiome", "rds")
HERE = Path(__file__).resolve().parent  # external_datasets/lib
SC_ROOT = HERE.parent
# AHN reference tree may live under old/ after reorg, or at SC_ROOT if restored
_AHN_CANDIDATES = (
    SC_ROOT / "old" / "AHN_project" / "scripts" / "00_convert_zhou.py",
    SC_ROOT / "AHN_project" / "scripts" / "00_convert_zhou.py",
)
DEFAULT_AHN_ZHOU = next((p for p in _AHN_CANDIDATES if p.is_file()), _AHN_CANDIDATES[0])
DEFAULT_RDS_SCRIPT = HERE / "convert_rds.R"

# {p} = filename prefix ("" or e.g. "GSE268609_")
_MTX_NAMES = (
    "{p}matrix.mtx.gz",
    "{p}matrix.mtx",
    "{p}counts.mtx.gz",
    "{p}counts.mtx",
)
_FEAT_NAMES = (
    "{p}features.tsv.gz",
    "{p}features.tsv",
    "{p}genes.tsv.gz",
    "{p}genes.tsv",
    "{p}genes.txt.gz",
    "{p}genes.txt",
)
_BC_NAMES = (
    "{p}barcodes.tsv.gz",
    "{p}barcodes.tsv",
    "{p}barcodes.txt.gz",
    "{p}barcodes.txt",
)


def log(msg: str) -> None:
    print(msg, file=sys.stderr, flush=True)


def require_scanpy():
    try:
        import anndata as ad  # noqa: F401
        import scanpy as sc
    except ImportError as exc:
        raise SystemExit(
            "Missing dependency. Install with:\n"
            "  pip install -r requirements.txt\n"
            f"({exc})"
        ) from exc
    return sc


def _first_existing(directory: Path, patterns: Sequence[str], prefix: str) -> Optional[Path]:
    for pat in patterns:
        p = directory / pat.format(p=prefix)
        if p.is_file():
            return p
    return None


def find_triplet_in_dir(
    directory: Path, prefix: str = ""
) -> Optional[Tuple[Path, Path, Path, str]]:
    """Return (matrix, features, barcodes, prefix) if a complete triplet exists."""
    mx = _first_existing(directory, _MTX_NAMES, prefix)
    if mx is None:
        return None
    ft = _first_existing(directory, _FEAT_NAMES, prefix)
    bc = _first_existing(directory, _BC_NAMES, prefix)
    if ft is None or bc is None:
        return None
    return mx, ft, bc, prefix


def discover_mtx_triplets(directory: Path) -> List[Tuple[Path, Path, Path, str]]:
    """
    Find complete 10x MTX triplets in a directory.

    Supports standard names (prefix '') and GEO-style prefixes
    (e.g. GSE268609_matrix.mtx.gz + matching features/barcodes).
    """
    directory = directory.resolve()
    found: List[Tuple[Path, Path, Path, str]] = []
    seen_mx: Set[Path] = set()

    # Prefer unprefixed Cell Ranger names first
    std = find_triplet_in_dir(directory, "")
    if std is not None:
        found.append(std)
        seen_mx.add(std[0].resolve())

    matrix_suffixes = (
        "matrix.mtx.gz",
        "matrix.mtx",
        "counts.mtx.gz",
        "counts.mtx",
    )
    for mx in sorted(directory.iterdir()):
        if not mx.is_file():
            continue
        name = mx.name
        prefix = None
        for suf in matrix_suffixes:
            if name.endswith(suf):
                prefix = name[: -len(suf)]
                break
        if prefix is None:
            continue
        if mx.resolve() in seen_mx:
            continue
        trip = find_triplet_in_dir(directory, prefix)
        if trip is not None:
            found.append(trip)
            seen_mx.add(trip[0].resolve())
    return found


def resolve_mtx_triplet(
    root: Path,
    prefix: Optional[str] = None,
    matrix: Optional[str] = None,
    features: Optional[str] = None,
    barcodes: Optional[str] = None,
) -> Tuple[Path, Path, Path, Path]:
    """
    Resolve a MTX triplet.

    Returns (matrix, features, barcodes, source_dir).
    Explicit --matrix/--features/--barcodes (relative to root or absolute)
    take precedence; else --prefix; else auto-discover.
    """
    root = root.resolve()
    if root.is_file():
        raise ValueError(f"Expected a directory for mtx input, got file: {root}")

    search_dirs = [
        root,
        root / "filtered_feature_bc_matrix",
        root / "raw_feature_bc_matrix",
        root / "filtered_gene_bc_matrices",
        root / "outs" / "filtered_feature_bc_matrix",
        root / "outs" / "raw_feature_bc_matrix",
        root / "DGE_filtered",
        root / "DGE_unfiltered",
    ]
    if root.is_dir():
        for sub in sorted(root.iterdir()):
            if sub.is_dir() and sub not in search_dirs:
                search_dirs.append(sub)

    # Explicit filenames
    if any(x is not None for x in (matrix, features, barcodes)):
        if not all(x is not None for x in (matrix, features, barcodes)):
            raise ValueError(
                "--matrix, --features, and --barcodes must be provided together"
            )
        if prefix:
            raise ValueError("Use --prefix OR explicit file names, not both")

        def _resolve(name: str) -> Path:
            p = Path(name)
            return p if p.is_absolute() else (root / p)

        mx, ft, bc = _resolve(matrix), _resolve(features), _resolve(barcodes)
        for p in (mx, ft, bc):
            if not p.is_file():
                raise FileNotFoundError(p)
        return mx, ft, bc, root

    # Prefixed or auto
    if prefix is not None:
        for d in search_dirs:
            if not d.is_dir():
                continue
            trip = find_triplet_in_dir(d, prefix)
            if trip is not None:
                mx, ft, bc, _ = trip
                log(
                    f"[10x-mtx] using prefix={prefix!r} in {d}: "
                    f"{mx.name}, {ft.name}, {bc.name}"
                )
                return mx, ft, bc, d
        raise FileNotFoundError(
            f"No complete MTX triplet with prefix {prefix!r} under {root}"
        )

    all_hits: List[Tuple[Path, Path, Path, str, Path]] = []
    for d in search_dirs:
        if not d.is_dir():
            continue
        for trip in discover_mtx_triplets(d):
            mx, ft, bc, pref = trip
            all_hits.append((mx, ft, bc, pref, d))

    if not all_hits:
        raise FileNotFoundError(
            f"No 10x-style MTX triplet found under {root}. "
            "Need matrix.mtx(.gz) + features/genes.tsv(.gz) + barcodes.tsv(.gz), "
            "optionally with a shared prefix (e.g. GSE268609_matrix.mtx.gz). "
            "Or pass --prefix / --matrix --features --barcodes."
        )

    # Prefer unprefixed
    unprefixed = [h for h in all_hits if h[3] == ""]
    if len(unprefixed) == 1:
        mx, ft, bc, pref, d = unprefixed[0]
        return mx, ft, bc, d
    if len(all_hits) == 1:
        mx, ft, bc, pref, d = all_hits[0]
        log(
            f"[10x-mtx] auto-detected prefix={pref!r} in {d}: "
            f"{mx.name}, {ft.name}, {bc.name}"
        )
        return mx, ft, bc, d

    # Multiple complete triplets
    labels = sorted({f"{h[4]}::{h[3]!r}" for h in all_hits})
    raise FileNotFoundError(
        f"Multiple MTX triplets under {root}: {labels}. "
        "Pass --prefix (e.g. GSE268609_), --matrix/--features/--barcodes, "
        "or --all-triplets to convert every pair."
    )


def mtx_search_dirs(root: Path) -> List[Path]:
    root = root.resolve()
    search_dirs = [
        root,
        root / "filtered_feature_bc_matrix",
        root / "raw_feature_bc_matrix",
        root / "filtered_gene_bc_matrices",
        root / "outs" / "filtered_feature_bc_matrix",
        root / "outs" / "raw_feature_bc_matrix",
        root / "DGE_filtered",
        root / "DGE_unfiltered",
        root / "raw_files",
    ]
    if root.is_dir():
        for sub in sorted(root.iterdir()):
            if sub.is_dir() and sub not in search_dirs:
                search_dirs.append(sub)
    return [d for d in search_dirs if d.is_dir()]


def list_all_mtx_triplets(
    root: Path,
) -> List[Tuple[Path, Path, Path, str, Path]]:
    """
    All complete MTX triplets under root (and common subdirs).
    Returns list of (matrix, features, barcodes, prefix, source_dir).
    """
    root = root.resolve()
    if not root.is_dir():
        raise ValueError(f"--all-triplets requires a directory, got: {root}")
    all_hits: List[Tuple[Path, Path, Path, str, Path]] = []
    seen: Set[Path] = set()
    for d in mtx_search_dirs(root):
        for mx, ft, bc, pref in discover_mtx_triplets(d):
            key = mx.resolve()
            if key in seen:
                continue
            seen.add(key)
            all_hits.append((mx, ft, bc, pref, d))
    all_hits.sort(key=lambda h: (str(h[4]), h[3], h[0].name))
    if not all_hits:
        raise FileNotFoundError(f"No complete MTX triplets under {root}")
    return all_hits


def prefix_to_stem(prefix: str) -> str:
    """Turn a file prefix into a safe output stem (e.g. GSM8224155_1c- → GSM8224155_1c)."""
    s = (prefix or "matrix").strip().strip("_-")
    s = re.sub(r"[^\w.\-]+", "_", s)
    return s or "matrix"


def _is_gzip_path(path: Path) -> bool:
    return path.name.endswith(".gz") or path.suffix == ".gz"


def _stage_as_gzip(src: Path, dest: Path) -> None:
    """
    Place src at dest as a .gz file.
    Already-gzipped sources are symlinked (or copied); plain files are gzipped
    into dest so scanpy's read_10x_mtx (which looks for *.gz) succeeds.
    """
    if _is_gzip_path(src):
        try:
            dest.symlink_to(src.resolve())
        except OSError:
            shutil.copy2(src, dest)
        return
    log(f"[10x-mtx] gzip-staging {src.name} → {dest.name}")
    with open(src, "rb") as fin, gzip.open(dest, "wb") as fout:
        shutil.copyfileobj(fin, fout, length=1024 * 1024)


def _stage_features_tsv_gz(features: Path, dest: Path) -> None:
    """
    Stage features/genes as Cell Ranger 3 features.tsv.gz.
    Expands a single-column gene-symbol list to
    (id, symbol, Gene Expression); multi-column tables are passed through
    (gzipped if needed).
    """
    # Peek column count without loading the full table
    open_fn = gzip.open if _is_gzip_path(features) else open
    with open_fn(features, "rt", encoding="utf-8") as fh:
        first = fh.readline()
    n_cols = len(first.rstrip("\n").split("\t"))

    if n_cols >= 2:
        _stage_as_gzip(features, dest)
        return

    log(
        f"[10x-mtx] expanding single-column {features.name} "
        "→ features.tsv.gz (id, symbol, Gene Expression)"
    )
    # Stream line-by-line to avoid holding the full gene list twice
    with open_fn(features, "rt", encoding="utf-8") as fin, gzip.open(
        dest, "wt", encoding="utf-8"
    ) as fout:
        for line in fin:
            gene = line.rstrip("\n").split("\t")[0].strip().strip('"')
            if not gene:
                continue
            fout.write(f"{gene}\t{gene}\tGene Expression\n")


@contextmanager
def staged_10x_mtx_dir(
    matrix: Path, features: Path, barcodes: Path
) -> Iterator[Path]:
    """
    Stage a MTX triplet under standard Cell Ranger *.gz names for
    scanpy.read_10x_mtx (recent scanpy looks for matrix.mtx.gz /
    features.tsv.gz / barcodes.tsv.gz and may not fall back to uncompressed).

    Uncompressed inputs are gzipped into the temp dir; single-column gene
    lists are expanded to 3-column features.tsv.gz.
    """
    with tempfile.TemporaryDirectory(prefix="sc_to_h5ad_mtx_") as tmp:
        tmp_path = Path(tmp)
        _stage_as_gzip(matrix, tmp_path / "matrix.mtx.gz")
        _stage_features_tsv_gz(features, tmp_path / "features.tsv.gz")
        _stage_as_gzip(barcodes, tmp_path / "barcodes.tsv.gz")
        yield tmp_path


def find_10x_mtx_dir(root: Path, **triplet_kwargs) -> Path:
    """
    Resolve a Cell Ranger–style matrix directory (or stage a prefixed triplet).

    For callers that only need a directory path with standard names, prefer
    resolve_mtx_triplet + staged_10x_mtx_dir. This helper returns a real dir
    only when files already use standard names; otherwise raises — use
    read_10x_mtx which stages automatically.
    """
    mx, ft, bc, src_dir = resolve_mtx_triplet(root, **triplet_kwargs)
    # If already standard names in place, return that directory
    if mx.name in ("matrix.mtx", "matrix.mtx.gz") and ft.parent == mx.parent:
        return mx.parent
    raise FileNotFoundError(
        f"Prefixed triplet in {src_dir} needs staging; use read_10x_mtx()."
    )


def find_10x_h5(root: Path) -> Path:
    root = root.resolve()
    if root.is_file() and root.suffix == ".h5":
        return root
    if not root.is_dir():
        raise FileNotFoundError(f"Not a file or directory: {root}")
    preferred = [
        "filtered_feature_bc_matrix.h5",
        "raw_feature_bc_matrix.h5",
        "filtered_gene_bc_matrices.h5",
    ]
    for name in preferred:
        p = root / name
        if p.is_file():
            return p
        p2 = root / "outs" / name
        if p2.is_file():
            return p2
    hits = sorted(root.rglob("*.h5"))
    # Prefer filtered feature matrices
    for p in hits:
        if "filtered_feature_bc_matrix" in p.name:
            return p
    if hits:
        return hits[0]
    raise FileNotFoundError(f"No .h5 matrix found under {root}")


def read_10x_mtx(
    path: Path,
    var_names: str = "gene_symbols",
    prefix: Optional[str] = None,
    matrix: Optional[str] = None,
    features: Optional[str] = None,
    barcodes: Optional[str] = None,
):
    sc = require_scanpy()
    mx, ft, bc, src = resolve_mtx_triplet(
        path, prefix=prefix, matrix=matrix, features=features, barcodes=barcodes
    )
    log(f"[10x-mtx] reading {mx.name} + {ft.name} + {bc.name} from {src}")
    with staged_10x_mtx_dir(mx, ft, bc) as mtx_dir:
        adata = sc.read_10x_mtx(mtx_dir, var_names=var_names, cache=False)
    adata.var_names_make_unique()
    return adata


def read_10x_h5(path: Path, genome: Optional[str] = None, gex_only: bool = False):
    sc = require_scanpy()
    h5 = find_10x_h5(path)
    log(f"[10x-h5] reading {h5}")
    # scanpy API: gex_only filters to Gene Expression for multiome/feature barcoding
    kwargs = {}
    if genome:
        kwargs["genome"] = genome
    try:
        adata = sc.read_10x_h5(h5, gex_only=gex_only, **kwargs)
    except TypeError:
        # older scanpy without gex_only
        adata = sc.read_10x_h5(h5, **kwargs)
    adata.var_names_make_unique()
    return adata


def detect_10x_input(
    path: Path,
    prefix: Optional[str] = None,
    matrix: Optional[str] = None,
    features: Optional[str] = None,
    barcodes: Optional[str] = None,
) -> str:
    """Return 'h5', 'mtx', or 'table'."""
    path = path.resolve()
    if path.is_file() and path.suffix == ".h5":
        return "h5"
    if path.is_file() and (
        path.suffix in {".csv", ".tsv", ".txt"}
        or str(path).endswith((".csv.gz", ".tsv.gz", ".txt.gz"))
    ):
        return "table"

    # Explicit MTX args → always mtx
    if matrix or features or barcodes or prefix is not None:
        resolve_mtx_triplet(
            path, prefix=prefix, matrix=matrix, features=features, barcodes=barcodes
        )
        return "mtx"

    has_mtx = False
    try:
        resolve_mtx_triplet(path)
        has_mtx = True
    except FileNotFoundError:
        pass

    has_h5 = False
    try:
        find_10x_h5(path)
        has_h5 = True
    except FileNotFoundError:
        pass

    if has_mtx and not has_h5:
        return "mtx"
    if has_h5 and not has_mtx:
        return "h5"
    if has_mtx and has_h5:
        # Prefer mtx when the path itself looks like a matrix folder / has mtx files
        if path.name.endswith("_matrix") or "feature_bc_matrix" in path.name:
            return "mtx"
        if any(path.glob("*matrix.mtx*")):
            return "mtx"
        return "h5"
    raise FileNotFoundError(
        f"No 10x mtx triplet or .h5 under {path}"
    )


def convert_10x_3p(
    input_path: Path,
    genome: Optional[str] = None,
    var_names: str = "gene_symbols",
    prefix: Optional[str] = None,
    matrix: Optional[str] = None,
    features: Optional[str] = None,
    barcodes: Optional[str] = None,
):
    kind = detect_10x_input(
        input_path,
        prefix=prefix,
        matrix=matrix,
        features=features,
        barcodes=barcodes,
    )
    if kind == "h5":
        return read_10x_h5(input_path, genome=genome, gex_only=True)
    if kind == "table":
        return read_gene_cell_table(input_path)
    return read_10x_mtx(
        input_path,
        var_names=var_names,
        prefix=prefix,
        matrix=matrix,
        features=features,
        barcodes=barcodes,
    )


def read_gene_cell_table(path: Path):
    """
    Dense/sparse-ish gene × cell or cell × gene table (CSV/TSV).
    Heuristic: if first column looks like gene IDs and there are many columns,
    treat rows as genes; if first dim is barcodes (ACGT), treat rows as cells.
    """
    import anndata as ad
    import pandas as pd
    from scipy import sparse

    path = path.resolve()
    log(f"[table] reading {path}")
    compression = "gzip" if str(path).endswith(".gz") else None
    sep = "\t" if ".tsv" in path.name.lower() or ".txt" in path.name.lower() else ","
    df = pd.read_csv(path, sep=sep, compression=compression, index_col=0)

    def looks_like_barcode(x: str) -> bool:
        s = str(x).split("-")[0].upper()
        return 8 <= len(s) <= 30 and set(s) <= set("ACGTN")

    row_bc_frac = (
        sum(looks_like_barcode(i) for i in df.index[: min(50, len(df))])
        / max(1, min(50, len(df)))
    )
    col_bc_frac = (
        sum(looks_like_barcode(c) for c in df.columns[: min(50, len(df.columns))])
        / max(1, min(50, len(df.columns)))
    )

    # AnnData wants cells × genes
    if col_bc_frac > row_bc_frac and col_bc_frac >= 0.5:
        # genes × cells
        mat = sparse.csr_matrix(df.to_numpy().T)
        adata = ad.AnnData(mat)
        adata.obs_names = df.columns.astype(str)
        adata.var_names = df.index.astype(str)
    elif row_bc_frac >= 0.5:
        # cells × genes
        mat = sparse.csr_matrix(df.to_numpy())
        adata = ad.AnnData(mat)
        adata.obs_names = df.index.astype(str)
        adata.var_names = df.columns.astype(str)
    else:
        # default: assume genes × cells (common for SPLiT-seq / Parse exports)
        log("[table] assuming genes × cells (rows=genes, cols=cells)")
        mat = sparse.csr_matrix(df.to_numpy().T)
        adata = ad.AnnData(mat)
        adata.obs_names = df.columns.astype(str)
        adata.var_names = df.index.astype(str)

    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    return adata


def convert_splitseq(
    input_path: Path,
    genome: Optional[str] = None,
    prefix: Optional[str] = None,
    matrix: Optional[str] = None,
    features: Optional[str] = None,
    barcodes: Optional[str] = None,
):
    """
    SPLiT-seq / Parse Bio style:
      - 10x-like mtx directory (DGE_filtered, etc.), including prefixed GEO names
      - .h5
      - gene × cell CSV/TSV
    """
    path = input_path.resolve()
    if path.is_file() and (
        path.suffix in {".csv", ".tsv", ".txt"}
        or str(path).endswith((".csv.gz", ".tsv.gz", ".txt.gz"))
    ):
        adata = read_gene_cell_table(path)
    else:
        try:
            kind = detect_10x_input(
                path,
                prefix=prefix,
                matrix=matrix,
                features=features,
                barcodes=barcodes,
            )
        except FileNotFoundError:
            tables = list(path.glob("*.csv")) + list(path.glob("*.tsv"))
            tables += list(path.glob("*.csv.gz")) + list(path.glob("*.tsv.gz"))
            if not tables:
                raise
            adata = read_gene_cell_table(tables[0])
        else:
            if kind == "h5":
                adata = read_10x_h5(path, genome=genome, gex_only=True)
            elif kind == "table":
                adata = read_gene_cell_table(path)
            else:
                adata = read_10x_mtx(
                    path,
                    prefix=prefix,
                    matrix=matrix,
                    features=features,
                    barcodes=barcodes,
                )

    adata.uns["chemistry"] = "splitseq"
    return adata


def _zhou_open(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt", encoding="utf-8")


def read_zhou_header(path: Path):
    """
    Zhou / SPLiT-seq GEO matrix header:
      tab- or space-separated; optional leading GENE token; rest = barcodes.
    """
    with _zhou_open(path) as fh:
        line = fh.readline().rstrip("\r\n")
    sep = "\t" if "\t" in line else " "
    toks = [t.strip('"') for t in line.split(sep) if t != ""]
    if toks and toks[0].upper() == "GENE":
        toks = toks[1:]
    return sep, toks


def read_zhou_geo_matrix(
    path: Path,
    keep_barcodes: Optional[Set[str]] = None,
):
    """
    Read one Zhou-style gene × cell count table into AnnData (cells × genes).
    Matches the text format used by AHN 00_convert_zhou.py / GEO GSE185277 etc.
    """
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    path = path.resolve()
    log(f"[splitseq-zhou] reading {path}")
    sep, barcodes = read_zhou_header(path)
    if len(set(barcodes)) != len(barcodes):
        raise ValueError(f"{path.name}: duplicated barcodes in header")

    if keep_barcodes is not None:
        cols = [i for i, b in enumerate(barcodes) if b in keep_barcodes]
        if not cols:
            raise ValueError(
                f"{path.name}: none of {len(keep_barcodes)} keep-barcodes found "
                f"in file header ({len(barcodes)} barcodes)"
            )
        use_barcodes = [barcodes[i] for i in cols]
        usecols = [0] + [i + 1 for i in cols]
    else:
        use_barcodes = barcodes
        usecols = None

    df = pd.read_csv(
        path,
        sep=sep,
        header=None,
        skiprows=1,
        usecols=usecols,
        quotechar='"',
        compression="gzip" if str(path).endswith(".gz") else None,
        engine="c",
    )
    genes = df.iloc[:, 0].astype(str).str.strip('"').to_numpy()
    if len(set(genes)) != len(genes):
        raise ValueError(f"{path.name}: duplicated gene symbols")
    mat = sp.csr_matrix(df.iloc[:, 1:].to_numpy(dtype=np.int32).T)
    if mat.shape != (len(use_barcodes), len(genes)):
        raise ValueError(
            f"{path.name}: shape mismatch matrix {mat.shape} vs "
            f"barcodes {len(use_barcodes)} genes {len(genes)}"
        )
    adata = ad.AnnData(X=mat)
    adata.obs_names = pd.Index(use_barcodes, name="barcode")
    adata.var_names = pd.Index(genes, name="gene")
    adata.obs["barcode_original"] = use_barcodes
    adata.uns["chemistry"] = "splitseq-zhou"
    adata.uns["zhou_source_file"] = path.name
    log(f"[splitseq-zhou] {adata.n_obs} cells × {adata.n_vars} genes from {path.name}")
    return adata


def load_barcode_keep_list(path: Optional[Path]) -> Optional[Set[str]]:
    if path is None:
        return None
    path = path.resolve()
    keep: Set[str] = set()
    with open(path, encoding="utf-8") as fh:
        header = fh.readline()
        # allow Zhou_cell_meta.csv with cellID column, or plain one-column list
        if "cellID" in header or "barcode" in header.lower() or "," in header:
            import pandas as pd

            fh.seek(0)
            df = pd.read_csv(path, dtype=str)
            for col in ("cellID", "barcode", "Barcode", "cell_id"):
                if col in df.columns:
                    keep.update(df[col].dropna().astype(str))
                    break
            else:
                keep.update(df.iloc[:, 0].dropna().astype(str))
        else:
            keep.add(header.strip().strip('"'))
            for line in fh:
                line = line.strip().strip('"')
                if line:
                    keep.add(line)
    log(f"[splitseq-zhou] keep-barcodes: {len(keep)} from {path}")
    return keep


def collect_zhou_files(input_path: Path) -> List[Path]:
    path = input_path.resolve()
    if path.is_file():
        return [path]
    files = sorted(path.glob("*.txt.gz")) + sorted(path.glob("*.txt"))
    files += sorted(path.glob("GSE*/*.txt.gz"))
    # de-dup preserving order
    seen = set()
    out: List[Path] = []
    for f in files:
        if f not in seen and f.is_file():
            seen.add(f)
            out.append(f)
    if not out:
        raise FileNotFoundError(
            f"No Zhou-style .txt/.txt.gz matrices under {path}"
        )
    return out


def convert_splitseq_zhou(
    input_path: Path,
    keep_barcodes: Optional[Set[str]] = None,
    sample: Optional[str] = None,
):
    """
    Convert Zhou SPLiT-seq GEO matrix file(s) to one AnnData.
    Multiple files → union of genes, vstack cells (zeros for missing genes).
    """
    try:
        import anndata as ad
        import numpy as np
        import pandas as pd
        import scipy.sparse as sp
    except ImportError as exc:
        raise SystemExit(
            "Missing dependency. Install with:\n"
            "  pip install -r requirements.txt\n"
            f"({exc})"
        ) from exc

    files = collect_zhou_files(input_path)
    if len(files) == 1:
        adata = read_zhou_geo_matrix(files[0], keep_barcodes=keep_barcodes)
        if sample:
            adata.obs["sample"] = sample
            adata.obs["source_dataset"] = sample
        return adata

    log(f"[splitseq-zhou] combining {len(files)} files")
    pieces = [read_zhou_geo_matrix(f, keep_barcodes=keep_barcodes) for f in files]
    all_genes = np.array(sorted(set().union(*[set(a.var_names) for a in pieces])))
    gidx = {g: i for i, g in enumerate(all_genes)}
    n_files_with = np.zeros(len(all_genes), dtype=int)
    blocks = []
    obs_frames = []
    for a in pieces:
        m = np.array([gidx[g] for g in a.var_names])
        n_files_with[m] += 1
        X = a.X.tocsr()
        Y = sp.csr_matrix((X.data, m[X.indices], X.indptr), shape=(X.shape[0], len(all_genes)))
        Y.sort_indices()
        blocks.append(Y.astype(np.int32))
        obs = a.obs.copy()
        obs["zhou_source_file"] = a.uns.get("zhou_source_file", "")
        obs_frames.append(obs)

    X = sp.vstack(blocks, format="csr").astype(np.int32)
    obs = pd.concat(obs_frames, axis=0)
    # make unique obs names if barcodes collide across files
    if not obs.index.is_unique:
        obs.index = pd.Index(
            [f"{b}_{i}" for i, b in enumerate(obs.index.astype(str))],
            name="barcode",
        )
    var = pd.DataFrame(
        {"n_files_with_gene": n_files_with},
        index=pd.Index(all_genes, name="gene"),
    )
    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.uns["chemistry"] = "splitseq-zhou"
    if sample:
        adata.obs["sample"] = sample
        adata.obs["source_dataset"] = sample
    return adata


def convert_rds(
    input_path: Path,
    output: Path,
    sample: str,
    assay: str = "RNA",
    overwrite: bool = True,
    rscript: str = "Rscript",
    r_script: Optional[Path] = None,
) -> int:
    """Shell out to convert_rds.R (Seurat / SCE → h5ad)."""
    script = Path(r_script) if r_script else DEFAULT_RDS_SCRIPT
    if not script.is_file():
        raise FileNotFoundError(f"R converter not found: {script}")
    if shutil.which(rscript) is None:
        raise SystemExit(
            f"'{rscript}' not found on PATH. Install R and ensure Rscript is available."
        )
    out = output if output.suffix == ".h5ad" else output.with_suffix(".h5ad")
    out.parent.mkdir(parents=True, exist_ok=True)
    cmd = [rscript, str(script), str(input_path), sample, str(out), assay]
    if overwrite:
        cmd.append("--overwrite")
    log(f"[rds] running: {' '.join(cmd)}")
    proc = subprocess.run(cmd, check=False)
    return proc.returncode


def run_ahn_zhou(extra_args: Sequence[str], zhou_script: Optional[Path] = None) -> int:
    """Delegate to bundled AHN 00_convert_zhou.py for the full study build."""
    script = Path(zhou_script) if zhou_script else DEFAULT_AHN_ZHOU
    if not script.is_file():
        raise FileNotFoundError(
            f"AHN Zhou script not found: {script}. "
            "Clone AHN_project under external_datasets/ or pass --ahn-zhou-script."
        )
    cmd = [sys.executable, str(script), *extra_args]
    log(f"[splitseq-zhou/ahn] running: {' '.join(cmd)}")
    return subprocess.run(cmd, check=False).returncode


def split_multiome(adata):
    """Split a combined multiome AnnData into RNA and ATAC."""
    if "feature_types" not in adata.var.columns:
        # Already GEX-only or nonstandard — treat all as RNA
        log("[multiome] no feature_types column; treating all features as RNA")
        rna = adata.copy()
        rna.uns["modality"] = "Gene Expression"
        return rna, None

    ftypes = adata.var["feature_types"].astype(str)
    rna_mask = ftypes.str.contains("Gene Expression", case=False, na=False)
    atac_mask = ftypes.str.contains("Peak", case=False, na=False) | ftypes.str.contains(
        "ATAC", case=False, na=False
    )

    rna = atac = None
    if rna_mask.any():
        rna = adata[:, rna_mask].copy()
        rna.var_names_make_unique()
        rna.uns["modality"] = "Gene Expression"
        log(f"[multiome] RNA: {rna.n_obs} cells × {rna.n_vars} genes")
    if atac_mask.any():
        atac = adata[:, atac_mask].copy()
        atac.var_names_make_unique()
        atac.uns["modality"] = "Peaks"
        log(f"[multiome] ATAC: {atac.n_obs} cells × {atac.n_vars} peaks")
    if rna is None and atac is None:
        raise ValueError(
            "Multiome matrix has feature_types but none matched "
            "'Gene Expression' or 'Peaks'/'ATAC'."
        )
    return rna, atac


def convert_multiome(
    input_path: Path,
    modality: str = "both",
    genome: Optional[str] = None,
    prefix: Optional[str] = None,
    matrix: Optional[str] = None,
    features: Optional[str] = None,
    barcodes: Optional[str] = None,
):
    path = input_path.resolve()
    mtx_kwargs = dict(
        prefix=prefix, matrix=matrix, features=features, barcodes=barcodes
    )
    # Prefer h5 for multiome unless explicit mtx args; else fall back to mtx
    # (including auto-detected GEO prefixes like GSE268609_).
    force_mtx = bool(matrix or features or barcodes or prefix is not None)
    adata = None
    if not force_mtx:
        try:
            adata = read_10x_h5(path, genome=genome, gex_only=False)
        except FileNotFoundError:
            adata = None
    if adata is None:
        adata = read_10x_mtx(path, **mtx_kwargs)

    rna, atac = split_multiome(adata)
    modality = modality.lower()
    if modality in ("rna", "gex", "gene_expression"):
        if rna is None:
            raise ValueError("No Gene Expression features found")
        return {"rna": rna}
    if modality in ("atac", "peaks"):
        if atac is None:
            raise ValueError("No ATAC/Peaks features found")
        return {"atac": atac}
    if modality == "both":
        out = {}
        if rna is not None:
            out["rna"] = rna
        if atac is not None:
            out["atac"] = atac
        return out
    raise ValueError(f"Unknown --modality {modality!r} (use rna|atac|both)")


def annotate(adata, sample: Optional[str], source_format: str, input_path: Path):
    adata.uns["conversion"] = {
        "source_format": source_format,
        "source_path": str(input_path.resolve()),
        "tool": "lab-toolkit/external_datasets",
    }
    if sample:
        adata.obs["sample"] = sample
        adata.uns["sample"] = sample
    return adata


_META_INDEX_CANDIDATES = (
    "cell_name",
    "cellID",
    "cell_id",
    "CellID",
    "barcode",
    "Barcode",
    "barcodes",
    "cell",
)


def load_cell_meta_table(
    path: Path,
    index_col: Optional[str] = None,
) -> "pd.DataFrame":
    """
    Load a cell-level metadata table (tsv/csv, optionally .gz).
    Index = cell barcodes. index_col selects the barcode column; if omitted,
    uses a known name or the first column.
    """
    import pandas as pd

    path = path.resolve()
    if not path.is_file():
        raise FileNotFoundError(path)

    name = path.name.lower()
    # sniff delimiter from extension / first line
    if ".csv" in name:
        sep = ","
    elif ".tsv" in name or ".txt" in name:
        sep = "\t"
    else:
        sep = "\t"

    df = pd.read_csv(path, sep=sep, dtype=str, compression="infer")
    if df.shape[1] == 1 and sep == "\t":
        # retry as csv if single column from wrong sep
        df_csv = pd.read_csv(path, sep=",", dtype=str, compression="infer")
        if df_csv.shape[1] > 1:
            df = df_csv

    if index_col is not None:
        if index_col not in df.columns:
            raise ValueError(
                f"--cell-meta-index {index_col!r} not in columns: "
                f"{list(df.columns)}"
            )
        key = index_col
    else:
        key = None
        for cand in _META_INDEX_CANDIDATES:
            if cand in df.columns:
                key = cand
                break
        if key is None:
            key = df.columns[0]
            log(f"[attach-meta] using first column as barcode index: {key!r}")
        else:
            log(f"[attach-meta] using barcode column: {key!r}")

    df = df.set_index(key)
    df.index = df.index.astype(str)
    if df.index.duplicated().any():
        n_dup = int(df.index.duplicated().sum())
        log(f"[attach-meta] WARNING: {n_dup} duplicated barcode(s); keeping last")
        df = df[~df.index.duplicated(keep="last")]
    return df


def align_meta_index_to_obs(
    meta_index: "pd.Index",
    obs_names: "pd.Index",
    *,
    barcode_suffix: Optional[str] = None,
    strip_barcode_suffix: Optional[str] = None,
) -> "pd.Index":
    """
    Return a reindexed meta index aligned toward obs_names barcodes.
    Applies optional strip/add of a suffix (commonly '-1' from scanpy 10x).
    """
    import pandas as pd

    idx = pd.Index(meta_index.astype(str))
    obs = pd.Index(obs_names.astype(str))

    if strip_barcode_suffix:
        suf = strip_barcode_suffix
        idx = pd.Index(
            [x[: -len(suf)] if x.endswith(suf) else x for x in idx]
        )

    if barcode_suffix is not None:
        suf = barcode_suffix
        # only append if obs look like they have the suffix and meta does not
        obs_has = obs.str.endswith(suf).mean() > 0.5 if len(obs) else False
        meta_has = idx.str.endswith(suf).mean() > 0.5 if len(idx) else False
        if obs_has and not meta_has:
            idx = pd.Index([f"{x}{suf}" for x in idx])
        elif meta_has and not obs_has and barcode_suffix:
            # user forced suffix but obs lack it — strip from meta instead
            idx = pd.Index(
                [x[: -len(suf)] if x.endswith(suf) else x for x in idx]
            )
    else:
        # auto: if obs mostly end with -1 and meta does not, append -1
        for suf in ("-1",):
            obs_has = float(obs.str.endswith(suf).mean()) if len(obs) else 0.0
            meta_has = float(idx.str.endswith(suf).mean()) if len(idx) else 0.0
            if obs_has > 0.8 and meta_has < 0.2:
                log(f"[attach-meta] auto-appending barcode suffix {suf!r}")
                idx = pd.Index([f"{x}{suf}" for x in idx])
                break
            if meta_has > 0.8 and obs_has < 0.2:
                log(f"[attach-meta] auto-stripping barcode suffix {suf!r}")
                idx = pd.Index(
                    [x[: -len(suf)] if x.endswith(suf) else x for x in idx]
                )
                break
    return idx


def attach_meta_to_adata(
    adata,
    meta: "pd.DataFrame",
    *,
    how: str = "left",
    require_full_overlap: bool = False,
    barcode_suffix: Optional[str] = None,
    strip_barcode_suffix: Optional[str] = None,
):
    """Join cell metadata into adata.obs. Returns adata."""
    import pandas as pd

    how = how.lower()
    if how not in ("left", "inner"):
        raise ValueError(f"--how must be left|inner, got {how!r}")

    aligned = align_meta_index_to_obs(
        meta.index,
        adata.obs_names,
        barcode_suffix=barcode_suffix,
        strip_barcode_suffix=strip_barcode_suffix,
    )
    meta = meta.copy()
    meta.index = aligned

    obs = pd.Index(adata.obs_names.astype(str))
    n_overlap = int(obs.isin(meta.index).sum())
    log(
        f"[attach-meta] cells={adata.n_obs} meta_rows={meta.shape[0]} "
        f"overlap={n_overlap}"
    )
    if n_overlap == 0:
        raise ValueError(
            "No overlapping barcodes between h5ad obs_names and cell-meta. "
            "Check --cell-meta-index / barcode suffixes "
            "(--barcode-suffix / --strip-barcode-suffix)."
        )
    if require_full_overlap and n_overlap < adata.n_obs:
        missing = adata.n_obs - n_overlap
        raise ValueError(
            f"--require-full-overlap: {missing} cell(s) in h5ad missing from meta"
        )
    if n_overlap < adata.n_obs:
        log(
            f"[attach-meta] WARNING: {adata.n_obs - n_overlap} cell(s) "
            "have no meta row (will be NaN on left join)"
        )

    overlap_cols = [c for c in meta.columns if c in adata.obs.columns]
    if overlap_cols:
        log(f"[attach-meta] replacing existing obs columns: {overlap_cols}")
        adata.obs = adata.obs.drop(columns=overlap_cols)

    if how == "inner":
        keep = obs.isin(meta.index)
        n_drop = int((~keep).sum())
        if n_drop:
            log(f"[attach-meta] inner join: dropping {n_drop} cell(s)")
            adata = adata[keep].copy()

    adata.obs = adata.obs.join(meta, how="left")
    prev = adata.uns.get("conversion", {})
    if not isinstance(prev, dict):
        prev = {}
    prev = dict(prev)
    prev["cell_meta_attached"] = True
    prev["cell_meta_overlap"] = n_overlap
    adata.uns["conversion"] = prev
    return adata


def attach_meta_cli(
    h5ad_path: Path,
    meta_path: Path,
    output: Path,
    *,
    index_col: Optional[str] = None,
    how: str = "left",
    require_full_overlap: bool = False,
    barcode_suffix: Optional[str] = None,
    strip_barcode_suffix: Optional[str] = None,
    overwrite: bool = False,
) -> int:
    """Attach metadata to an existing .h5ad and write output."""
    import anndata as ad

    h5ad_path = h5ad_path.resolve()
    output = output.resolve()
    if not h5ad_path.is_file():
        log(f"ERROR: --input must be an existing .h5ad file, got: {h5ad_path}")
        return 1
    if h5ad_path.suffix != ".h5ad":
        log(f"ERROR: --attach-meta expects a .h5ad --input, got: {h5ad_path}")
        return 1
    if output.exists() and output.resolve() != h5ad_path and not overwrite:
        log(f"ERROR: output exists (pass --overwrite): {output}")
        return 1
    if output.resolve() == h5ad_path and not overwrite:
        log("ERROR: in-place update requires --overwrite")
        return 1

    log(f"[attach-meta] reading {h5ad_path}")
    try:
        adata = ad.read_h5ad(h5ad_path)
        meta = load_cell_meta_table(meta_path, index_col=index_col)
        adata = attach_meta_to_adata(
            adata,
            meta,
            how=how,
            require_full_overlap=require_full_overlap,
            barcode_suffix=barcode_suffix,
            strip_barcode_suffix=strip_barcode_suffix,
        )
    except (ValueError, FileNotFoundError) as exc:
        log(f"ERROR: {exc}")
        return 1
    write_h5ad(adata, output)
    return 0


def write_h5ad(adata, output: Path) -> None:
    output = output.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    log(f"[write] {output} ({adata.n_obs} cells × {adata.n_vars} features)")
    adata.write_h5ad(output, compression="gzip")


def convert_all_triplets(
    fmt: str,
    input_dir: Path,
    output_dir: Path,
    *,
    modality: str = "both",
    genome: Optional[str] = None,
    var_names: str = "gene_symbols",
    sample: Optional[str] = None,
) -> int:
    """
    Convert every complete MTX triplet under input_dir.
    Writes one (or rna/atac) h5ad per prefix into output_dir.
    """
    if fmt not in ("10x_3p", "splitseq", "multiome"):
        log(
            f"ERROR: --all-triplets only supports 10x_3p, splitseq, multiome "
            f"(not {fmt})"
        )
        return 1

    trips = list_all_mtx_triplets(input_dir)
    output_dir = output_dir.resolve()
    # If user passed a .h5ad path, use its stem parent as directory
    if output_dir.suffix == ".h5ad":
        output_dir = output_dir.parent / output_dir.stem
    output_dir.mkdir(parents=True, exist_ok=True)

    log(f"[all-triplets] found {len(trips)} MTX triplet(s) under {input_dir}")
    n_ok = 0
    n_fail = 0
    for mx, ft, bc, pref, src in trips:
        stem = prefix_to_stem(pref)
        sample_id = sample or stem
        log(
            f"[all-triplets] ({n_ok + n_fail + 1}/{len(trips)}) "
            f"prefix={pref!r} → stem={stem}"
        )
        try:
            if fmt == "multiome":
                parts = convert_multiome(
                    src,
                    modality=modality,
                    genome=genome,
                    prefix=pref,
                )
                if len(parts) == 1:
                    key, adata = next(iter(parts.items()))
                    annotate(adata, sample_id, fmt, mx)
                    write_h5ad(adata, output_dir / f"{stem}.h5ad")
                else:
                    for key, adata in parts.items():
                        annotate(adata, sample_id, fmt, mx)
                        write_h5ad(adata, output_dir / f"{stem}_{key}.h5ad")
            elif fmt == "splitseq":
                adata = convert_splitseq(
                    src, genome=genome, prefix=pref
                )
                annotate(adata, sample_id, fmt, mx)
                write_h5ad(adata, output_dir / f"{stem}.h5ad")
            else:  # 10x_3p
                adata = convert_10x_3p(
                    src,
                    genome=genome,
                    var_names=var_names,
                    prefix=pref,
                )
                annotate(adata, sample_id, fmt, mx)
                write_h5ad(adata, output_dir / f"{stem}.h5ad")
            n_ok += 1
        except Exception as exc:
            n_fail += 1
            log(f"[all-triplets] FAILED prefix={pref!r}: {exc}")

    log(f"[all-triplets] done: ok={n_ok} failed={n_fail} outdir={output_dir}")
    return 0 if n_fail == 0 else 1


def build_argparser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--format",
        required=False,
        default=None,
        choices=FORMATS,
        help="Input assay / chemistry format (not required with --attach-meta)",
    )
    p.add_argument(
        "--attach-meta",
        action="store_true",
        help=(
            "Attach a cell-metadata table to an existing .h5ad (--input). "
            "Requires --cell-meta. Does not convert matrices. "
            "In-place write needs --overwrite."
        ),
    )
    p.add_argument(
        "--input",
        default=None,
        type=Path,
        help=(
            "Matrix directory, .h5, gene×cell table, Zhou .txt.gz, or .rds. "
            "Not required with --format splitseq-zhou --ahn-zhou."
        ),
    )
    p.add_argument(
        "--output",
        default=None,
        type=Path,
        help=(
            "Output .h5ad path. For multiome --modality both, this is a prefix: "
            "writes <output>_rna.h5ad and <output>_atac.h5ad. "
            "Not required with --ahn-zhou (AHN script manages its own --out-dir)."
        ),
    )
    p.add_argument(
        "--modality",
        default="both",
        choices=["rna", "atac", "both", "gex", "peaks"],
        help="Multiome only: which modality to write (default: both)",
    )
    p.add_argument(
        "--genome",
        default=None,
        help="Optional genome key for legacy 10x .h5 files (e.g. GRCh38)",
    )
    p.add_argument(
        "--sample",
        default=None,
        help=(
            "Sample / dataset ID (obs['sample'], and for rds: source_dataset). "
            "Required for --format rds."
        ),
    )
    p.add_argument(
        "--var-names",
        default="gene_symbols",
        choices=["gene_symbols", "gene_ids"],
        help="For mtx inputs: use gene symbols or IDs as var_names",
    )
    p.add_argument(
        "--prefix",
        default=None,
        help=(
            "Shared filename prefix for MTX triplet, e.g. GSE268609_ "
            "(looks for {prefix}matrix.mtx.gz + features + barcodes). "
            "If omitted, auto-detect when exactly one complete triplet exists."
        ),
    )
    p.add_argument(
        "--matrix",
        default=None,
        help="Explicit matrix.mtx(.gz) path/name (use with --features and --barcodes)",
    )
    p.add_argument(
        "--features",
        default=None,
        help="Explicit features/genes.tsv(.gz) path/name",
    )
    p.add_argument(
        "--barcodes",
        default=None,
        help="Explicit barcodes.tsv(.gz) path/name",
    )
    p.add_argument(
        "--all-triplets",
        action="store_true",
        help=(
            "Convert every complete MTX triplet under --input into separate "
            ".h5ad files. --output is treated as an output directory. "
            "Incompatible with --prefix / --matrix/--features/--barcodes. "
            "Supported for 10x_3p, splitseq, multiome."
        ),
    )
    p.add_argument(
        "--assay",
        default="RNA",
        help="Seurat assay name for --format rds (default: RNA)",
    )
    p.add_argument(
        "--overwrite",
        action="store_true",
        help=(
            "Allow replacing an existing .h5ad (rds converter; "
            "also required for --attach-meta in-place / existing output)"
        ),
    )
    p.add_argument(
        "--cell-meta",
        type=Path,
        default=None,
        help=(
            "Cell metadata table (.tsv/.csv/.txt, optionally .gz). "
            "With --attach-meta: joined into obs. "
            "With --format splitseq-zhou (without --attach-meta): barcode keep-list "
            "or Zhou_cell_meta.csv (cellID column)."
        ),
    )
    p.add_argument(
        "--cell-meta-index",
        default=None,
        help=(
            "Column name in --cell-meta to use as barcode index "
            "(default: auto-detect cell_name/cellID/barcode, else first column)"
        ),
    )
    p.add_argument(
        "--how",
        default="left",
        choices=["left", "inner"],
        help="Join type for --attach-meta (default: left)",
    )
    p.add_argument(
        "--require-full-overlap",
        action="store_true",
        help="With --attach-meta: fail unless every h5ad cell is in the meta table",
    )
    p.add_argument(
        "--barcode-suffix",
        default=None,
        help=(
            "With --attach-meta: append this suffix to meta barcodes when "
            "obs_names mostly have it (e.g. -1). Auto -1 is tried if omitted."
        ),
    )
    p.add_argument(
        "--strip-barcode-suffix",
        default=None,
        help="With --attach-meta: strip this suffix from meta barcodes first",
    )
    p.add_argument(
        "--ahn-zhou",
        action="store_true",
        help=(
            "For splitseq-zhou: run the full AHN 00_convert_zhou.py study build. "
            "Pass AHN args after -- , e.g. "
            "--ahn-zhou -- --no-download --out-dir /path/Zhou"
        ),
    )
    p.add_argument(
        "--ahn-zhou-script",
        type=Path,
        default=None,
        help=f"Path to 00_convert_zhou.py (default: {DEFAULT_AHN_ZHOU})",
    )
    p.add_argument(
        "--rscript",
        default="Rscript",
        help="Rscript binary for --format rds (default: Rscript)",
    )
    p.add_argument(
        "--rds-script",
        type=Path,
        default=None,
        help=f"Path to convert_rds.R (default: {DEFAULT_RDS_SCRIPT})",
    )
    return p


def _require_io(args, need_input: bool = True, need_output: bool = True) -> int:
    if need_input and (args.input is None or not Path(args.input).exists()):
        log(f"ERROR: --input required / not found: {args.input}")
        return 1
    if need_output and args.output is None:
        log("ERROR: --output is required")
        return 1
    return 0


def main(argv: Optional[List[str]] = None) -> int:
    # Allow `--ahn-zhou -- --no-download ...` passthrough
    argv_list = list(sys.argv[1:] if argv is None else argv)
    passthrough: List[str] = []
    if "--" in argv_list:
        idx = argv_list.index("--")
        passthrough = argv_list[idx + 1 :]
        argv_list = argv_list[:idx]

    args = build_argparser().parse_args(argv_list)
    sample = args.sample
    fmt = args.format

    if args.attach_meta:
        if fmt is not None:
            log("ERROR: --attach-meta does not use --format")
            return 1
        if args.cell_meta is None:
            log("ERROR: --attach-meta requires --cell-meta")
            return 1
        if _require_io(args):
            return 1
        out = args.output
        if out.suffix != ".h5ad":
            out = out.with_suffix(".h5ad")
        return attach_meta_cli(
            args.input,
            args.cell_meta,
            out,
            index_col=args.cell_meta_index,
            how=args.how,
            require_full_overlap=args.require_full_overlap,
            barcode_suffix=args.barcode_suffix,
            strip_barcode_suffix=args.strip_barcode_suffix,
            overwrite=args.overwrite,
        )

    if fmt is None:
        log("ERROR: --format is required (unless using --attach-meta)")
        return 1

    if fmt == "splitseq-zhou" and args.ahn_zhou:
        return run_ahn_zhou(passthrough, zhou_script=args.ahn_zhou_script)

    if fmt == "rds":
        if _require_io(args):
            return 1
        if not sample:
            log("ERROR: --sample DatasetID is required for --format rds")
            return 1
        return convert_rds(
            args.input,
            args.output,
            sample=sample,
            assay=args.assay,
            overwrite=True,
            rscript=args.rscript,
            r_script=args.rds_script,
        )

    if _require_io(args):
        return 1

    if args.all_triplets:
        if args.prefix or args.matrix or args.features or args.barcodes:
            log(
                "ERROR: --all-triplets cannot be combined with "
                "--prefix / --matrix / --features / --barcodes"
            )
            return 1
        return convert_all_triplets(
            fmt,
            args.input,
            args.output,
            modality=args.modality,
            genome=args.genome,
            var_names=args.var_names,
            sample=sample,
        )

    triplet_kw = dict(
        prefix=args.prefix,
        matrix=args.matrix,
        features=args.features,
        barcodes=args.barcodes,
    )

    if fmt == "10x_3p":
        adata = convert_10x_3p(
            args.input,
            genome=args.genome,
            var_names=args.var_names,
            **triplet_kw,
        )
        annotate(adata, sample, fmt, args.input)
        out = args.output if args.output.suffix == ".h5ad" else args.output.with_suffix(".h5ad")
        write_h5ad(adata, out)
        return 0

    if fmt == "splitseq":
        adata = convert_splitseq(
            args.input, genome=args.genome, **triplet_kw
        )
        annotate(adata, sample, fmt, args.input)
        out = args.output if args.output.suffix == ".h5ad" else args.output.with_suffix(".h5ad")
        write_h5ad(adata, out)
        return 0

    if fmt == "splitseq-zhou":
        keep = load_barcode_keep_list(args.cell_meta)
        adata = convert_splitseq_zhou(
            args.input, keep_barcodes=keep, sample=sample
        )
        annotate(adata, sample, fmt, args.input)
        out = args.output if args.output.suffix == ".h5ad" else args.output.with_suffix(".h5ad")
        write_h5ad(adata, out)
        return 0

    if fmt == "multiome":
        parts = convert_multiome(
            args.input,
            modality=args.modality,
            genome=args.genome,
            **triplet_kw,
        )
        out = args.output
        if len(parts) == 1:
            adata = next(iter(parts.values()))
            annotate(adata, sample, fmt, args.input)
            dest = out if out.suffix == ".h5ad" else out.with_suffix(".h5ad")
            write_h5ad(adata, dest)
            return 0

        prefix = out.with_suffix("") if out.suffix == ".h5ad" else out
        for key, adata in parts.items():
            annotate(adata, sample, fmt, args.input)
            write_h5ad(adata, Path(f"{prefix}_{key}.h5ad"))
        return 0

    log(f"ERROR: unsupported format {fmt}")
    return 1


if __name__ == "__main__":
    sys.exit(main())
