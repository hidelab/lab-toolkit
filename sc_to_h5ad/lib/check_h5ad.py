#!/usr/bin/env python3
"""
Inspect one or more AnnData (.h5ad) files and print a content / sanity report.

Examples:
  python check_h5ad.py sample.h5ad
  python check_h5ad.py /path/to/_h5ad_test --glob '*.h5ad'
  python check_h5ad.py a.h5ad b.h5ad --obs-cols sample,region,cluster --deep
  python check_h5ad.py dumitru2025_hip/ --summary-tsv checks.tsv
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np


def log(msg: str) -> None:
    print(msg, flush=True)


def require_anndata():
    try:
        import anndata as ad
        import pandas as pd
        import scipy.sparse as sp
    except ImportError as exc:
        raise SystemExit(
            "Missing dependency. Install with:\n"
            "  pip install -r requirements.txt\n"
            f"({exc})"
        ) from exc
    return ad, pd, sp


def collect_h5ad_paths(
    inputs: Sequence[Path],
    glob_pat: str = "*.h5ad",
    recursive: bool = False,
) -> List[Path]:
    paths: List[Path] = []
    for raw in inputs:
        p = raw.expanduser().resolve()
        if p.is_file():
            if p.suffix != ".h5ad":
                log(f"WARNING: skipping non-h5ad file: {p}")
                continue
            paths.append(p)
        elif p.is_dir():
            it = p.rglob(glob_pat) if recursive else p.glob(glob_pat)
            hits = sorted(q for q in it if q.is_file())
            if not hits:
                log(f"WARNING: no {glob_pat!r} under {p}")
            paths.extend(hits)
        else:
            log(f"WARNING: not found: {p}")
    # de-dup preserve order
    seen = set()
    out: List[Path] = []
    for p in paths:
        key = p.resolve()
        if key in seen:
            continue
        seen.add(key)
        out.append(p)
    return out


def _matrix_info(X, sp, *, deep: bool) -> Dict[str, Any]:
    info: Dict[str, Any] = {
        "type": type(X).__name__,
        "dtype": str(getattr(X, "dtype", "?")),
        "is_sparse": sp.issparse(X),
    }
    if sp.issparse(X):
        info["format"] = X.format
        info["nnz"] = int(X.nnz)
        n = X.shape[0] * X.shape[1]
        info["density"] = float(X.nnz / n) if n else 0.0
        if deep:
            data = X.data
            info["min"] = float(data.min()) if data.size else None
            info["max"] = float(data.max()) if data.size else None
            info["sum"] = float(data.sum()) if data.size else 0.0
            # integer-like: all stored values close to integers
            if data.size:
                info["integer_like"] = bool(np.allclose(data, np.round(data)))
                info["negative"] = bool(np.any(data < 0))
            else:
                info["integer_like"] = True
                info["negative"] = False
    else:
        arr = np.asarray(X)
        info["nnz"] = int(np.count_nonzero(arr))
        n = arr.size
        info["density"] = float(info["nnz"] / n) if n else 0.0
        if deep:
            info["min"] = float(arr.min()) if n else None
            info["max"] = float(arr.max()) if n else None
            info["sum"] = float(arr.sum()) if n else 0.0
            info["integer_like"] = bool(np.allclose(arr, np.round(arr))) if n else True
            info["negative"] = bool(np.any(arr < 0)) if n else False
    return info


def _series_summary(s, pd, *, top: int = 5) -> Dict[str, Any]:
    out: Dict[str, Any] = {
        "dtype": str(s.dtype),
        "n_null": int(s.isna().sum()) if hasattr(s, "isna") else 0,
        "n_unique": int(s.nunique(dropna=True)) if hasattr(s, "nunique") else None,
    }
    try:
        vc = s.astype(str).value_counts(dropna=False).head(top)
        out["top"] = {str(k): int(v) for k, v in vc.items()}
    except Exception:
        out["top"] = {}
    return out


def inspect_h5ad(
    path: Path,
    *,
    backed: bool = True,
    deep: bool = False,
    obs_cols: Optional[Sequence[str]] = None,
    head: int = 3,
) -> Dict[str, Any]:
    ad, pd, sp = require_anndata()
    report: Dict[str, Any] = {
        "path": str(path),
        "size_bytes": path.stat().st_size if path.is_file() else None,
        "ok": True,
        "warnings": [],
        "errors": [],
    }

    try:
        adata = ad.read_h5ad(path, backed="r" if backed else None)
    except TypeError:
        # older anndata
        adata = ad.read_h5ad(path)
    except Exception as exc:
        report["ok"] = False
        report["errors"].append(f"failed to open: {exc}")
        return report

    try:
        report["n_obs"] = int(adata.n_obs)
        report["n_vars"] = int(adata.n_vars)
        report["obs_names_unique"] = bool(adata.obs_names.is_unique)
        report["var_names_unique"] = bool(adata.var_names.is_unique)
        if not report["obs_names_unique"]:
            report["warnings"].append("duplicated obs_names")
        if not report["var_names_unique"]:
            report["warnings"].append("duplicated var_names")

        report["obs_columns"] = list(map(str, adata.obs.columns))
        report["var_columns"] = list(map(str, adata.var.columns))
        report["layers"] = list(adata.layers.keys())
        report["obsm"] = list(adata.obsm.keys())
        report["varm"] = list(adata.varm.keys())
        report["obsp"] = list(adata.obsp.keys())
        report["uns_keys"] = list(adata.uns.keys())

        report["obs_names_head"] = [str(x) for x in adata.obs_names[:head]]
        report["var_names_head"] = [str(x) for x in adata.var_names[:head]]

        # X may be deferred in backed mode; still inspectable for many files
        try:
            report["X"] = _matrix_info(adata.X, sp, deep=deep)
            if deep and report["X"].get("negative"):
                report["warnings"].append("X contains negative values")
            if deep and report["X"].get("integer_like") is False:
                report["warnings"].append("X is not integer-like (may be normalized)")
            if report["X"].get("nnz") == 0:
                report["warnings"].append("X has zero non-zeros")
        except Exception as exc:
            report["warnings"].append(f"could not inspect X: {exc}")
            report["X"] = {"error": str(exc)}

        # layers quick peek
        layer_info = {}
        for name in report["layers"]:
            try:
                layer_info[name] = _matrix_info(adata.layers[name], sp, deep=False)
            except Exception as exc:
                layer_info[name] = {"error": str(exc)}
        report["layers_info"] = layer_info

        # requested / interesting obs columns
        want = list(obs_cols) if obs_cols else []
        for cand in (
            "sample",
            "samplename",
            "dataset",
            "donor_id",
            "region",
            "cluster",
            "cell_type",
            "original_cell_type",
            "broad_cell_type",
        ):
            if cand in adata.obs.columns and cand not in want:
                want.append(cand)
        obs_summary = {}
        for col in want:
            if col not in adata.obs.columns:
                if obs_cols and col in obs_cols:
                    report["warnings"].append(f"missing obs column: {col}")
                continue
            obs_summary[col] = _series_summary(adata.obs[col], pd)
        report["obs_summary"] = obs_summary

        if "conversion" in adata.uns:
            try:
                conv = adata.uns["conversion"]
                report["conversion"] = (
                    dict(conv) if hasattr(conv, "items") else str(conv)
                )
            except Exception:
                report["conversion"] = str(adata.uns["conversion"])

    except Exception as exc:
        report["ok"] = False
        report["errors"].append(str(exc))
    finally:
        # close backed file handle if present
        try:
            if getattr(adata, "isbacked", False) and adata.file is not None:
                adata.file.close()
        except Exception:
            pass

    if report["errors"]:
        report["ok"] = False
    return report


def format_bytes(n: Optional[int]) -> str:
    if n is None:
        return "?"
    units = ["B", "KB", "MB", "GB", "TB"]
    x = float(n)
    for u in units:
        if x < 1024 or u == units[-1]:
            return f"{x:.1f} {u}" if u != "B" else f"{int(x)} B"
        x /= 1024
    return f"{n} B"


def print_report(r: Dict[str, Any], *, verbose: bool = True) -> None:
    status = "OK" if r.get("ok") else "FAIL"
    size = format_bytes(r.get("size_bytes"))
    shape = f"{r.get('n_obs', '?')} × {r.get('n_vars', '?')}"
    log(f"\n=== {r['path']} ===")
    log(f"status: {status}   size: {size}   shape: {shape}")
    if r.get("errors"):
        for e in r["errors"]:
            log(f"  ERROR: {e}")
    if r.get("warnings"):
        for w in r["warnings"]:
            log(f"  WARN: {w}")
    if not r.get("ok") and not verbose:
        return

    x = r.get("X") or {}
    if x:
        bits = [
            f"type={x.get('type')}",
            f"dtype={x.get('dtype')}",
        ]
        if "format" in x:
            bits.append(f"format={x['format']}")
        if "nnz" in x:
            bits.append(f"nnz={x['nnz']:,}")
        if "density" in x:
            bits.append(f"density={x['density']:.4g}")
        if "sum" in x and x["sum"] is not None:
            bits.append(f"sum={x['sum']:.4g}")
        if "integer_like" in x:
            bits.append(f"integer_like={x['integer_like']}")
        log("X: " + ", ".join(bits))

    log(f"obs columns ({len(r.get('obs_columns', []))}): {', '.join(r.get('obs_columns', [])[:30])}")
    if len(r.get("obs_columns", [])) > 30:
        log(f"  ... +{len(r['obs_columns']) - 30} more")
    log(f"var columns ({len(r.get('var_columns', []))}): {', '.join(r.get('var_columns', [])[:30])}")
    log(
        "slots: "
        f"layers={r.get('layers')}  obsm={r.get('obsm')}  "
        f"varm={r.get('varm')}  obsp={r.get('obsp')}  uns={r.get('uns_keys')}"
    )
    log(f"obs_names head: {r.get('obs_names_head')}")
    log(f"var_names head: {r.get('var_names_head')}")
    if r.get("conversion"):
        log(f"uns['conversion']: {r['conversion']}")

    for col, summary in (r.get("obs_summary") or {}).items():
        top = summary.get("top") or {}
        top_s = ", ".join(f"{k}={v}" for k, v in list(top.items())[:5])
        log(
            f"obs[{col}]: dtype={summary.get('dtype')}  "
            f"null={summary.get('n_null')}  unique={summary.get('n_unique')}  "
            f"top=[{top_s}]"
        )


def write_summary_tsv(reports: Sequence[Dict[str, Any]], path: Path) -> None:
    import pandas as pd

    rows = []
    for r in reports:
        x = r.get("X") or {}
        rows.append(
            {
                "path": r.get("path"),
                "ok": r.get("ok"),
                "size_bytes": r.get("size_bytes"),
                "n_obs": r.get("n_obs"),
                "n_vars": r.get("n_vars"),
                "X_type": x.get("type"),
                "X_dtype": x.get("dtype"),
                "X_nnz": x.get("nnz"),
                "X_integer_like": x.get("integer_like"),
                "n_obs_cols": len(r.get("obs_columns") or []),
                "n_layers": len(r.get("layers") or []),
                "warnings": "; ".join(r.get("warnings") or []),
                "errors": "; ".join(r.get("errors") or []),
            }
        )
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    log(f"\nWrote summary TSV: {path}")


def build_argparser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "inputs",
        nargs="+",
        type=Path,
        help="One or more .h5ad files and/or directories",
    )
    p.add_argument(
        "--glob",
        default="*.h5ad",
        help="Glob for directory inputs (default: *.h5ad)",
    )
    p.add_argument(
        "--recursive",
        action="store_true",
        help="Recurse into subdirectories when an input is a directory",
    )
    p.add_argument(
        "--deep",
        action="store_true",
        help="Scan X values (min/max/sum/integer-like). Slower on large files.",
    )
    p.add_argument(
        "--no-backed",
        action="store_true",
        help="Load fully into memory instead of backed='r'",
    )
    p.add_argument(
        "--obs-cols",
        default=None,
        help="Comma-separated obs columns to summarize (always tries common names)",
    )
    p.add_argument(
        "--head",
        type=int,
        default=3,
        help="How many obs/var names to show (default: 3)",
    )
    p.add_argument(
        "--json",
        type=Path,
        default=None,
        help="Write full machine-readable reports to this JSON file",
    )
    p.add_argument(
        "--summary-tsv",
        type=Path,
        default=None,
        help="Write one-row-per-file summary TSV",
    )
    p.add_argument(
        "--quiet",
        action="store_true",
        help="Only print status lines / errors",
    )
    return p


def main(argv: Optional[List[str]] = None) -> int:
    args = build_argparser().parse_args(argv)
    paths = collect_h5ad_paths(args.inputs, glob_pat=args.glob, recursive=args.recursive)
    if not paths:
        log("ERROR: no .h5ad files found")
        return 1

    obs_cols = (
        [c.strip() for c in args.obs_cols.split(",") if c.strip()]
        if args.obs_cols
        else None
    )

    log(f"Checking {len(paths)} h5ad file(s)...")
    reports: List[Dict[str, Any]] = []
    n_fail = 0
    for path in paths:
        r = inspect_h5ad(
            path,
            backed=not args.no_backed,
            deep=args.deep,
            obs_cols=obs_cols,
            head=args.head,
        )
        reports.append(r)
        print_report(r, verbose=not args.quiet)
        if not r.get("ok"):
            n_fail += 1

    n_warn = sum(1 for r in reports if r.get("warnings"))
    log(
        f"\nDone: {len(reports)} file(s), "
        f"ok={len(reports) - n_fail}, fail={n_fail}, with_warnings={n_warn}"
    )

    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(reports, indent=2, default=str))
        log(f"Wrote JSON: {args.json}")
    if args.summary_tsv:
        args.summary_tsv.parent.mkdir(parents=True, exist_ok=True)
        write_summary_tsv(reports, args.summary_tsv)

    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
