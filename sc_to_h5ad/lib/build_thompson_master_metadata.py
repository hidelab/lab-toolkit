#!/usr/bin/env python3
"""
Build a Thompson (humanHippocampus2024) master cell metadata table by joining:

  sce_colData_full.csv          (cell-level; keys: Barcode, Sample, brnum)
  sample_metadata_from_sce.csv  (sample-level; key: Sample)
  donor_metadata_from_sce.csv   (donor-level; key: brnum)

Also writes per-sample CSVs ready for add_metadata.py (--cell-barcode-col Barcode).

Examples:
  python build_thompson_master_metadata.py \\
    --cell-meta /data/work/HideLab/data_repo/external/snrna_seq/thompson2025_hip/sce_colData_full.csv \\
    --sample-meta /data/work/HideLab/data_repo/external/snrna_seq/thompson2025_hip/sample_metadata_from_sce.csv.gz \\
    --donor-meta /data/work/HideLab/data_repo/external/snrna_seq/thompson2025_hip/donor_metadata_from_sce.csv.gz \\
    --out-dir /data/work/HideLab/data_repo/external/snrna_seq/thompson2025_hip/metadata_master

  # then attach one sample:
  python add_metadata.py \\
    --input .../GSM8224155_1c.h5ad \\
    --cell-meta .../metadata_master/by_sample/1c.csv \\
    --cell-barcode-col Barcode \\
    --subset-to-cell-meta \\
    --overwrite --output .../GSM8224155_1c.h5ad
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Iterable, List, Optional, Sequence, Set

import pandas as pd


def log(msg: str) -> None:
    print(msg, file=sys.stderr, flush=True)


def read_table(path: Path) -> pd.DataFrame:
    path = path.resolve()
    if not path.is_file():
        raise FileNotFoundError(path)
    last_err: Optional[Exception] = None
    for enc in ("utf-8", "cp1252", "latin1"):
        try:
            df = pd.read_csv(path, dtype=str, compression="infer", encoding=enc)
            if enc != "utf-8":
                log(f"[thompson-meta] read {path.name} with encoding={enc}")
            return df
        except UnicodeDecodeError as exc:
            last_err = exc
    assert last_err is not None
    raise last_err


def _examples(vals: Iterable, n: int = 8) -> str:
    xs = [str(v) for v in list(vals)[:n]]
    return ", ".join(xs)


def preflight_join(
    left: pd.Series,
    right: pd.Series,
    *,
    left_name: str,
    right_name: str,
    require_full_left: bool,
) -> None:
    lset = set(left.dropna().astype(str).unique())
    rset = set(right.dropna().astype(str).unique())
    only_l = sorted(lset - rset)
    only_r = sorted(rset - lset)
    log(
        f"[preflight] {left_name}↔{right_name}: "
        f"left={len(lset)} right={len(rset)} matched={len(lset & rset)} "
        f"only_left={len(only_l)} only_right={len(only_r)}"
    )
    if only_l:
        log(f"  only in {left_name} (examples): {_examples(only_l)}")
    if only_r:
        log(f"  only in {right_name} (examples): {_examples(only_r)}")
    if not (lset & rset):
        raise SystemExit(
            f"ERROR: no overlap between {left_name} and {right_name}"
        )
    if require_full_left and only_l:
        raise SystemExit(
            f"ERROR: {len(only_l)} {left_name} value(s) missing from {right_name}"
        )


def rename_collisions(
    df: pd.DataFrame,
    existing: Set[str],
    *,
    key: str,
    prefix: str,
    keep_keys: Sequence[str],
) -> pd.DataFrame:
    """
    Rename columns that already exist on the left table (except join keys)
    with a prefix, e.g. age -> donor_age.
    """
    out = df.copy()
    ren = {}
    for c in out.columns:
        if c == key or c in keep_keys:
            continue
        if c in existing:
            ren[c] = f"{prefix}{c}"
    if ren:
        log(f"[thompson-meta] renaming {len(ren)} colliding col(s) with prefix {prefix!r}")
        out = out.rename(columns=ren)
    return out


def sample_to_h5ad_short(sample: str) -> str:
    """1c-scp -> 1c"""
    s = str(sample)
    if s.endswith("-scp"):
        return s[: -len("-scp")]
    return s


def build_master(
    cell: pd.DataFrame,
    sample: pd.DataFrame,
    donor: pd.DataFrame,
    *,
    require_full: bool,
) -> pd.DataFrame:
    for col, df, label in (
        ("Barcode", cell, "cell-meta"),
        ("Sample", cell, "cell-meta"),
        ("brnum", cell, "cell-meta"),
        ("Sample", sample, "sample-meta"),
        ("brnum", donor, "donor-meta"),
    ):
        if col not in df.columns:
            raise SystemExit(f"ERROR: {label} missing required column {col!r}")

    # normalize keys to str
    cell = cell.copy()
    sample = sample.copy()
    donor = donor.copy()
    cell["Barcode"] = cell["Barcode"].astype(str)
    cell["Sample"] = cell["Sample"].astype(str)
    cell["brnum"] = cell["brnum"].astype(str)
    sample["Sample"] = sample["Sample"].astype(str)
    donor["brnum"] = donor["brnum"].astype(str)

    if cell["Barcode"].duplicated().any():
        # barcodes repeat across samples; uniqueness is Sample+Barcode or cell_key
        n = int(cell.duplicated(subset=["Sample", "Barcode"]).sum())
        if n:
            raise SystemExit(
                f"ERROR: {n} duplicated Sample+Barcode rows in cell-meta"
            )

    preflight_join(
        cell["Sample"],
        sample["Sample"],
        left_name="cell.Sample",
        right_name="sample.Sample",
        require_full_left=require_full,
    )
    preflight_join(
        cell["brnum"],
        donor["brnum"],
        left_name="cell.brnum",
        right_name="donor.brnum",
        require_full_left=require_full,
    )

    existing = set(cell.columns)
    sample_r = rename_collisions(
        sample, existing, key="Sample", prefix="sample_", keep_keys=("Sample", "brnum")
    )
    # after sample rename, update existing for donor pass
    # merge sample first
    master = cell.merge(sample_r, on="Sample", how="left", suffixes=("", "_sampledup"))
    # drop accidental _sampledup if any
    master = master[[c for c in master.columns if not c.endswith("_sampledup")]]

    existing2 = set(master.columns)
    donor_r = rename_collisions(
        donor, existing2, key="brnum", prefix="donor_", keep_keys=("brnum",)
    )
    master = master.merge(donor_r, on="brnum", how="left", suffixes=("", "_donordup"))
    master = master[[c for c in master.columns if not c.endswith("_donordup")]]

    master["h5ad_sample_short"] = master["Sample"].map(sample_to_h5ad_short)
    # stable column order: ids first
    id_cols = [
        c
        for c in (
            "cell_key",
            "Barcode",
            "Sample",
            "h5ad_sample_short",
            "brnum",
            "key",
        )
        if c in master.columns
    ]
    other = [c for c in master.columns if c not in id_cols]
    master = master[id_cols + other]
    return master


def write_outputs(
    master: pd.DataFrame,
    out_dir: Path,
    *,
    write_by_sample: bool,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    master_path = out_dir / "thompson_master_cell_metadata.csv"
    master.to_csv(master_path, index=False)
    log(f"[thompson-meta] wrote {master_path} ({master.shape[0]} × {master.shape[1]})")

    # summary
    summary = (
        master.groupby(["Sample", "h5ad_sample_short", "brnum"], dropna=False)
        .size()
        .reset_index(name="n_cells")
        .sort_values(["h5ad_sample_short", "Sample"])
    )
    summary_path = out_dir / "thompson_master_by_sample_summary.csv"
    summary.to_csv(summary_path, index=False)
    log(f"[thompson-meta] wrote {summary_path} ({len(summary)} samples)")

    if write_by_sample:
        by_dir = out_dir / "by_sample"
        by_dir.mkdir(parents=True, exist_ok=True)
        for short, sub in master.groupby("h5ad_sample_short"):
            path = by_dir / f"{short}.csv"
            sub.to_csv(path, index=False)
            log(f"[thompson-meta]   {path.name}: {len(sub)} cells")
        log(f"[thompson-meta] per-sample CSVs in {by_dir}")


def build_argparser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument(
        "--cell-meta",
        type=Path,
        required=True,
        help="sce_colData_full.csv (cell-level)",
    )
    p.add_argument(
        "--sample-meta",
        type=Path,
        required=True,
        help="sample_metadata_from_sce.csv(.gz)",
    )
    p.add_argument(
        "--donor-meta",
        type=Path,
        required=True,
        help="donor_metadata_from_sce.csv(.gz)",
    )
    p.add_argument(
        "--out-dir",
        type=Path,
        required=True,
        help="Output directory for master + by_sample/ CSVs",
    )
    p.add_argument(
        "--require-full-match",
        action="store_true",
        help="Fail if any cell Sample/brnum is missing from sample/donor tables",
    )
    p.add_argument(
        "--no-by-sample",
        action="store_true",
        help="Do not write per-sample CSV slices",
    )
    return p


def main(argv: Optional[List[str]] = None) -> int:
    args = build_argparser().parse_args(argv)
    log(f"[thompson-meta] cell:   {args.cell_meta}")
    log(f"[thompson-meta] sample: {args.sample_meta}")
    log(f"[thompson-meta] donor:  {args.donor_meta}")

    cell = read_table(args.cell_meta)
    sample = read_table(args.sample_meta)
    donor = read_table(args.donor_meta)
    log(
        f"[thompson-meta] shapes cell={cell.shape} sample={sample.shape} donor={donor.shape}"
    )

    master = build_master(
        cell, sample, donor, require_full=args.require_full_match
    )
    write_outputs(
        master, args.out_dir, write_by_sample=not args.no_by_sample
    )
    log("[thompson-meta] done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
