#!/usr/bin/env python3
"""
Attach Dumitru supplementary donor/sample metadata to each library .h5ad.

metadata_from_supplementary.csv is sample-level (one row per ID). Each h5ad
stem like HP1623_1 / DG447_2 is mapped to donor_id by stripping the replicate
suffix (_1, _2, ...).

Writes <stem>_with_metadata.h5ad (does not overwrite raw conversions).

Examples:
  python attach_dumitru_metadata.py --dry-run
  python attach_dumitru_metadata.py
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import List, Optional

import pandas as pd

from add_metadata import (
    PreflightError,
    assign_obs_columns,
    log,
    parse_col_list,
    preflight_patient,
    read_table,
)

DEFAULT_H5 = Path(
    "/data/work/HideLab/data_repo/external/h5ad/dumitru2025_hip"
)
DEFAULT_META = Path(
    "/data/work/HideLab/data_repo/external/snrna_seq/dumitru2025_hip/"
    "custom/metadata_from_supplementary.csv"
)

# Optional remaps if a library stem base disagrees with meta ID.
DONOR_ID_ALIASES: dict[str, str] = {}


def stem_to_donor_id(stem: str) -> str:
    """HP1623_1 -> HP1623; DG411_2 -> DG411; DG432 -> DG432."""
    base = re.sub(r"_[0-9]+$", "", stem)
    return DONOR_ID_ALIASES.get(base, base)


def clean_patient_meta(df: pd.DataFrame) -> pd.DataFrame:
    # Excel/UTF-8 BOM can leave "\ufeffID" as the first column name
    df = df.rename(columns={c: str(c).lstrip("\ufeff").strip() for c in df.columns})
    drop = [c for c in df.columns if str(c).startswith("Unnamed")]
    if drop:
        log(f"[dumitru-attach] dropping empty columns: {drop}")
        df = df.drop(columns=drop)
    if "ID" not in df.columns:
        raise SystemExit(
            f"ERROR: patient meta missing ID column; got {list(df.columns)}"
        )
    df = df.copy()
    df["ID"] = df["ID"].astype(str)
    if df["ID"].duplicated().any():
        n = int(df["ID"].duplicated().sum())
        log(f"[dumitru-attach] WARNING: {n} duplicated ID(s); keeping last")
        df = df[~df["ID"].duplicated(keep="last")]
    return df


def attach_one(
    h5ad_path: Path,
    patient_meta: pd.DataFrame,
    *,
    out: Path,
    patient_meta_path: Path,
    patient_cols: Optional[List[str]],
    require_full: bool,
    dry_run: bool,
    no_categorical: bool,
) -> int:
    import anndata as ad

    stem = h5ad_path.stem
    if stem.endswith("_with_metadata"):
        log(f"[dumitru-attach] SKIP already annotated: {h5ad_path.name}")
        return 0

    donor_id = stem_to_donor_id(stem)
    log(f"[dumitru-attach] {h5ad_path.name}: donor_id={donor_id!r} -> {out.name}")

    if donor_id not in set(patient_meta["ID"].astype(str)):
        log(
            f"ERROR: donor_id {donor_id!r} from {h5ad_path.name} "
            f"not in patient meta IDs"
        )
        return 1

    adata = ad.read_h5ad(h5ad_path)
    adata.obs["donor_id"] = str(donor_id)

    try:
        preflight_patient(
            adata.obs["donor_id"],
            patient_meta["ID"],
            require_full=require_full,
        )
    except PreflightError as exc:
        log(f"ERROR: preflight failed for {h5ad_path.name}: {exc}")
        return 1

    pm = patient_meta.copy()
    if patient_cols is not None:
        want = ["ID"] + [c for c in patient_cols if c != "ID"]
        missing = [c for c in want if c not in pm.columns]
        if missing:
            log(f"ERROR: --patient-cols missing: {missing}")
            return 1
        pm = pm[want]
    pm = pm.set_index("ID")

    attach_cols = [c for c in pm.columns if c != "donor_id"]
    if dry_run:
        log(
            f"[dumitru-attach] --dry-run OK ({adata.n_obs} cells, "
            f"{len(attach_cols)} patient cols)"
        )
        return 0

    joined = pm.reindex(adata.obs["donor_id"].astype(str))
    joined.index = adata.obs_names
    overlap = [c for c in attach_cols if c in adata.obs.columns]
    if overlap:
        log(f"[dumitru-attach] replacing existing obs columns: {overlap}")
    assign_obs_columns(adata, joined[attach_cols])

    if not no_categorical:
        obj_cols = list(adata.obs.select_dtypes(include=["object"]).columns)
        if obj_cols:
            converted = adata.obs[obj_cols].astype("category")
            rest = adata.obs.drop(columns=obj_cols)
            adata.obs = pd.concat([rest, converted], axis=1)

    prev = adata.uns.get("conversion", {})
    if not isinstance(prev, dict):
        prev = {}
    prev = dict(prev)
    prev["metadata_attached"] = True
    prev["metadata_patient_meta"] = str(patient_meta_path)
    prev["metadata_patient_join"] = {
        "obs_key": "donor_id",
        "patient_key": "ID",
        "donor_id": donor_id,
    }
    adata.uns["conversion"] = prev

    out.parent.mkdir(parents=True, exist_ok=True)
    log(f"[dumitru-attach] writing {out} ({adata.n_obs} × {adata.n_vars})")
    adata.write_h5ad(out, compression="gzip")
    return 0


def build_argparser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--h5-dir", type=Path, default=DEFAULT_H5)
    p.add_argument("--patient-meta", type=Path, default=DEFAULT_META)
    p.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Output directory (default: same as --h5-dir)",
    )
    p.add_argument(
        "--out-suffix",
        default="_with_metadata",
        help="Suffix before .h5ad (default: _with_metadata)",
    )
    p.add_argument(
        "--patient-cols",
        default=None,
        help="Comma-separated columns to keep (default: all non-Unnamed)",
    )
    p.add_argument(
        "--require-full-patient-match",
        action="store_true",
        default=True,
        help="Fail if donor_id missing from meta (default: on)",
    )
    p.add_argument(
        "--no-require-full-patient-match",
        action="store_true",
        help="Allow missing donor matches (left-join NaNs)",
    )
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--no-categorical", action="store_true")
    p.add_argument(
        "--overwrite",
        action="store_true",
        help="Allow replacing an existing *_with_metadata.h5ad",
    )
    return p


def main(argv: Optional[List[str]] = None) -> int:
    args = build_argparser().parse_args(argv)
    h5_dir = args.h5_dir.resolve()
    out_dir = (args.out_dir or args.h5_dir).resolve()
    meta_path = args.patient_meta.resolve()

    if not h5_dir.is_dir():
        log(f"ERROR: --h5-dir not found: {h5_dir}")
        return 1
    if not meta_path.is_file():
        log(f"ERROR: --patient-meta not found: {meta_path}")
        return 1

    patient_meta = clean_patient_meta(read_table(meta_path))
    log(
        f"[dumitru-attach] meta={meta_path.name} "
        f"({len(patient_meta)} IDs: {sorted(patient_meta['ID'].astype(str))})"
    )
    patient_cols = parse_col_list(args.patient_cols)
    require_full = (
        False if args.no_require_full_patient_match else args.require_full_patient_match
    )

    h5ads = sorted(
        p
        for p in h5_dir.glob("*.h5ad")
        if not p.stem.endswith("_with_metadata")
    )
    if not h5ads:
        log(f"ERROR: no raw .h5ad files in {h5_dir}")
        return 1

    log(f"[dumitru-attach] {len(h5ads)} raw h5ad(s) in {h5_dir}")
    if args.dry_run:
        log("[dumitru-attach] --dry-run")

    # map preview
    for p in h5ads:
        log(f"  {p.name} -> donor_id={stem_to_donor_id(p.stem)!r}")

    n_ok = 0
    n_fail = 0
    for h5 in h5ads:
        out = out_dir / f"{h5.stem}{args.out_suffix}.h5ad"
        if out.exists() and not args.overwrite and not args.dry_run:
            log(f"ERROR: exists (pass --overwrite): {out}")
            n_fail += 1
            continue
        # stash path in uns via attach_one - set after read inside
        rc = attach_one(
            h5,
            patient_meta,
            out=out,
            patient_meta_path=meta_path,
            patient_cols=patient_cols,
            require_full=require_full,
            dry_run=args.dry_run,
            no_categorical=args.no_categorical,
        )
        if rc == 0:
            n_ok += 1
        else:
            n_fail += 1

    log(f"[dumitru-attach] done: ok={n_ok} failed={n_fail}")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
