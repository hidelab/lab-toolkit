#!/usr/bin/env python3
"""
Attach cell-level and optional patient/donor metadata to an existing .h5ad.

Runs a preflight report (barcode overlap + patient-key overlap) and, by default,
aborts before writing if required matches fail.

Examples:
  # Disouky: cell barcodes in first column; patient join orig.ident ↔ individual
  python add_metadata.py \\
    --input disouky.h5ad \\
    --cell-meta seurat_metadata.csv \\
    --patient-meta donor.csv \\
    --cell-barcode-col 0 \\
    --cell-patient-key orig.ident \\
    --patient-key individual \\
    --subset-to-cell-meta \\
    --require-full-patient-match \\
    --output disouky_with_metadata.h5ad

  # Preflight only
  python add_metadata.py ... --dry-run

  # Cell meta only (no patient table)
  python add_metadata.py \\
    --input sample.h5ad --cell-meta cell_meta.txt.gz \\
    --cell-barcode-col cell_name --output sample_with_meta.h5ad

  # Donor/patient only: h5ad already has cell meta; join on an obs column
  python add_metadata.py \\
    --input mathys_hip.h5ad \\
    --patient-meta donor.csv \\
    --obs-patient-key projid \\
    --patient-key individual \\
    --require-full-patient-match \\
    --output mathys_hip.h5ad --overwrite
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List, Optional, Sequence, Tuple

import pandas as pd


def log(msg: str) -> None:
    print(msg, file=sys.stderr, flush=True)


def _sniff_sep(path: Path) -> str:
    name = path.name.lower()
    if ".csv" in name:
        return ","
    if ".tsv" in name or ".txt" in name:
        return "\t"
    return "\t"


def read_table(path: Path, dtype=str) -> pd.DataFrame:
    """
    Read a metadata table. Tries UTF-8 first, then cp1252 / latin1 for
    Excel-exported CSVs that contain Windows-1252 bytes (e.g. bullet 0x95).
    """
    path = path.resolve()
    if not path.is_file():
        raise FileNotFoundError(path)
    sep = _sniff_sep(path)

    def _read(sep_: str) -> pd.DataFrame:
        last_err: Exception | None = None
        for enc in ("utf-8", "cp1252", "latin1"):
            try:
                df_ = pd.read_csv(
                    path,
                    sep=sep_,
                    dtype=dtype,
                    compression="infer",
                    encoding=enc,
                )
                if enc != "utf-8":
                    log(f"[add-meta] read {path.name} with encoding={enc}")
                return df_
            except UnicodeDecodeError as exc:
                last_err = exc
                continue
        assert last_err is not None
        raise last_err

    df = _read(sep)
    if df.shape[1] == 1 and sep == "\t":
        df_csv = _read(",")
        if df_csv.shape[1] > 1:
            df = df_csv
    return df


def resolve_column(df: pd.DataFrame, spec: str, *, label: str) -> str:
    """
    Resolve a column spec to a column name.
    spec may be a column name, or '0'/'1'/... for positional index.
    """
    if spec.isdigit():
        idx = int(spec)
        if idx < 0 or idx >= df.shape[1]:
            raise ValueError(
                f"{label}: positional column {idx} out of range "
                f"(ncols={df.shape[1]}). Columns: {list(df.columns)}"
            )
        return str(df.columns[idx])
    if spec not in df.columns:
        raise ValueError(
            f"{label}: column {spec!r} not found. Columns: {list(df.columns)}"
        )
    return spec


def parse_col_list(spec: Optional[str]) -> Optional[List[str]]:
    if spec is None:
        return None
    cols = [c.strip() for c in spec.split(",") if c.strip()]
    return cols or None


def align_barcodes(
    meta_index: pd.Index,
    obs_names: pd.Index,
    *,
    barcode_suffix: Optional[str] = None,
    strip_barcode_suffix: Optional[str] = None,
) -> pd.Index:
    """Align meta barcodes toward adata.obs_names (handles scanpy -1)."""
    idx = pd.Index(meta_index.astype(str))
    obs = pd.Index(obs_names.astype(str))

    if strip_barcode_suffix:
        suf = strip_barcode_suffix
        idx = pd.Index([x[: -len(suf)] if x.endswith(suf) else x for x in idx])

    if barcode_suffix is not None:
        suf = barcode_suffix
        obs_has = float(obs.str.endswith(suf).mean()) > 0.5 if len(obs) else False
        meta_has = float(idx.str.endswith(suf).mean()) > 0.5 if len(idx) else False
        if obs_has and not meta_has:
            idx = pd.Index([f"{x}{suf}" for x in idx])
        elif meta_has and not obs_has:
            idx = pd.Index([x[: -len(suf)] if x.endswith(suf) else x for x in idx])
    else:
        for suf in ("-1",):
            obs_has = float(obs.str.endswith(suf).mean()) if len(obs) else 0.0
            meta_has = float(idx.str.endswith(suf).mean()) if len(idx) else 0.0
            if obs_has > 0.8 and meta_has < 0.2:
                log(f"[add-meta] auto-appending barcode suffix {suf!r}")
                idx = pd.Index([f"{x}{suf}" for x in idx])
                break
            if meta_has > 0.8 and obs_has < 0.2:
                log(f"[add-meta] auto-stripping barcode suffix {suf!r}")
                idx = pd.Index(
                    [x[: -len(suf)] if x.endswith(suf) else x for x in idx]
                )
                break
    return idx


def _examples(values: Sequence, n: int = 5) -> str:
    vals = [str(v) for v in list(values)[:n]]
    more = len(values) - len(vals)
    s = ", ".join(vals)
    if more > 0:
        s += f", ... (+{more} more)"
    return s or "(none)"


class PreflightError(Exception):
    """Validation failed; do not write."""


def preflight_barcode(
    obs_names: pd.Index,
    cell_barcodes: pd.Index,
    *,
    require_full: bool,
) -> dict:
    obs = pd.Index(obs_names.astype(str))
    meta = pd.Index(cell_barcodes.astype(str))
    n_dup_meta = int(meta.duplicated().sum())
    n_dup_obs = int(obs.duplicated().sum())
    overlap = obs.isin(meta)
    n_overlap = int(overlap.sum())
    missing_in_meta = obs[~overlap]
    extra_in_meta = meta[~meta.isin(obs)]

    report = {
        "n_obs": len(obs),
        "n_cell_meta": len(meta),
        "n_overlap": n_overlap,
        "n_obs_missing_meta": int(len(missing_in_meta)),
        "n_meta_not_in_h5ad": int(len(extra_in_meta)),
        "n_dup_cell_barcodes": n_dup_meta,
        "n_dup_obs_names": n_dup_obs,
        "missing_examples": list(missing_in_meta[:5].astype(str)),
        "extra_examples": list(extra_in_meta[:5].astype(str)),
    }

    log(
        f"[preflight:barcode] h5ad_cells={report['n_obs']}  "
        f"cell_meta={report['n_cell_meta']}  overlap={report['n_overlap']}  "
        f"missing_in_meta={report['n_obs_missing_meta']}  "
        f"meta_not_in_h5ad={report['n_meta_not_in_h5ad']}"
    )
    if n_dup_meta:
        log(f"[preflight:barcode] WARNING: {n_dup_meta} duplicated cell-meta barcode(s)")
    if n_dup_obs:
        log(f"[preflight:barcode] WARNING: {n_dup_obs} duplicated obs_names")
    if report["n_obs_missing_meta"]:
        log(
            f"[preflight:barcode] missing barcodes (examples): "
            f"{_examples(report['missing_examples'])}"
        )
    if report["n_meta_not_in_h5ad"]:
        log(
            f"[preflight:barcode] cell-meta barcodes not in h5ad (examples): "
            f"{_examples(report['extra_examples'])}"
        )

    if n_overlap == 0:
        raise PreflightError(
            "No overlapping barcodes between h5ad and cell-meta. "
            "Check --cell-barcode-col / --barcode-suffix."
        )
    if require_full and report["n_obs_missing_meta"] > 0:
        raise PreflightError(
            f"--require-full-barcode-overlap: "
            f"{report['n_obs_missing_meta']} h5ad cell(s) missing from cell-meta"
        )
    return report


def preflight_patient(
    cell_keys: pd.Series,
    patient_keys: pd.Series,
    *,
    require_full: bool,
) -> dict:
    ck = cell_keys.astype(str)
    pk = patient_keys.astype(str)
    cell_ids = set(ck.dropna().unique())
    patient_ids = set(pk.dropna().unique())
    matched = cell_ids & patient_ids
    only_cell = sorted(cell_ids - patient_ids)
    only_patient = sorted(patient_ids - cell_ids)
    n_cells_unmatched = int((~ck.isin(patient_ids)).sum())

    report = {
        "n_unique_cell_keys": len(cell_ids),
        "n_unique_patient_keys": len(patient_ids),
        "n_matched_ids": len(matched),
        "n_only_in_cell_meta": len(only_cell),
        "n_only_in_patient_meta": len(only_patient),
        "n_cells_unmatched": n_cells_unmatched,
        "only_cell_examples": only_cell[:10],
        "only_patient_examples": only_patient[:10],
        "n_dup_patient_keys": int(pk.duplicated().sum()),
    }

    log(
        f"[preflight:patient] unique_cell_keys={report['n_unique_cell_keys']}  "
        f"unique_patient_keys={report['n_unique_patient_keys']}  "
        f"matched_ids={report['n_matched_ids']}  "
        f"cells_unmatched={report['n_cells_unmatched']}"
    )
    if report["n_dup_patient_keys"]:
        log(
            f"[preflight:patient] WARNING: {report['n_dup_patient_keys']} "
            "duplicated patient-key row(s); merge will duplicate cell rows "
            "unless patient table is unique on the key"
        )
    if only_cell:
        log(
            f"[preflight:patient] keys in cell-meta but not patient-meta: "
            f"{_examples(only_cell)}"
        )
    if only_patient:
        log(
            f"[preflight:patient] keys in patient-meta but unused by cells: "
            f"{_examples(only_patient)}"
        )

    if report["n_matched_ids"] == 0:
        raise PreflightError(
            "No overlapping patient keys between cell-meta and patient-meta. "
            "Check --cell-patient-key / --patient-key."
        )
    if require_full and (only_cell or n_cells_unmatched):
        raise PreflightError(
            f"--require-full-patient-match: {len(only_cell)} patient key(s) "
            f"in cell-meta missing from patient-meta "
            f"({n_cells_unmatched} cell row(s) affected)"
        )
    return report


def build_merged_meta(
    cell_meta: pd.DataFrame,
    barcode_col: str,
    *,
    patient_meta: Optional[pd.DataFrame] = None,
    cell_patient_key: Optional[str] = None,
    patient_key: Optional[str] = None,
    cell_cols: Optional[Sequence[str]] = None,
    patient_cols: Optional[Sequence[str]] = None,
    how_patient: str = "left",
) -> pd.DataFrame:
    """Return merged metadata indexed by barcode."""
    df = cell_meta.copy()
    df[barcode_col] = df[barcode_col].astype(str)

    # select cell columns
    keep_cell = [barcode_col]
    if cell_patient_key and cell_patient_key not in keep_cell:
        keep_cell.append(cell_patient_key)
    if cell_cols is not None:
        for c in cell_cols:
            if c not in df.columns:
                raise ValueError(f"--cell-cols: unknown column {c!r}")
            if c not in keep_cell:
                keep_cell.append(c)
        df = df[keep_cell]
    else:
        # drop unnamed junk only if not the barcode col
        pass

    if patient_meta is not None:
        if not cell_patient_key or not patient_key:
            raise ValueError(
                "Patient merge requires --cell-patient-key and --patient-key"
            )
        pm = patient_meta.copy()
        if patient_key not in pm.columns:
            raise ValueError(f"--patient-key {patient_key!r} not in patient-meta")
        if cell_patient_key not in df.columns:
            raise ValueError(
                f"--cell-patient-key {cell_patient_key!r} not in cell-meta"
            )

        # coerce join keys to string for stable matching
        df[cell_patient_key] = df[cell_patient_key].astype(str)
        pm[patient_key] = pm[patient_key].astype(str)

        if patient_cols is not None:
            want = [patient_key] + [c for c in patient_cols if c != patient_key]
            missing = [c for c in want if c not in pm.columns]
            if missing:
                raise ValueError(f"--patient-cols missing: {missing}")
            pm = pm[want]
        # if join key names differ, keep both; if same name, merge on that
        if cell_patient_key == patient_key:
            df = df.merge(pm, on=patient_key, how=how_patient, suffixes=("", "_patient"))
        else:
            df = df.merge(
                pm,
                left_on=cell_patient_key,
                right_on=patient_key,
                how=how_patient,
                suffixes=("", "_patient"),
            )

    if df[barcode_col].duplicated().any():
        n = int(df[barcode_col].duplicated().sum())
        log(
            f"[add-meta] WARNING: {n} duplicated barcode(s) after merge; "
            "keeping last"
        )
        df = df[~df[barcode_col].duplicated(keep="last")]

    df = df.set_index(barcode_col)
    df.index.name = "barcode"
    return df


def assign_obs_columns(adata, meta: pd.DataFrame) -> None:
    """
    Attach all meta columns to adata.obs in one concat (avoids fragmented
    DataFrame PerformanceWarning from repeated column inserts).
    """
    if meta.shape[1] == 0:
        return
    meta = meta.copy()
    meta.index = adata.obs_names
    overlap = [c for c in meta.columns if c in adata.obs.columns]
    base = adata.obs.drop(columns=overlap) if overlap else adata.obs
    adata.obs = pd.concat([base, meta], axis=1)


def _write_adata(adata, out: Path, args: argparse.Namespace, extra_uns: dict) -> None:
    if not args.no_categorical:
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
    prev.update(extra_uns)
    adata.uns["conversion"] = prev

    out.parent.mkdir(parents=True, exist_ok=True)
    log(f"[add-meta] writing {out} ({adata.n_obs} × {adata.n_vars})")
    adata.write_h5ad(out, compression="gzip")
    log("[add-meta] done")


def run_patient_from_obs(adata, args: argparse.Namespace, out: Path) -> int:
    """Join patient/donor table using an existing adata.obs column as the key."""
    obs_key = args.obs_patient_key
    if obs_key not in adata.obs.columns:
        log(
            f"ERROR: --obs-patient-key {obs_key!r} not in adata.obs. "
            f"Columns: {list(adata.obs.columns)}"
        )
        return 1
    if not args.patient_key:
        log("ERROR: --obs-patient-key mode requires --patient-key")
        return 1
    if args.cell_meta or args.cell_barcode_col or args.cell_patient_key:
        log(
            "ERROR: --obs-patient-key cannot be combined with "
            "--cell-meta / --cell-barcode-col / --cell-patient-key"
        )
        return 1
    if args.subset_to_cell_meta:
        log(
            "ERROR: --subset-to-cell-meta does not apply with --obs-patient-key; "
            "use --how inner to drop cells whose obs key is missing from patient-meta"
        )
        return 1

    log(f"[add-meta] reading patient-meta: {args.patient_meta}")
    patient_meta = read_table(args.patient_meta)
    patient_key = resolve_column(
        patient_meta, args.patient_key, label="--patient-key"
    )
    log(
        f"[add-meta] patient join: adata.obs[{obs_key!r}] "
        f"↔ patient-meta[{patient_key!r}]"
    )

    obs_keys = adata.obs[obs_key]
    try:
        preflight_patient(
            obs_keys,
            patient_meta[patient_key],
            require_full=args.require_full_patient_match,
        )
    except PreflightError as exc:
        log(f"ERROR: preflight failed — no files written.\n  {exc}")
        return 1

    patient_cols = parse_col_list(args.patient_cols)
    pm = patient_meta.copy()
    pm[patient_key] = pm[patient_key].astype(str)
    if patient_cols is not None:
        want = [patient_key] + [c for c in patient_cols if c != patient_key]
        missing = [c for c in want if c not in pm.columns]
        if missing:
            log(f"ERROR: --patient-cols missing: {missing}")
            return 1
        pm = pm[want]
    if pm[patient_key].duplicated().any():
        n = int(pm[patient_key].duplicated().sum())
        log(
            f"[add-meta] WARNING: {n} duplicated patient-key row(s); keeping last"
        )
        pm = pm[~pm[patient_key].duplicated(keep="last")]
    pm = pm.set_index(patient_key)

    cell_keys = obs_keys.astype(str)
    matched = cell_keys.isin(pm.index)
    n_unmatched = int((~matched).sum())
    how = args.how
    if how == "inner":
        log(
            f"[add-meta] inner: keep {int(matched.sum())} / {adata.n_obs} cells "
            f"(drop {n_unmatched} without patient-meta)"
        )
    elif n_unmatched:
        log(
            f"[add-meta] WARNING: {n_unmatched} cell(s) have obs[{obs_key}] "
            "missing from patient-meta (will be NaN on left join)"
        )

    log(f"[add-meta] patient columns to attach: {list(pm.columns)}")
    if args.dry_run:
        log("[add-meta] --dry-run: preflight OK, not writing")
        return 0

    if how == "inner" and n_unmatched:
        adata = adata[matched].copy()
        cell_keys = adata.obs[obs_key].astype(str)

    # Don't overwrite the join key column in obs with a duplicate from patient
    attach_cols = [c for c in pm.columns if c != obs_key]
    overlap_cols = [c for c in attach_cols if c in adata.obs.columns]
    if overlap_cols:
        log(f"[add-meta] replacing existing obs columns: {overlap_cols}")

    joined = pm.reindex(cell_keys)
    joined.index = adata.obs_names
    assign_obs_columns(adata, joined[attach_cols])

    _write_adata(
        adata,
        out,
        args,
        {
            "metadata_patient_meta": str(args.patient_meta.resolve()),
            "metadata_patient_join": {
                "obs_key": obs_key,
                "patient_key": patient_key,
            },
        },
    )
    return 0


def run(args: argparse.Namespace) -> int:
    import anndata as ad

    h5ad_path = args.input.resolve()
    out = args.output.resolve()
    if out.suffix != ".h5ad":
        out = out.with_suffix(".h5ad")

    if not h5ad_path.is_file() or h5ad_path.suffix != ".h5ad":
        log(f"ERROR: --input must be an existing .h5ad, got: {h5ad_path}")
        return 1
    if out.exists() and not args.overwrite and not args.dry_run:
        log(f"ERROR: output exists (pass --overwrite): {out}")
        return 1
    if out.resolve() == h5ad_path and not args.overwrite and not args.dry_run:
        log("ERROR: in-place update requires --overwrite")
        return 1

    log(f"[add-meta] reading h5ad: {h5ad_path}")
    adata = ad.read_h5ad(h5ad_path)
    log(f"[add-meta] shape: {adata.n_obs} cells × {adata.n_vars} genes")

    # Mode: join patient-meta using existing obs column (no cell-meta file)
    if args.obs_patient_key:
        if not args.patient_meta:
            log("ERROR: --obs-patient-key requires --patient-meta")
            return 1
        return run_patient_from_obs(adata, args, out)

    if args.cell_meta is None:
        log(
            "ERROR: provide --cell-meta (and --cell-barcode-col), "
            "or --obs-patient-key with --patient-meta"
        )
        return 1
    if args.cell_barcode_col is None:
        log("ERROR: --cell-meta requires --cell-barcode-col")
        return 1
    if args.patient_meta and not (args.cell_patient_key and args.patient_key):
        log(
            "ERROR: --patient-meta with --cell-meta requires both "
            "--cell-patient-key and --patient-key "
            "(or use --obs-patient-key instead of --cell-meta)"
        )
        return 1
    if (args.cell_patient_key or args.patient_key) and not args.patient_meta:
        log("ERROR: --cell-patient-key/--patient-key require --patient-meta")
        return 1

    log(f"[add-meta] reading cell-meta: {args.cell_meta}")
    cell_meta = read_table(args.cell_meta)
    barcode_col = resolve_column(
        cell_meta, args.cell_barcode_col, label="--cell-barcode-col"
    )
    log(f"[add-meta] cell barcode column: {barcode_col!r}")

    patient_meta = None
    cell_patient_key = None
    patient_key = None
    if args.patient_meta:
        log(f"[add-meta] reading patient-meta: {args.patient_meta}")
        patient_meta = read_table(args.patient_meta)
        cell_patient_key = resolve_column(
            cell_meta, args.cell_patient_key, label="--cell-patient-key"
        )
        patient_key = resolve_column(
            patient_meta, args.patient_key, label="--patient-key"
        )
        log(
            f"[add-meta] patient join: cell-meta[{cell_patient_key!r}] "
            f"↔ patient-meta[{patient_key!r}]"
        )

    # Align barcodes for overlap checks
    raw_bc = cell_meta[barcode_col].astype(str)
    aligned_bc = align_barcodes(
        pd.Index(raw_bc),
        adata.obs_names,
        barcode_suffix=args.barcode_suffix,
        strip_barcode_suffix=args.strip_barcode_suffix,
    )
    cell_meta = cell_meta.copy()
    cell_meta[barcode_col] = aligned_bc.astype(str)

    if args.subset_to_cell_meta and args.require_full_barcode_overlap:
        log(
            "[add-meta] NOTE: --subset-to-cell-meta ignores "
            "--require-full-barcode-overlap (h5ad will be subset to cell-meta)"
        )

    try:
        preflight_barcode(
            adata.obs_names,
            pd.Index(cell_meta[barcode_col]),
            require_full=(
                args.require_full_barcode_overlap and not args.subset_to_cell_meta
            ),
        )
        if patient_meta is not None:
            preflight_patient(
                cell_meta[cell_patient_key],
                patient_meta[patient_key],
                require_full=args.require_full_patient_match,
            )
    except PreflightError as exc:
        log(f"ERROR: preflight failed — no files written.\n  {exc}")
        return 1

    cell_cols = parse_col_list(args.cell_cols)
    patient_cols = parse_col_list(args.patient_cols)

    try:
        merged = build_merged_meta(
            cell_meta,
            barcode_col,
            patient_meta=patient_meta,
            cell_patient_key=cell_patient_key,
            patient_key=patient_key,
            cell_cols=cell_cols,
            patient_cols=patient_cols,
            how_patient=args.how_patient,
        )
    except ValueError as exc:
        log(f"ERROR: {exc}")
        return 1

    log(
        f"[add-meta] merged table: {merged.shape[0]} rows × {merged.shape[1]} cols"
    )
    log(f"[add-meta] columns: {list(merged.columns)}")

    how = "inner" if args.subset_to_cell_meta else args.how
    obs_ids = pd.Index(adata.obs_names.astype(str))
    n_keep = int(obs_ids.isin(merged.index).sum())
    n_drop = int(adata.n_obs - n_keep)
    if how == "inner":
        log(
            f"[add-meta] subset-to-cell-meta/inner: keep {n_keep} / {adata.n_obs} "
            f"cells (drop {n_drop} without cell-meta)"
        )
    elif n_drop:
        log(
            f"[add-meta] WARNING: {n_drop} h5ad cell(s) lack cell-meta "
            f"(will be NaN). Pass --subset-to-cell-meta or --how inner to drop them."
        )

    if args.dry_run:
        log("[add-meta] --dry-run: preflight OK, not writing")
        return 0

    # Attach
    if how == "inner":
        keep = obs_ids.isin(merged.index)
        if n_drop:
            adata = adata[keep].copy()

    overlap_cols = [c for c in merged.columns if c in adata.obs.columns]
    if overlap_cols:
        log(f"[add-meta] replacing existing obs columns: {overlap_cols}")

    meta_aligned = merged.reindex(pd.Index(adata.obs_names.astype(str)))
    assign_obs_columns(adata, meta_aligned)

    extra = {"metadata_cell_meta": str(args.cell_meta.resolve())}
    if args.patient_meta:
        extra["metadata_patient_meta"] = str(args.patient_meta.resolve())
        extra["metadata_patient_join"] = {
            "cell_key": cell_patient_key,
            "patient_key": patient_key,
        }
    _write_adata(adata, out, args, extra)
    return 0


def build_argparser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--input", type=Path, required=True, help="Input .h5ad")
    p.add_argument(
        "--output",
        type=Path,
        required=True,
        help="Output .h5ad (use --overwrite to replace / in-place)",
    )
    p.add_argument(
        "--cell-meta",
        type=Path,
        default=None,
        help=(
            "Cell-level metadata table (.csv/.tsv/.txt, optionally .gz). "
            "Not required when using --obs-patient-key."
        ),
    )
    p.add_argument(
        "--patient-meta",
        type=Path,
        default=None,
        help="Optional patient/donor metadata table to merge onto cells",
    )
    p.add_argument(
        "--cell-barcode-col",
        default=None,
        help=(
            "Column in --cell-meta with cell barcodes matching adata.obs_names. "
            "Name or 0-based position (e.g. 0 for first column). "
            "Required with --cell-meta."
        ),
    )
    p.add_argument(
        "--cell-patient-key",
        default=None,
        help="Column in --cell-meta used to join patient-meta (e.g. orig.ident)",
    )
    p.add_argument(
        "--obs-patient-key",
        default=None,
        help=(
            "Join patient-meta using this existing adata.obs column "
            "(e.g. projid / samplename). No --cell-meta needed."
        ),
    )
    p.add_argument(
        "--patient-key",
        default=None,
        help="Column in --patient-meta to join on (e.g. individual)",
    )
    p.add_argument(
        "--cell-cols",
        default=None,
        help="Comma-separated cell-meta columns to keep (default: all)",
    )
    p.add_argument(
        "--patient-cols",
        default=None,
        help="Comma-separated patient-meta columns to keep (default: all)",
    )
    p.add_argument(
        "--how",
        choices=["left", "inner"],
        default="left",
        help="How to align merged meta to h5ad cells (default: left)",
    )
    p.add_argument(
        "--subset-to-cell-meta",
        action="store_true",
        help=(
            "Keep only cells present in --cell-meta (same as --how inner). "
            "Use when Seurat/annotated meta has fewer cells than the raw 10x h5ad."
        ),
    )
    p.add_argument(
        "--how-patient",
        choices=["left", "inner"],
        default="left",
        help="How to merge patient-meta onto cell-meta (default: left)",
    )
    p.add_argument(
        "--require-full-barcode-overlap",
        action="store_true",
        help="Fail preflight unless every h5ad cell is in cell-meta",
    )
    p.add_argument(
        "--require-full-patient-match",
        action="store_true",
        help="Fail preflight unless every cell patient-key is in patient-meta",
    )
    p.add_argument(
        "--barcode-suffix",
        default=None,
        help="Optional barcode suffix handling (e.g. -1); auto -1 if omitted",
    )
    p.add_argument(
        "--strip-barcode-suffix",
        default=None,
        help="Strip this suffix from cell-meta barcodes before matching",
    )
    p.add_argument(
        "--no-categorical",
        action="store_true",
        help="Do not convert object obs columns to category",
    )
    p.add_argument(
        "--dry-run",
        action="store_true",
        help="Run preflight / build merged columns, do not write h5ad",
    )
    p.add_argument(
        "--overwrite",
        action="store_true",
        help="Allow replacing an existing --output (including in-place)",
    )
    return p


def main(argv: Optional[List[str]] = None) -> int:
    args = build_argparser().parse_args(argv)
    try:
        return run(args)
    except FileNotFoundError as exc:
        log(f"ERROR: {exc}")
        return 1
    except Exception as exc:
        log(f"ERROR: {exc}")
        return 1


if __name__ == "__main__":
    sys.exit(main())
