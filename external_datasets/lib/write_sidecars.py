#!/usr/bin/env python3
"""Write top-level vault sidecars for external datasets (backfill-friendly).

Emits next to download|files/ and custom/:
  dataset_manifest.json, samplesheet.csv, PROVENANCE.md

Does not re-fetch. checksums.sha256 is produced by intake/hash_dataset.sh.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

SAMPLESHEET_COLUMNS = [
    "sample_id",
    "donor_id",
    "assay",
    "tissue",
    "condition",
    "sex",
    "age_or_stage",
    "batch",
    "file_path_1",
    "file_path_2",
    "md5_1",
    "md5_2",
]

SIDECAR_NAMES = (
    "dataset_manifest.json",
    "samplesheet.csv",
    "checksums.sha256",
    "PROVENANCE.md",
)


def _detect_data_repo(explicit: Optional[str] = None) -> Path:
    if explicit:
        return Path(explicit).resolve()
    env = os.environ.get("DATA_REPO")
    if env:
        return Path(env).resolve()
    for candidate in (
        Path("/data/work/HideLab/data_repo"),
        Path("/Users/Shared/Remote/data/work/HideLab/data_repo"),
    ):
        if (candidate / "metadata" / "datasets_external.tsv").is_file():
            return candidate.resolve()
    raise SystemExit(
        "FATAL: set DATA_REPO to the data_repo root "
        "(e.g. export DATA_REPO=/data/work/HideLab/data_repo)"
    )


def _read_tsv(path: Path) -> Tuple[List[str], List[Dict[str, str]]]:
    if not path.is_file():
        return [], []
    with path.open(newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = [{k: (v if v is not None else "") for k, v in row.items()} for row in reader]
        return list(reader.fieldnames or []), rows


def _map_access_tier(raw: str) -> str:
    raw = (raw or "").strip().lower()
    if raw in ("controlled", "dua_controlled"):
        return "dua_controlled"
    return "open"


def _primary_accession(accessions: str) -> str:
    parts = [p.strip() for p in (accessions or "").split(";") if p.strip()]
    return parts[0] if parts else ""


def _verbatim_subdir(vault: Path) -> str:
    if (vault / "files").is_dir():
        return "files"
    if (vault / "download").is_dir():
        return "download"
    return "download"


def _vault_has_content(vault: Path) -> bool:
    for name in ("files", "download"):
        d = vault / name
        if d.is_dir():
            for p in d.rglob("*"):
                if p.is_file() and not p.name.startswith("."):
                    return True
    for p in vault.iterdir():
        if p.is_file() and p.name not in SIDECAR_NAMES and not p.name.startswith("."):
            return True
    return False


def _sidecars_written(vault: Path) -> bool:
    """True when write_sidecars outputs exist (checksums.sha256 is from hash_dataset.sh)."""
    return all(
        (vault / n).is_file()
        for n in ("dataset_manifest.json", "samplesheet.csv", "PROVENANCE.md")
    )


def _load_dataset_row(meta: Path, dataset_id: str) -> Dict[str, str]:
    _, rows = _read_tsv(meta / "datasets_external.tsv")
    for row in rows:
        if row.get("dataset_id") == dataset_id:
            return row
    raise SystemExit(f"FATAL: dataset_id '{dataset_id}' not in datasets_external.tsv")


def _list_backfill_ids(meta: Path, data_repo: Path) -> List[str]:
    _, rows = _read_tsv(meta / "datasets_external.tsv")
    out: List[str] = []
    for row in rows:
        ds = row.get("dataset_id") or ""
        vp = row.get("vault_path") or ""
        if not ds or not vp:
            continue
        vault = data_repo / vp
        if vault.is_dir() and _vault_has_content(vault):
            out.append(ds)
    return out


def _subjects_for_dataset(meta: Path, dataset_id: str) -> Dict[str, Dict[str, str]]:
    _, rows = _read_tsv(meta / "external" / "subjects.tsv")
    return {
        r["subject_id"]: r
        for r in rows
        if r.get("dataset_id") == dataset_id and r.get("subject_id")
    }


def _samples_for_subjects(
    meta: Path, subject_ids: Iterable[str]
) -> List[Dict[str, str]]:
    wanted = set(subject_ids)
    if not wanted:
        return []
    _, rows = _read_tsv(meta / "external" / "samples.tsv")
    return [r for r in rows if r.get("subject_id") in wanted]


def _organism_from_subjects(subjects: Dict[str, Dict[str, str]]) -> str:
    for s in subjects.values():
        sp = (s.get("species") or "").strip().lower()
        if sp in ("human", "homo sapiens", "hsapiens"):
            return "Homo sapiens"
        if sp:
            return s.get("species") or "Homo sapiens"
    return "Homo sapiens"


def _build_samplesheet_rows(
    subjects: Dict[str, Dict[str, str]], samples: Sequence[Dict[str, str]]
) -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    for s in samples:
        sub = subjects.get(s.get("subject_id") or "", {})
        donor = (sub.get("source_donor_id") or "").strip() or (s.get("subject_id") or "")
        condition = (sub.get("source_diagnosis_label") or sub.get("diagnosis") or "").strip()
        tissue = (s.get("brain_region") or s.get("tissue") or "").strip()
        rows.append(
            {
                "sample_id": s.get("sample_id") or "",
                "donor_id": donor,
                "assay": s.get("assay_type") or "",
                "tissue": tissue,
                "condition": condition,
                "sex": sub.get("sex") or "",
                "age_or_stage": sub.get("age_at_collection") or "",
                "batch": s.get("batch") or "",
                "file_path_1": "",
                "file_path_2": "",
                "md5_1": "",
                "md5_2": "",
            }
        )
    return rows


def _processed_file_rows(meta: Path, dataset_id: str) -> List[Dict[str, str]]:
    _, rows = _read_tsv(meta / "external_files_processed.tsv")
    return [r for r in rows if r.get("dataset_id") == dataset_id]


def _write_samplesheet(path: Path, rows: Sequence[Dict[str, str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=SAMPLESHEET_COLUMNS)
        writer.writeheader()
        for row in rows:
            writer.writerow({c: row.get(c, "") for c in SAMPLESHEET_COLUMNS})


def _write_provenance(
    path: Path,
    *,
    dataset_id: str,
    ds: Dict[str, str],
    vault: Path,
    verbatim: str,
    file_rows: Sequence[Dict[str, str]],
    backfill: bool,
) -> None:
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    lines = [
        f"# Provenance — `{dataset_id}`",
        "",
        f"- Generated: `{now}`",
        f"- Mode: `{'backfill' if backfill else 'write'}` (no re-fetch)",
        f"- Vault: `{ds.get('vault_path', '')}`",
        f"- Verbatim subdir: `{verbatim}/`",
        f"- Source: `{ds.get('source', '')}`",
        f"- Accessions: `{ds.get('accessions', '')}`",
        f"- DOI: `{ds.get('doi', '')}`",
        f"- Retrieved on (registry): `{ds.get('retrieved_on', '')}`",
        "",
        "## Registry file list (`external_files_processed.tsv`)",
        "",
    ]
    if not file_rows:
        lines.append("_No processed-file rows in registry for this dataset._")
        lines.append("")
    else:
        lines.append("| file_name | retrieval_method | source_uri |")
        lines.append("|-----------|------------------|------------|")
        for r in file_rows:
            uri = (r.get("source_uri") or "").replace("|", "\\|")
            lines.append(
                f"| `{r.get('file_name', '')}` | `{r.get('retrieval_method', '')}` | {uri} |"
            )
        lines.append("")
    lines.extend(
        [
            "## Notes",
            "",
            "- Sidecars sit at the vault top level for Nextflow/Snakemake/rclone filters.",
            f"- SHA256 hashes of `{verbatim}/**` + `samplesheet.csv` are written by "
            "`intake/hash_dataset.sh` → `checksums.sha256`.",
            "- `custom/` is a lab overlay and is not included in the default hash set.",
            "- Original fetch CLIs may be reconstructed from "
            "`$DATA_REPO/checksums/external/md5_run_*.log` and "
            "`data_repo/tools/external_intake/fetch_processed.sh`.",
            f"- Absolute vault path at generation time: `{vault}`",
            "",
        ]
    )
    path.write_text("\n".join(lines), encoding="utf-8")


def write_for_dataset(
    data_repo: Path,
    dataset_id: str,
    *,
    force: bool = False,
    dry_run: bool = False,
    backfill: bool = False,
    downloaded_by: Optional[str] = None,
) -> str:
    meta = data_repo / "metadata"
    ds = _load_dataset_row(meta, dataset_id)
    vault_rel = ds.get("vault_path") or ""
    vault = data_repo / vault_rel
    if not vault.is_dir():
        raise SystemExit(f"FATAL: vault missing: {vault}")

    if _sidecars_written(vault) and not force:
        return f"SKIP  {dataset_id} (sidecars exist; pass --force)"

    subjects = _subjects_for_dataset(meta, dataset_id)
    samples = _samples_for_subjects(meta, subjects.keys())
    sheet_rows = _build_samplesheet_rows(subjects, samples)
    file_rows = _processed_file_rows(meta, dataset_id)
    verbatim = _verbatim_subdir(vault)

    status = "complete" if sheet_rows else "samplesheet_incomplete"
    if not _vault_has_content(vault):
        status = "partial"

    who = downloaded_by or os.environ.get("USER") or os.environ.get("LOGNAME") or "unknown"
    manifest = {
        "dataset_id": dataset_id,
        "origin": "external",
        "source_repository": ds.get("source") or "",
        "accession": _primary_accession(ds.get("accessions") or ""),
        "accessions": ds.get("accessions") or "",
        "pmid_or_doi": ds.get("doi") or "",
        "assay": ds.get("assay_types") or "",
        "organism": _organism_from_subjects(subjects),
        "genome_build": ds.get("genome_build") or None,
        "access_tier": _map_access_tier(ds.get("access_tier") or ""),
        "dua_reference": (ds.get("access_note") or None) or None,
        "sample_count": len(sheet_rows),
        "downloaded_by": who,
        "download_date": ds.get("retrieved_on") or "",
        "status": status,
        "vault_path": vault_rel,
        "verbatim_subdir": verbatim,
        "short_name": ds.get("short_name") or "",
        "counts_format": ds.get("counts_format") or None,
        "backfill": backfill,
        "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }

    if dry_run:
        return (
            f"DRY   {dataset_id} → {vault} "
            f"(samples={len(sheet_rows)} status={status} verbatim={verbatim}/)"
        )

    vault.mkdir(parents=True, exist_ok=True)
    (vault / "dataset_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=False) + "\n", encoding="utf-8"
    )
    _write_samplesheet(vault / "samplesheet.csv", sheet_rows)
    _write_provenance(
        vault / "PROVENANCE.md",
        dataset_id=dataset_id,
        ds=ds,
        vault=vault,
        verbatim=verbatim,
        file_rows=file_rows,
        backfill=backfill,
    )
    return f"OK    {dataset_id} status={status} samples={len(sheet_rows)} → {vault}"


def main(argv: Optional[Sequence[str]] = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-repo", default=None, help="Override DATA_REPO")
    p.add_argument("--dataset-id", action="append", dest="dataset_ids", default=[])
    p.add_argument(
        "--backfill-existing",
        action="store_true",
        help="Write sidecars for every datasets_external.tsv row whose vault has content",
    )
    p.add_argument("--force", action="store_true", help="Overwrite existing sidecars")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--downloaded-by", default=None)
    args = p.parse_args(argv)

    data_repo = _detect_data_repo(args.data_repo)
    meta = data_repo / "metadata"

    ids: List[str] = list(args.dataset_ids)
    if args.backfill_existing:
        ids = _list_backfill_ids(meta, data_repo)
        if args.dataset_ids:
            wanted = set(args.dataset_ids)
            ids = [i for i in ids if i in wanted]
    elif not ids:
        p.error("pass --dataset-id ID and/or --backfill-existing")

    if not ids:
        print("No datasets to process.", file=sys.stderr)
        return 1

    rc = 0
    for dsid in ids:
        try:
            msg = write_for_dataset(
                data_repo,
                dsid,
                force=args.force,
                dry_run=args.dry_run,
                backfill=True,
                downloaded_by=args.downloaded_by,
            )
            print(msg)
        except SystemExit as e:
            print(str(e), file=sys.stderr)
            rc = 1
        except Exception as e:  # noqa: BLE001 — surface per-dataset failures
            print(f"FAIL  {dsid}: {e}", file=sys.stderr)
            rc = 1
    return rc


if __name__ == "__main__":
    sys.exit(main())
