#!/usr/bin/env python3
"""
Replace miRBase miRNA annotations in a hybrid small-RNA GTF with official
miRBase v22 / v22.1 GRCh38 coordinates, preserving all non-miRNA records.

Example:
  python3 update_mirbase_gtf.py \\
    --input-gtf ncRNA_human_spike_in.gtf \\
    --output-gtf out/ncRNA_human_spike_in_mirbase22.gtf

  # or with an explicit GFF3:
  python3 update_mirbase_gtf.py \\
    --input-gtf ncRNA_human_spike_in.gtf \\
    --output-gtf out/ncRNA_human_spike_in_mirbase22.gtf \\
    --mirbase-gff /data/work/HideLab/infrastructure/genomes/mirbase_v22/mirbase_v22_hsa.gff3
"""

from __future__ import annotations

import argparse
import os
import re
import sys
import tempfile
import urllib.request
from collections import defaultdict
from datetime import datetime, timezone
from typing import Dict, List, Optional, Sequence, Tuple

DEFAULT_MIRBASE_URL = "https://www.mirbase.org/ftp/CURRENT/genomes/hsa.gff3"
MIRBASE_VERSION_LABEL = "miRBase v22 (GRCh38)"

# Prefer lab infrastructure copy; fall back to download if none exist.
DEFAULT_MIRBASE_GFF_CANDIDATES = (
    "/data/work/HideLab/infrastructure/genomes/mirbase_v22/mirbase_v22_hsa.gff3",
    "/Users/Shared/Remote/data/work/HideLab/infrastructure/genomes/mirbase_v22/mirbase_v22_hsa.gff3",
)

HAIRPIN_TYPES = {"miRNA_primary_transcript", "hairpin"}
MATURE_TYPES = {"miRNA", "mature"}

ATTR_RE = re.compile(r'(\w+)\s+"([^"]*)"')
GFF_ATTR_RE = re.compile(r"([^=;\s]+)=([^;]*)")


def log(msg: str) -> None:
    print(msg, file=sys.stderr, flush=True)


def parse_gtf_attrs(attr_field: str) -> Dict[str, str]:
    return {k: v for k, v in ATTR_RE.findall(attr_field)}


def parse_gff_attrs(attr_field: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for k, v in GFF_ATTR_RE.findall(attr_field):
        out[k] = v.strip().strip('"')
    return out


def is_mirna_gtf_line(line: str) -> bool:
    if not line.strip() or line.startswith("#"):
        return False
    parts = line.rstrip("\n").split("\t")
    if len(parts) < 9:
        return False
    attrs = parse_gtf_attrs(parts[8])
    return attrs.get("gene_biotype") == "miRNA"


def version_key(s: str) -> Tuple:
    """Approximate GNU sort -V key for chromosome names."""
    parts = re.split(r"(\d+)", s)
    key = []
    for p in parts:
        if p == "":
            continue
        if p.isdigit():
            key.append((0, int(p)))
        else:
            key.append((1, p.lower()))
    return tuple(key)


def sort_key_record(rec: Tuple[str, int, int, str]) -> Tuple:
    chrom, start, end, _line = rec
    return (version_key(chrom), start, end)


def format_gtf_line(
    chrom: str,
    start: int,
    end: int,
    strand: str,
    gene_id: str,
    gene_name: str,
) -> str:
    # Match existing hybrid miRNA style: source/feature placeholders.
    attrs = (
        f'gene_id "{gene_id}"; '
        f'gene_name "{gene_name}"; '
        f'gene_biotype "miRNA";'
    )
    return "\t".join(
        [
            chrom,
            "source",
            "feature",
            str(start),
            str(end),
            "score",
            strand if strand in {"+", "-"} else ".",
            "frame",
            attrs,
        ]
    )


def accession_from_attrs(
    attrs: Dict[str, str], prefer_prefix: Optional[str] = None
) -> Optional[str]:
    """Prefer Alias / Accession / ID that looks like MI* or MIMAT*."""
    candidates: List[str] = []
    for key in ("Alias", "Accession", "ID", "Name"):
        val = attrs.get(key)
        if not val:
            continue
        for piece in val.split(","):
            piece = piece.strip()
            if piece:
                candidates.append(piece)

    def ok(x: str) -> bool:
        if prefer_prefix == "MI":
            return bool(re.fullmatch(r"MI\d+", x))
        if prefer_prefix == "MIMAT":
            return bool(re.fullmatch(r"MIMAT\d+", x))
        return bool(re.fullmatch(r"(?:MI|MIMAT)\d+", x))

    for c in candidates:
        if ok(c):
            return c
    for c in candidates:
        if c.startswith("MI"):
            return c.split("_")[0]
    return None


def resolve_default_mirbase_gff() -> Optional[str]:
    for path in DEFAULT_MIRBASE_GFF_CANDIDATES:
        if os.path.isfile(path):
            return path
    return None


def download_mirbase_gff(url: str, dest_path: str) -> None:
    log(f"[download] fetching {url}")
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "update_mirbase_gtf/1.0 (+lab-toolkit)"},
    )
    with urllib.request.urlopen(req, timeout=120) as resp, open(
        dest_path, "wb"
    ) as out:
        while True:
            chunk = resp.read(1024 * 256)
            if not chunk:
                break
            out.write(chunk)
    size = os.path.getsize(dest_path)
    log(f"[download] wrote {dest_path} ({size:,} bytes)")


def filter_non_mirna(input_gtf: str) -> Tuple[List[str], int, int]:
    kept: List[str] = []
    n_mirna = 0
    n_other = 0
    with open(input_gtf, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            if is_mirna_gtf_line(line):
                n_mirna += 1
                continue
            kept.append(line.rstrip("\n"))
            n_other += 1
    log(f"[filter] input miRNA lines discarded: {n_mirna:,}")
    log(f"[filter] non-miRNA lines preserved: {n_other:,}")
    return kept, n_mirna, n_other


def parse_mirbase_gff3(
    gff_path: str,
) -> Tuple[List[Tuple], List[Tuple]]:
    """
    Returns:
      hairpins: list of (chrom, start, end, strand, gene_id, gene_name)
      matures:  list of (chrom, start, end, strand, base_accession, gene_name)
    """
    hairpins: List[Tuple] = []
    matures: List[Tuple] = []
    n_skip = 0

    with open(gff_path, "r", encoding="utf-8", errors="replace") as fh:
        for lineno, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                n_skip += 1
                continue
            chrom, _src, ftype, start_s, end_s, _score, strand, _phase, attr_s = (
                parts[:9]
            )
            try:
                start, end = int(start_s), int(end_s)
            except ValueError:
                n_skip += 1
                continue
            attrs = parse_gff_attrs(attr_s)
            name = attrs.get("Name") or attrs.get("name") or ""

            if ftype in HAIRPIN_TYPES:
                acc = accession_from_attrs(attrs, prefer_prefix="MI")
                if not acc:
                    log(
                        f"[warn] hairpin missing MI accession at "
                        f"{gff_path}:{lineno}"
                    )
                    n_skip += 1
                    continue
                hairpins.append((chrom, start, end, strand, acc, name or acc))
            elif ftype in MATURE_TYPES:
                acc = accession_from_attrs(attrs, prefer_prefix="MIMAT")
                if not acc:
                    acc = accession_from_attrs(attrs)
                if not acc or not acc.startswith("MIMAT"):
                    log(
                        f"[warn] mature missing MIMAT accession at "
                        f"{gff_path}:{lineno}"
                    )
                    n_skip += 1
                    continue
                base = acc.split("_")[0]
                matures.append((chrom, start, end, strand, base, name or base))
            else:
                n_skip += 1

    log(f"[mirbase] hairpins (precursors): {len(hairpins):,}")
    log(f"[mirbase] mature products:       {len(matures):,}")
    if n_skip:
        log(f"[mirbase] skipped/other GFF lines: {n_skip:,}")
    return hairpins, matures


def assign_mature_gene_ids(
    matures: Sequence[Tuple],
) -> List[Tuple[str, int, int, str, str, str]]:
    """
    Group by MIMAT accession; sort loci by chrom/start/end; first keeps bare ID,
    subsequent get _1, _2, ...
    """
    by_acc: Dict[str, List[Tuple]] = defaultdict(list)
    for chrom, start, end, strand, base, name in matures:
        by_acc[base].append((chrom, start, end, strand, name))

    out: List[Tuple[str, int, int, str, str, str]] = []
    multi = 0
    for base, loci in by_acc.items():
        loci_sorted = sorted(
            loci, key=lambda x: (version_key(x[0]), x[1], x[2], x[3])
        )
        if len(loci_sorted) > 1:
            multi += 1
        for i, (chrom, start, end, strand, name) in enumerate(loci_sorted):
            gene_id = base if i == 0 else f"{base}_{i}"
            out.append((chrom, start, end, strand, gene_id, name))
    log(f"[mirbase] multi-locus mature accessions: {multi:,}")
    return out


def records_to_lines(
    hairpins: Sequence[Tuple],
    matures_resolved: Sequence[Tuple],
) -> List[str]:
    lines: List[str] = []
    for chrom, start, end, strand, gene_id, gene_name in hairpins:
        lines.append(
            format_gtf_line(chrom, start, end, strand, gene_id, gene_name)
        )
    for chrom, start, end, strand, gene_id, gene_name in matures_resolved:
        lines.append(
            format_gtf_line(chrom, start, end, strand, gene_id, gene_name)
        )
    return lines


def merge_and_sort(
    non_mirna: Sequence[str], mirna_lines: Sequence[str]
) -> List[str]:
    records: List[Tuple[str, int, int, str]] = []

    def add_line(line: str) -> None:
        parts = line.split("\t")
        if len(parts) < 5:
            records.append(("~", 10**12, 10**12, line))
            return
        chrom = parts[0]
        try:
            start, end = int(parts[3]), int(parts[4])
        except ValueError:
            records.append((chrom, 10**12, 10**12, line))
            return
        records.append((chrom, start, end, line))

    for line in non_mirna:
        add_line(line)
    for line in mirna_lines:
        add_line(line)

    records.sort(key=sort_key_record)
    return [r[3] for r in records]


def write_readme(
    readme_path: str,
    *,
    input_gtf: str,
    output_gtf: str,
    mirbase_source: str,
    mirbase_version: str,
    n_total: int,
    n_non_mirna: int,
    n_hairpin: int,
    n_mature: int,
    n_old_mirna: int,
    script_name: str,
) -> None:
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S %Z")
    local_or_url = (
        mirbase_source
        if not mirbase_source.startswith("http")
        else DEFAULT_MIRBASE_URL
    )
    body = f"""# Hybrid small-RNA GTF update — {mirbase_version}

## Provenance

| Field | Value |
|-------|-------|
| Generated (UTC) | {ts} |
| Input hybrid GTF | `{os.path.abspath(input_gtf)}` |
| Output GTF | `{os.path.abspath(output_gtf)}` |
| miRBase source | `{mirbase_source}` |
| Annotation version | {mirbase_version} |
| Generator script | `{script_name}` |

## What changed

- **Removed** older miRBase miRNA rows from the input GTF (`gene_biotype "miRNA"`; {n_old_mirna:,} lines).
- **Inserted** official miRBase GRCh38 hairpin and mature coordinates converted to the hybrid GTF style:
  - columns 2–3 fixed as `source` / `feature` (Manatee / lab-toolkit compatibility)
  - attributes: `gene_id`, `gene_name`, `gene_biotype "miRNA"`
  - hairpin `gene_id` = `MI…` accession
  - mature `gene_id` = `MIMAT…`; multi-locus products use `MIMAT…`, `MIMAT…_1`, `MIMAT…_2`, … after version-sort of chromosome then start/end
- **Preserved** all non-miRNA host / spike-in records unchanged (Ensembl/GENCODE-style `ENSG…`, `spike_in`, etc.).

## Feature counts

| Category | Count |
|----------|------:|
| Total output lines | {n_total:,} |
| Preserved non-miRNA | {n_non_mirna:,} |
| miRBase hairpin precursors | {n_hairpin:,} |
| miRBase mature miRNAs | {n_mature:,} |

## Reproduction

```bash
python3 {script_name} \\
  --input-gtf {os.path.abspath(input_gtf)} \\
  --output-gtf {os.path.abspath(output_gtf)} \\
  --mirbase-gff {local_or_url}
```

If `--mirbase-gff` is omitted, the script uses the first existing lab path
under `DEFAULT_MIRBASE_GFF_CANDIDATES`, otherwise downloads:

`{DEFAULT_MIRBASE_URL}`

## Sort order

Output is sorted equivalently to:

```bash
sort -k1,1V -k4,4n -k5,5n
```

Chromosome names are mixed (`chr*` for miRBase; bare Ensembl names / `MT` / spike contigs for background).
"""
    with open(readme_path, "w", encoding="utf-8") as fh:
        fh.write(body)
    log(f"[readme] wrote {readme_path}")


def build_argparser() -> argparse.ArgumentParser:
    default_gff = resolve_default_mirbase_gff()
    p = argparse.ArgumentParser(
        description=(
            "Replace miRBase miRNA annotations in a hybrid small-RNA GTF with "
            "official miRBase v22 GRCh38 GFF3 coordinates, preserving "
            "non-miRNA records."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument(
        "--input-gtf",
        required=True,
        help="Existing hybrid GTF (miRBase + host ncRNA / spike-ins).",
    )
    p.add_argument(
        "--output-gtf",
        required=True,
        help="Path for the updated hybrid GTF.",
    )
    p.add_argument(
        "--mirbase-gff",
        default=default_gff,
        help=(
            "Local miRBase GRCh38 GFF3. Default searches lab infrastructure "
            f"paths ({DEFAULT_MIRBASE_GFF_CANDIDATES[0]}). "
            f"If none found and this is omitted, download from {DEFAULT_MIRBASE_URL}."
        ),
    )
    p.add_argument(
        "--mirbase-url",
        default=DEFAULT_MIRBASE_URL,
        help="URL used when no local --mirbase-gff is available.",
    )
    p.add_argument(
        "--readme",
        default=None,
        help="README path (default: README.md beside --output-gtf).",
    )
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_argparser().parse_args(argv)
    script_name = os.path.basename(__file__)

    if not os.path.isfile(args.input_gtf):
        log(f"ERROR: input GTF not found: {args.input_gtf}")
        return 1

    out_dir = os.path.dirname(os.path.abspath(args.output_gtf)) or "."
    os.makedirs(out_dir, exist_ok=True)
    readme_path = args.readme or os.path.join(out_dir, "README.md")

    tmp_dir = tempfile.mkdtemp(prefix="mirbase_gtf_")
    downloaded = False
    gff_path = args.mirbase_gff
    mirbase_source: str

    try:
        if gff_path:
            if not os.path.isfile(gff_path):
                log(f"ERROR: --mirbase-gff not found: {gff_path}")
                return 1
            mirbase_source = os.path.abspath(gff_path)
            log(f"[mirbase] using local GFF3: {mirbase_source}")
        else:
            log(
                "[mirbase] no local GFF3 found; "
                f"downloading from {args.mirbase_url}"
            )
            gff_path = os.path.join(tmp_dir, "hsa.gff3")
            download_mirbase_gff(args.mirbase_url, gff_path)
            downloaded = True
            mirbase_source = args.mirbase_url

        non_mirna, n_old_mirna, n_non_mirna = filter_non_mirna(args.input_gtf)
        hairpins, matures = parse_mirbase_gff3(gff_path)
        matures_resolved = assign_mature_gene_ids(matures)
        mirna_lines = records_to_lines(hairpins, matures_resolved)
        log(f"[convert] miRNA GTF lines generated: {len(mirna_lines):,}")

        merged = merge_and_sort(non_mirna, mirna_lines)
        with open(args.output_gtf, "w", encoding="utf-8") as fh:
            for line in merged:
                fh.write(line + "\n")
        log(f"[write] {args.output_gtf} ({len(merged):,} lines)")

        write_readme(
            readme_path,
            input_gtf=args.input_gtf,
            output_gtf=args.output_gtf,
            mirbase_source=mirbase_source,
            mirbase_version=MIRBASE_VERSION_LABEL,
            n_total=len(merged),
            n_non_mirna=n_non_mirna,
            n_hairpin=len(hairpins),
            n_mature=len(matures_resolved),
            n_old_mirna=n_old_mirna,
            script_name=script_name,
        )

        log(
            f"[done] non-miRNA={n_non_mirna:,} hairpin={len(hairpins):,} "
            f"mature={len(matures_resolved):,} total={len(merged):,}"
        )
        return 0
    finally:
        try:
            for name in os.listdir(tmp_dir):
                try:
                    os.remove(os.path.join(tmp_dir, name))
                except OSError:
                    pass
            os.rmdir(tmp_dir)
            if downloaded:
                log("[cleanup] removed temporary miRBase download")
        except OSError:
            pass


if __name__ == "__main__":
    sys.exit(main())
