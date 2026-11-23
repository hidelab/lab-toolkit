#!/usr/bin/env python3
"""
Build a simple transcriptome FASTA from GTF intervals + genome (samtools faidx).
Used for BOWTIE_TRANSCRIPTOME when params.transcriptome_index is unset.
miRNA features get ±5 nt padding (Manatee-like).
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from typing import Dict, List, Tuple


def parse_gtf(path: str) -> List[Tuple[str, str, int, int, str]]:
    """Return list of (chrom, strand, start, end, gene_id) 1-based inclusive."""
    feats = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            chrom, _src, ftype, start, end, _score, strand, _frame, attrs = cols
            if ftype not in ("exon", "miRNA", "transcript", "gene"):
                # Prefer exon; also keep gene/transcript if no exons later
                if ftype not in ("gene", "transcript"):
                    continue
            try:
                s, e = int(start), int(end)
            except ValueError:
                continue
            gene_id = None
            biotype = ""
            for part in attrs.split(";"):
                part = part.strip()
                if part.startswith("gene_id"):
                    gene_id = part.split(" ", 1)[1].strip().strip('"')
                if "gene_biotype" in part or "gene_type" in part:
                    biotype = part.split(" ", 1)[-1].strip().strip('"')
            if not gene_id:
                continue
            if ftype == "miRNA" or biotype == "miRNA":
                s = max(1, s - 5)
                e = e + 5
            feats.append((chrom, strand, s, e, gene_id))
    # Prefer exons: if any exon-like present keep those with gene_id uniqueness by interval
    return feats


def faidx_seq(genome: str, chrom: str, start: int, end: int) -> str:
    region = f"{chrom}:{start}-{end}"
    try:
        out = subprocess.check_output(
            ["samtools", "faidx", genome, region],
            stderr=subprocess.DEVNULL,
            text=True,
        )
    except subprocess.CalledProcessError:
        return ""
    lines = out.strip().split("\n")
    return "".join(lines[1:]).upper().replace("N", "")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--genome", required=True)
    ap.add_argument("-o", "--output", required=True)
    args = ap.parse_args()

    # Ensure fai exists
    subprocess.run(["samtools", "faidx", args.genome], check=False)

    feats = parse_gtf(args.gtf)
    # Deduplicate by gene_id keeping max span
    best: Dict[str, Tuple[str, str, int, int]] = {}
    for chrom, strand, s, e, gid in feats:
        if gid not in best:
            best[gid] = (chrom, strand, s, e)
        else:
            c0, st0, s0, e0 = best[gid]
            best[gid] = (chrom, strand, min(s0, s), max(e0, e))

    n = 0
    with open(args.output, "w", encoding="utf-8") as out:
        for gid, (chrom, strand, s, e) in sorted(best.items()):
            seq = faidx_seq(args.genome, chrom, s, e)
            if not seq or "N" in seq:
                continue
            out.write(f">{gid}\n{seq}\n")
            n += 1

    print(f"wrote {n} transcripts to {args.output}", file=sys.stderr)
    return 0 if n > 0 else 1


if __name__ == "__main__":
    sys.exit(main())
