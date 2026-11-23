#!/usr/bin/env python3
"""
Move UMI from the FASTQ read name (umi_tools extract) onto the 5' end of the
sequence/quality, then *remove* reads whose insert matches a control oligo.

Control filter (inverted keep-logic):
  - Drop insert if first len(control) bases match control_seq within
    control_max_mismatch (default 2).
  - Keep all other inserts (biological miRNA / other) and prepend UMI.

Expected umi_tools header form (last underscore field is the UMI):
  @READID_UMI  or  @READID UMI=XXXX ...

Input/output: gzipped or plain FASTQ (auto-detected by .gz suffix).
"""

from __future__ import annotations

import argparse
import gzip
import sys
from typing import Iterator, TextIO, Tuple


def open_text(path: str, mode: str = "rt") -> TextIO:
    if path.endswith(".gz"):
        return gzip.open(path, mode)  # type: ignore[return-value]
    return open(path, mode, encoding="utf-8")


def hamming(a: str, b: str) -> int:
    if len(a) != len(b):
        return max(len(a), len(b))
    return sum(x != y for x, y in zip(a, b))


def extract_umi(header: str, umi_len: int) -> Tuple[str, str]:
    """
    Return (clean_header_without_umi, umi).
    Prefers the trailing '_UMI' convention from umi_tools extract.
    """
    body = header[1:].strip() if header.startswith("@") else header.strip()

    if "_" in body:
        left, right = body.rsplit("_", 1)
        umi_cand = right.split()[0]
        if len(umi_cand) == umi_len and set(umi_cand.upper()) <= set("ACGTN"):
            return f"@{left}", umi_cand.upper()

    for token in body.split():
        if token.upper().startswith("UMI="):
            umi = token.split("=", 1)[1].upper()
            if len(umi) == umi_len:
                clean = "@" + " ".join(
                    t for t in body.split() if not t.upper().startswith("UMI=")
                )
                return clean, umi

    raise ValueError(f"Could not parse UMI (len={umi_len}) from header: {header[:120]}")


def iter_fastq(fh: TextIO) -> Iterator[Tuple[str, str, str, str]]:
    while True:
        h = fh.readline()
        if not h:
            return
        s = fh.readline()
        p = fh.readline()
        q = fh.readline()
        if not q:
            raise ValueError("Truncated FASTQ record")
        yield h.rstrip("\n"), s.rstrip("\n"), p.rstrip("\n"), q.rstrip("\n")


def is_control_insert(insert: str, control: str, max_mismatch: int) -> bool:
    """True if insert prefix matches the control oligo within max_mismatch."""
    ctrl_len = len(control)
    if len(insert) < ctrl_len:
        return False
    return hamming(insert[:ctrl_len], control) <= max_mismatch


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("-i", "--input", required=True, help="Input FASTQ (.gz OK)")
    ap.add_argument("-o", "--output", required=True, help="Output FASTQ (.gz OK)")
    ap.add_argument("--umi-length", type=int, default=12)
    ap.add_argument("--umi-qual", default="I", help="Phred char repeated for UMI bases")
    ap.add_argument(
        "--control-seq",
        default="GTACTCGGCTTACGATCGTAA",
        help="Control oligo to drop when insert prefix matches",
    )
    ap.add_argument("--control-max-mismatch", type=int, default=2)
    ap.add_argument(
        "--stats",
        default=None,
        help="Optional TSV path for pass/removed counts",
    )
    args = ap.parse_args()

    umi_qual = (args.umi_qual * args.umi_length)[: args.umi_length]
    control = (args.control_seq or "").upper()

    n_total = n_pass = n_removed_ctrl = n_fail_umi = 0

    with open_text(args.input, "rt") as fin, open_text(args.output, "wt") as fout:
        for header, seq, plus, qual in iter_fastq(fin):
            n_total += 1
            try:
                clean_h, umi = extract_umi(header, args.umi_length)
            except ValueError:
                n_fail_umi += 1
                continue

            insert = seq.upper()
            # Drop control oligo reads; keep biological inserts
            if control and is_control_insert(
                insert, control, args.control_max_mismatch
            ):
                n_removed_ctrl += 1
                continue

            new_seq = umi + seq
            new_qual = umi_qual + qual
            fout.write(
                f"{clean_h}\n{new_seq}\n{plus if plus.startswith('+') else '+'}\n{new_qual}\n"
            )
            n_pass += 1

    if args.stats:
        with open(args.stats, "w", encoding="utf-8") as sf:
            sf.write("metric\tvalue\n")
            sf.write(f"total_reads\t{n_total}\n")
            sf.write(f"pass\t{n_pass}\n")
            sf.write(f"removed_control\t{n_removed_ctrl}\n")
            sf.write(f"fail_umi_parse\t{n_fail_umi}\n")

    print(
        f"[reorder] total={n_total} pass={n_pass} "
        f"removed_control={n_removed_ctrl} fail_umi_parse={n_fail_umi}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
