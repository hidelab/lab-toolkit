#!/usr/bin/env python3
"""
Build sample × feature count matrices from per-sample MANATEE (and optional
miRDeep2) quantification outputs.

MANATEE counts table (*_Manatee_counts.tsv):
  - manatee_mature_counts.tsv       — MIMAT* aggregated Count (+ gene_name)
  - manatee_unique_mature_counts.tsv— MIMAT* Unique Reads
  - manatee_hairpin_counts.tsv      — MI* (non-MIMAT) Count (pre-miRNA features)
  - manatee_spike_in_counts.tsv     — spike-in features
  - manatee_other_counts.tsv        — remaining non-miRNA / non-spike features
  - manatee_mirna_fraction_summary.tsv — mature vs hairpin fractions per sample

MANATEE isomiRs (*_Manatee_isomirs.tsv):
  - manatee_isomir_counts.tsv            — RAW: gene_name|sequence as MANATEE reported
  - manatee_isomir_normalized_counts.tsv — 5′→3′ sense-oriented; RC merges + audit cols
  - manatee_seed_counts.tsv              — gene_name|seed from normalized seqs (nts 2–8)
  - manatee_seed_collapsed_counts.tsv    — seed only; sums across miRNAs

Optional --mature-fasta: miRBase mature.fa for sense orientation reference.
Optional --gtf: gene_id → gene_name for ID-keyed matrices.
Optional --sample-filter: substring or fnmatch glob; only matching samples/files
are included (match against basename or derived sample ID).
"""

from __future__ import annotations

import argparse
import csv
import fnmatch
import glob
import os
import re
import sys
from typing import Dict, List, Optional, Set, Tuple

CountMap = Dict[str, float]  # feature → count
SampleCounts = Dict[str, CountMap]  # sample → feature → count

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def is_spike(name: str, patterns: List[str]) -> bool:
    return any(p.lower() in name.lower() for p in patterns)


def is_mimat(fid: str) -> bool:
    return fid.upper().startswith("MIMAT")


def is_hairpin_mi(fid: str) -> bool:
    """miRBase hairpin accession MI… but not MIMAT…"""
    u = fid.upper()
    return u.startswith("MI") and not u.startswith("MIMAT")


def is_precursor_name(name: str, prefix: str) -> bool:
    return bool(name) and name.lower().startswith(prefix.lower())


def parse_gtf_gene_names(path: str) -> Dict[str, str]:
    """Return gene_id → gene_name from a GTF (first non-empty name wins)."""
    mapping: Dict[str, str] = {}
    if not path or not os.path.isfile(path):
        return mapping
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            attrs = cols[8]
            gene_id = gene_name = None
            for part in attrs.split(";"):
                part = part.strip()
                if not part:
                    continue
                if part.startswith("gene_id"):
                    gene_id = part.split(" ", 1)[1].strip().strip('"')
                elif part.startswith("gene_name"):
                    gene_name = part.split(" ", 1)[1].strip().strip('"')
            if gene_id and gene_name and gene_id not in mapping:
                mapping[gene_id] = gene_name
    return mapping


def _num(raw: str) -> Optional[float]:
    raw = (raw or "").strip()
    if not raw:
        return None
    try:
        return float(raw)
    except ValueError:
        return None


def read_manatee_counts_table(
    path: str,
) -> Tuple[CountMap, CountMap, Dict[str, str]]:
    """
    Return (aggregated_counts, unique_counts, biotypes) keyed by transcript/gene id.
    Uses Count (not Unique Reads) for aggregated_counts.
    """
    counts: CountMap = {}
    uniques: CountMap = {}
    biotypes: Dict[str, str] = {}
    with open(path, newline="", encoding="utf-8") as fh:
        sample = fh.read(4096)
        fh.seek(0)
        first = sample.splitlines()[0] if sample else ""
        delim = "\t" if "\t" in first else ","
        reader = csv.DictReader(fh, delimiter=delim)
        if not reader.fieldnames:
            return counts, uniques, biotypes

        fields = {f.lower().strip(): f for f in reader.fieldnames}
        id_keys = [
            "mimat",
            "mimat_id",
            "gene_id",
            "geneid",
            "transcript name",
            "transcript_name",
            "transcript",
            "mirna",
            "mirna_id",
            "name",
            "id",
            "feature",
        ]
        id_col = next((fields[k] for k in id_keys if k in fields), None)
        count_col = fields.get("count")
        unique_col = fields.get("unique reads") or fields.get("unique_reads")
        biotype_col = fields.get("biotype")
        mimat_col = next(
            (fields[k] for k in ("mimat", "mimat_id") if k in fields), None
        )

        if id_col is None or count_col is None:
            raise ValueError(
                f"{path}: could not find id/count columns in {reader.fieldnames}"
            )

        for row in reader:
            rid = (row.get(mimat_col) or row.get(id_col) or "").strip()
            if not rid:
                continue
            val = _num(row.get(count_col) or "0")
            if val is None:
                continue
            counts[rid] = counts.get(rid, 0.0) + val
            if unique_col:
                u = _num(row.get(unique_col) or "0")
                if u is not None:
                    uniques[rid] = uniques.get(rid, 0.0) + u
            if biotype_col:
                biotypes[rid] = (row.get(biotype_col) or "").strip()

    return counts, uniques, biotypes


def read_manatee_isomirs(path: str) -> CountMap:
    """
    Parse *_Manatee_isomirs.tsv → feature 'gene_name|sequence' → Count.
    """
    out: CountMap = {}
    with open(path, newline="", encoding="utf-8") as fh:
        sample = fh.read(4096)
        fh.seek(0)
        first = sample.splitlines()[0] if sample else ""
        delim = "\t" if "\t" in first else ","
        reader = csv.DictReader(fh, delimiter=delim)
        if not reader.fieldnames:
            return out
        fields = {f.lower().strip(): f for f in reader.fieldnames}
        name_col = fields.get("transcript name") or fields.get("name") or fields.get(
            "gene_name"
        )
        seq_col = fields.get("sequence") or fields.get("seq")
        count_col = fields.get("count") or fields.get("counts")
        if not name_col or not seq_col or not count_col:
            raise ValueError(
                f"{path}: need Transcript Name, Sequence, Count; got {reader.fieldnames}"
            )
        for row in reader:
            name = (row.get(name_col) or "").strip()
            seq = (row.get(seq_col) or "").strip().upper()
            if not name or not seq:
                continue
            val = _num(row.get(count_col) or "0")
            if val is None:
                continue
            feat = f"{name}|{seq}"
            out[feat] = out.get(feat, 0.0) + val
    return out


def read_mirdeep2_counts(path: str) -> CountMap:
    counts: CountMap = {}
    with open(path, newline="", encoding="utf-8") as fh:
        first = fh.readline()
        fh.seek(0)
        delim = "\t" if "\t" in first else ","
        reader = csv.reader(fh, delimiter=delim)
        header = next(reader, None)
        if not header:
            return counts
        hlow = [c.strip().lower() for c in header]
        id_idx = 0
        for i, h in enumerate(hlow):
            if h in ("#mirna", "mirna", "mirna_id", "name", "id"):
                id_idx = i
                break
        count_idx = None
        for i, h in enumerate(hlow):
            if h in ("read_count", "count", "counts", "total", "norm"):
                if h == "read_count":
                    count_idx = i
                    break
                if count_idx is None:
                    count_idx = i
        if count_idx is None and len(header) > 1:
            count_idx = 1
        for row in reader:
            if len(row) <= max(id_idx, count_idx or 0):
                continue
            rid = row[id_idx].strip()
            if not rid or rid.startswith("#"):
                continue
            val = _num(row[count_idx])
            if val is None:
                continue
            counts[rid] = counts.get(rid, 0.0) + val
    return counts


def write_matrix(
    path: str,
    samples: List[str],
    feature_order: List[str],
    data: SampleCounts,
    gene_names: Optional[Dict[str, str]] = None,
    extra_cols: Optional[Dict[str, Dict[str, str]]] = None,
    extra_headers: Optional[List[str]] = None,
) -> None:
    """
    Write feature × samples TSV.
    optional gene_names → column gene_name
    optional extra_cols: header → {feature → value} (e.g. sequence)
    """
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    extras = extra_headers or []
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        header = ["feature"]
        if gene_names is not None:
            header.append("gene_name")
        header.extend(extras)
        header.extend(samples)
        w.writerow(header)
        for feat in feature_order:
            row: List[object] = [feat]
            if gene_names is not None:
                row.append(gene_names.get(feat, ""))
            for h in extras:
                row.append((extra_cols or {}).get(h, {}).get(feat, ""))
            for s in samples:
                v = data.get(s, {}).get(feat, 0.0)
                # keep integers clean; otherwise up to 6 dp
                row.append(int(v) if float(v).is_integer() else round(v, 6))
            w.writerow(row)


def seed_from_sequence(sequence: str) -> str:
    """Canonical miRNA seed: nts 2–8 (1-based) → sequence[1:8]; else 'truncated'."""
    seq = (sequence or "").strip().upper().replace("U", "T")
    if len(seq) < 8:
        return "truncated"
    return seq[1:8]


def revcomp(seq: str) -> str:
    """Reverse complement (DNA; U treated as T upstream)."""
    s = (seq or "").upper().replace("U", "T")
    return s.translate(_COMPLEMENT)[::-1]


def parse_mature_fasta(path: str) -> Dict[str, str]:
    """Map gene_name (e.g. hsa-let-7a-5p) → DNA mature sequence (U→T)."""
    out: Dict[str, str] = {}
    if not path or not os.path.isfile(path):
        return out
    name: Optional[str] = None
    chunks: List[str] = []

    def flush() -> None:
        nonlocal name, chunks
        if name and chunks:
            out[name] = "".join(chunks).upper().replace("U", "T")
        name = None
        chunks = []

    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                header = line[1:].split()[0]
                name = header.split("|")[0]
                chunks = []
            else:
                chunks.append(line)
        flush()
    return out


def match_score(seq: str, canonical: str) -> int:
    """Prefix identity + bonus when seeds (nts 2–8) match."""
    if not seq or not canonical:
        return 0
    seq = seq.upper().replace("U", "T")
    canonical = canonical.upper().replace("U", "T")
    n = min(len(seq), len(canonical), 22)
    score = sum(a == b for a, b in zip(seq[:n], canonical[:n]))
    if len(seq) >= 8 and len(canonical) >= 8 and seq[1:8] == canonical[1:8]:
        score += 10
    # 6-nt seed core (nts 2–7) used in many miRNA pipelines
    if len(seq) >= 7 and len(canonical) >= 7 and seq[1:7] == canonical[1:7]:
        score += 5
    return score


def check_orientation(seq: str, canonical_sense: str) -> Tuple[str, str]:
    """
    Compare seq and revcomp(seq) to canonical_sense.
    Returns (normalized_seq, status) where status is one of:
      sense_original | reverse_complemented | unresolved
    """
    seq = (seq or "").upper().replace("U", "T")
    if not canonical_sense:
        return seq, "unresolved"
    canon = canonical_sense.upper().replace("U", "T")
    rc = revcomp(seq)
    fwd = match_score(seq, canon)
    rev = match_score(rc, canon)
    if rev > fwd:
        return rc, "reverse_complemented"
    if fwd > rev:
        return seq, "sense_original"
    if fwd == 0 and rev == 0:
        return seq, "unresolved"
    # tie with some signal — prefer forward (no silent flip)
    return seq, "sense_original"


def empirical_canonical_for_gene(seq_totals: Dict[str, float]) -> str:
    """
    Data-driven sense reference: sequence maximizing count-weighted match
    when each observed isomiR may flip to RC. Falls back to most abundant.
    """
    if not seq_totals:
        return ""
    # Prefer abundant sequences as candidates (+ their RCs)
    ranked = sorted(seq_totals.items(), key=lambda kv: (-kv[1], kv[0]))
    candidates: Set[str] = set()
    for s, _ in ranked[:80]:
        candidates.add(s)
        candidates.add(revcomp(s))
    best = ""
    best_sc = -1.0
    for c in candidates:
        sc = 0.0
        for s, cnt in seq_totals.items():
            sc += cnt * max(match_score(s, c), match_score(revcomp(s), c))
        if sc > best_sc:
            best, best_sc = c, sc
    if best:
        return best
    return ranked[0][0]


def build_canonical_map(
    isomir_data: SampleCounts, mature_map: Dict[str, str]
) -> Dict[str, str]:
    """Per gene_name → canonical sense sequence (mature.fa or empirical)."""
    gene_seq_tot: Dict[str, Dict[str, float]] = {}
    for cmap in isomir_data.values():
        for feat, val in cmap.items():
            name, _, seq = feat.partition("|")
            if not name or not seq:
                continue
            gene_seq_tot.setdefault(name, {})
            gene_seq_tot[name][seq] = gene_seq_tot[name].get(seq, 0.0) + val

    canonical: Dict[str, str] = {}
    n_mature = 0
    n_emp = 0
    for name, totals in gene_seq_tot.items():
        if name in mature_map and mature_map[name]:
            canonical[name] = mature_map[name]
            n_mature += 1
        else:
            canonical[name] = empirical_canonical_for_gene(totals)
            n_emp += 1
    print(
        f"[isomir-orient] canonical refs: mature_fasta={n_mature} "
        f"empirical={n_emp} genes={len(canonical)}",
        file=sys.stderr,
    )
    return canonical


def normalize_isomir_matrix(
    isomir_data: SampleCounts,
    canonical_map: Dict[str, str],
) -> Tuple[
    SampleCounts,
    Dict[str, str],
    Dict[str, str],
    Dict[str, str],
    Dict[str, str],
    Dict[str, str],
]:
    """
    Orient raw gene_name|seq features to 5′→3′ sense and merge RC pairs.

    Returns:
      norm_data, gene_col, canonical_col, orientation_flag_col,
      raw_sequences_merged_col, normalized_seq_col
    """
    samples = sorted(isomir_data.keys())
    # nfeat → sets of raw seqs seen as sense vs after RC flip
    sense_raw: Dict[str, Set[str]] = {}
    rc_raw: Dict[str, Set[str]] = {}
    unresolved_raw: Dict[str, Set[str]] = {}
    norm: SampleCounts = {s: {} for s in samples}
    gene_col: Dict[str, str] = {}
    seq_col: Dict[str, str] = {}
    canon_col: Dict[str, str] = {}

    n_flip = n_keep = n_unres = 0
    for sample, cmap in isomir_data.items():
        for feat, val in cmap.items():
            name, _, seq = feat.partition("|")
            if not name or not seq:
                continue
            canon = canonical_map.get(name, "")
            oriented, status = check_orientation(seq, canon)
            if status == "reverse_complemented":
                n_flip += 1
            elif status == "unresolved":
                n_unres += 1
            else:
                n_keep += 1
            nfeat = f"{name}|{oriented}"
            norm[sample][nfeat] = norm[sample].get(nfeat, 0.0) + val
            gene_col[nfeat] = name
            seq_col[nfeat] = oriented
            canon_col[nfeat] = canon
            if status == "reverse_complemented":
                rc_raw.setdefault(nfeat, set()).add(seq)
            elif status == "unresolved":
                unresolved_raw.setdefault(nfeat, set()).add(seq)
            else:
                sense_raw.setdefault(nfeat, set()).add(seq)

    orient_flag: Dict[str, str] = {}
    raw_merged: Dict[str, str] = {}
    for nfeat in gene_col:
        s_set = sense_raw.get(nfeat, set())
        r_set = rc_raw.get(nfeat, set())
        u_set = unresolved_raw.get(nfeat, set())
        # unresolved treated as sense-side contribution for flag purposes
        has_sense = bool(s_set or u_set)
        has_rc = bool(r_set)
        if has_sense and has_rc:
            flag = "merged_both"
        elif has_rc:
            flag = "rc_only"
        else:
            flag = "sense_only"
        orient_flag[nfeat] = flag
        all_raw = sorted(s_set | r_set | u_set)
        raw_merged[nfeat] = ";".join(all_raw)

    print(
        f"[isomir-orient] orientation calls: sense_original={n_keep} "
        f"reverse_complemented={n_flip} unresolved={n_unres}",
        file=sys.stderr,
    )
    return norm, gene_col, canon_col, orient_flag, raw_merged, seq_col


def sample_from_manatee_name(base: str) -> str:
    sample = re.sub(
        r"(_Manatee|_manatee|_mirdeep2|_quant|_counts|_isomirs).*$",
        "",
        base,
        flags=re.IGNORECASE,
    )
    return re.sub(r"\.(tsv|csv|txt|counts|out)$", "", sample, flags=re.I)


def sample_matches_filter(base: str, sample: str, pattern: Optional[str]) -> bool:
    """
    True if pattern is empty, or pattern matches basename or sample ID.
    If pattern contains glob metacharacters (* ? [), use fnmatch; else substring.
    """
    if not pattern:
        return True
    pat = pattern.strip()
    if not pat:
        return True
    if any(c in pat for c in "*?["):
        return fnmatch.fnmatch(base, pat) or fnmatch.fnmatch(sample, pat)
    return pat in base or pat in sample


def collect_files(
    dirpath: str, kind: str, sample_filter: Optional[str] = None
) -> List[str]:
    if not dirpath or not os.path.isdir(dirpath):
        return []
    files = [
        f
        for f in glob.glob(os.path.join(dirpath, "*"))
        if os.path.isfile(f)
        and not f.endswith(".summary")
        and not f.endswith(".log")
    ]
    if kind == "isomirs":
        files = [f for f in files if "isomir" in os.path.basename(f).lower()]
    elif kind == "counts":
        files = [
            f
            for f in files
            if "isomir" not in os.path.basename(f).lower()
            and "cluster" not in os.path.basename(f).lower()
            and (
                f.endswith((".tsv", ".csv", ".txt", ".counts", ".out"))
                or "count" in os.path.basename(f).lower()
                or "manatee" in os.path.basename(f).lower()
            )
        ]
    else:
        files = [
            f
            for f in files
            if f.endswith((".tsv", ".csv", ".txt", ".counts", ".out"))
        ]
    if sample_filter:
        kept = []
        for f in files:
            base = os.path.basename(f)
            sample = sample_from_manatee_name(base)
            if sample_matches_filter(base, sample, sample_filter):
                kept.append(f)
            else:
                print(
                    f"[filter] skip {base} (no match for --sample-filter {sample_filter!r})",
                    file=sys.stderr,
                )
        files = kept
    return sorted(set(files))


def classify_manatee_ids(
    all_ids: Set[str],
    biotypes: Dict[str, str],
    gene_names: Dict[str, str],
    precursor_prefix: str,
    spike_patterns: List[str],
) -> Tuple[List[str], List[str], List[str], List[str]]:
    """Return (mature_mimat, hairpin, spike, other)."""
    mature: List[str] = []
    hairpin: List[str] = []
    spike: List[str] = []
    other: List[str] = []
    for fid in sorted(all_ids):
        gname = gene_names.get(fid, "")
        label = f"{fid} {gname} {biotypes.get(fid, '')}"
        if is_spike(fid, spike_patterns) or is_spike(gname, spike_patterns) or is_spike(
            biotypes.get(fid, ""), spike_patterns
        ):
            spike.append(fid)
        elif is_mimat(fid):
            mature.append(fid)
        elif is_hairpin_mi(fid) or is_precursor_name(gname, precursor_prefix):
            hairpin.append(fid)
        else:
            other.append(fid)
    return mature, hairpin, spike, other


def write_fraction_summary(
    path: str,
    samples: List[str],
    mature: SampleCounts,
    hairpin: SampleCounts,
    library: SampleCounts,
) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(
            [
                "sample",
                "mature_count",
                "hairpin_count",
                "total_mirna",
                "frac_mature",
                "frac_hairpin",
                "library_total",
                "frac_mature_of_library",
                "frac_hairpin_of_library",
            ]
        )
        for s in samples:
            m = sum(mature.get(s, {}).values())
            h = sum(hairpin.get(s, {}).values())
            tot = m + h
            lib = sum(library.get(s, {}).values())
            w.writerow(
                [
                    s,
                    round(m, 6),
                    round(h, 6),
                    round(tot, 6),
                    round(m / tot, 6) if tot else 0,
                    round(h / tot, 6) if tot else 0,
                    round(lib, 6),
                    round(m / lib, 6) if lib else 0,
                    round(h / lib, 6) if lib else 0,
                ]
            )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manatee-dir", default=None, help="Dir of *_Manatee_counts.tsv")
    ap.add_argument(
        "--manatee-isomir-dir",
        default=None,
        help="Dir of *_Manatee_isomirs.tsv",
    )
    ap.add_argument("--mirdeep2-dir", default=None)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--precursor-prefix", default="hsa-mir-")
    ap.add_argument(
        "--spike-patterns",
        default="spike,Spike,SPIKE,UniSp",
        help="Comma-separated substrings marking spike-in features",
    )
    ap.add_argument(
        "--gtf",
        default=None,
        help="Annotation GTF for gene_id → gene_name",
    )
    ap.add_argument(
        "--sample-filter",
        default=None,
        help=(
            "Only include samples/files matching this string. "
            "Substring match by default; use * ? [] for fnmatch globs. "
            "Matched against file basename and derived sample ID."
        ),
    )
    ap.add_argument(
        "--mature-fasta",
        default=None,
        help=(
            "miRBase mature.fa (or similar). Used to orient isomiRs to 5′→3′ "
            "sense for the normalized / seed matrices. If omitted (or a gene "
            "is missing), an empirical per-gene consensus is used. "
            "Raw manatee_isomir_counts.tsv is never altered."
        ),
    )
    args = ap.parse_args()

    spike_patterns = [p for p in args.spike_patterns.split(",") if p]
    os.makedirs(args.outdir, exist_ok=True)
    sample_filter = args.sample_filter

    id_to_name = parse_gtf_gene_names(args.gtf) if args.gtf else {}
    if args.gtf:
        print(
            f"[gtf] loaded {len(id_to_name)} gene_id→gene_name from {args.gtf}",
            file=sys.stderr,
        )
    if sample_filter:
        print(f"[filter] --sample-filter {sample_filter!r}", file=sys.stderr)
    gene_names_arg: Optional[Dict[str, str]] = id_to_name if args.gtf else {}

    # --- MANATEE gene-level counts ---
    manatee_agg: SampleCounts = {}
    manatee_uniq: SampleCounts = {}
    biotypes_all: Dict[str, str] = {}
    for fpath in collect_files(args.manatee_dir, "counts", sample_filter):
        base = os.path.basename(fpath)
        sample = sample_from_manatee_name(base)
        try:
            agg, uniq, bt = read_manatee_counts_table(fpath)
        except Exception as exc:
            print(f"[manatee] WARN skip {fpath}: {exc}", file=sys.stderr)
            continue
        manatee_agg[sample] = agg
        manatee_uniq[sample] = uniq
        biotypes_all.update(bt)
        print(
            f"[manatee] {sample}: {len(agg)} features from {base}",
            file=sys.stderr,
        )

    wrote_any = False
    if manatee_agg:
        samples = sorted(manatee_agg.keys())
        all_ids: Set[str] = set()
        for d in manatee_agg.values():
            all_ids |= set(d.keys())
        mature_ids, hairpin_ids, spike_ids, other_ids = classify_manatee_ids(
            all_ids,
            biotypes_all,
            id_to_name,
            args.precursor_prefix,
            spike_patterns,
        )
        gnames = gene_names_arg if gene_names_arg is not None else None

        write_matrix(
            os.path.join(args.outdir, "manatee_mature_counts.tsv"),
            samples,
            mature_ids,
            manatee_agg,
            gnames,
        )
        write_matrix(
            os.path.join(args.outdir, "manatee_unique_mature_counts.tsv"),
            samples,
            mature_ids,
            manatee_uniq,
            gnames,
        )
        write_matrix(
            os.path.join(args.outdir, "manatee_hairpin_counts.tsv"),
            samples,
            hairpin_ids,
            manatee_agg,
            gnames,
        )
        write_matrix(
            os.path.join(args.outdir, "manatee_spike_in_counts.tsv"),
            samples,
            spike_ids,
            manatee_agg,
            gnames,
        )
        write_matrix(
            os.path.join(args.outdir, "manatee_other_counts.tsv"),
            samples,
            other_ids,
            manatee_agg,
            gnames,
        )
        write_fraction_summary(
            os.path.join(args.outdir, "manatee_mirna_fraction_summary.tsv"),
            samples,
            {s: {f: manatee_agg[s].get(f, 0.0) for f in mature_ids} for s in samples},
            {s: {f: manatee_agg[s].get(f, 0.0) for f in hairpin_ids} for s in samples},
            manatee_agg,
        )
        print(
            f"[manatee] wrote mature={len(mature_ids)} unique_mature "
            f"hairpin={len(hairpin_ids)} spike={len(spike_ids)} "
            f"other={len(other_ids)} samples={len(samples)}",
            file=sys.stderr,
        )
        wrote_any = True

    # --- MANATEE isomiRs ---
    isomir_data: SampleCounts = {}
    isomir_gene: Dict[str, str] = {}
    isomir_seq: Dict[str, str] = {}
    for fpath in collect_files(args.manatee_isomir_dir, "isomirs", sample_filter):
        base = os.path.basename(fpath)
        sample = sample_from_manatee_name(base)
        try:
            cmap = read_manatee_isomirs(fpath)
        except Exception as exc:
            print(f"[isomir] WARN skip {fpath}: {exc}", file=sys.stderr)
            continue
        isomir_data[sample] = cmap
        for feat in cmap:
            name, _, seq = feat.partition("|")
            isomir_gene[feat] = name
            isomir_seq[feat] = seq
        print(
            f"[isomir] {sample}: {len(cmap)} sequence features from {base}",
            file=sys.stderr,
        )

    if isomir_data:
        samples = sorted(isomir_data.keys())
        feats = sorted({f for d in isomir_data.values() for f in d})
        # File A — raw MANATEE report (unchanged semantics)
        write_matrix(
            os.path.join(args.outdir, "manatee_isomir_counts.tsv"),
            samples,
            feats,
            isomir_data,
            gene_names=isomir_gene,
            extra_cols={"sequence": isomir_seq},
            extra_headers=["sequence"],
        )
        print(
            f"[isomir] wrote {len(feats)} features × {len(samples)} samples "
            f"(raw / unoriented)",
            file=sys.stderr,
        )

        mature_map: Dict[str, str] = {}
        if args.mature_fasta:
            mature_map = parse_mature_fasta(args.mature_fasta)
            print(
                f"[mature] loaded {len(mature_map)} sequences from "
                f"{args.mature_fasta}",
                file=sys.stderr,
            )
        else:
            print(
                "[mature] no --mature-fasta; using empirical consensus per gene",
                file=sys.stderr,
            )

        canonical_map = build_canonical_map(isomir_data, mature_map)
        (
            norm_data,
            norm_gene,
            norm_canon,
            norm_flag,
            norm_raw_merged,
            norm_seq,
        ) = normalize_isomir_matrix(isomir_data, canonical_map)

        # File B — normalized + audit columns
        norm_feats = sorted(norm_gene.keys())
        write_matrix(
            os.path.join(args.outdir, "manatee_isomir_normalized_counts.tsv"),
            samples,
            norm_feats,
            norm_data,
            gene_names=norm_gene,
            extra_cols={
                "canonical_sequence": norm_canon,
                "orientation_flag": norm_flag,
                "raw_sequences_merged": norm_raw_merged,
            },
            extra_headers=[
                "canonical_sequence",
                "orientation_flag",
                "raw_sequences_merged",
            ],
        )
        n_merged = sum(1 for f in norm_feats if norm_flag.get(f) == "merged_both")
        n_rc = sum(1 for f in norm_feats if norm_flag.get(f) == "rc_only")
        n_sense = sum(1 for f in norm_feats if norm_flag.get(f) == "sense_only")
        print(
            f"[isomir_norm] wrote {len(norm_feats)} features × {len(samples)} samples "
            f"(from {len(feats)} raw; sense_only={n_sense} rc_only={n_rc} "
            f"merged_both={n_merged})",
            file=sys.stderr,
        )

        # File C — seed collapse from NORMALIZED sequences
        seed_data: SampleCounts = {s: {} for s in samples}
        seed_gene: Dict[str, str] = {}
        seed_seq: Dict[str, str] = {}
        seed_norm_members: Dict[str, Set[str]] = {}

        for sample, cmap in norm_data.items():
            for iso_feat, val in cmap.items():
                name, _, seq = iso_feat.partition("|")
                seed = seed_from_sequence(seq)
                seed_feat = f"{name}|{seed}"
                seed_data[sample][seed_feat] = (
                    seed_data[sample].get(seed_feat, 0.0) + val
                )
                seed_gene[seed_feat] = name
                seed_seq[seed_feat] = seed
                seed_norm_members.setdefault(seed_feat, set()).add(seq)

        seed_n_isomirs = {
            f: str(len(members)) for f, members in seed_norm_members.items()
        }
        seed_contrib = {
            f: ";".join(sorted(members)) for f, members in seed_norm_members.items()
        }
        seed_feats = sorted(seed_gene.keys())
        write_matrix(
            os.path.join(args.outdir, "manatee_seed_counts.tsv"),
            samples,
            seed_feats,
            seed_data,
            gene_names=seed_gene,
            extra_cols={
                "seed": seed_seq,
                "isomir_count": seed_n_isomirs,
                "contributing_isomirs": seed_contrib,
            },
            extra_headers=["seed", "isomir_count", "contributing_isomirs"],
        )
        print(
            f"[seed] wrote {len(seed_feats)} seed features × {len(samples)} samples "
            f"(from {len(norm_feats)} normalized isomiRs)",
            file=sys.stderr,
        )

        # Collapse further by seed alone (same seed across different gene_names)
        collapsed_data: SampleCounts = {s: {} for s in samples}
        collapsed_genes: Dict[str, Set[str]] = {}
        collapsed_isomirs: Dict[str, Set[str]] = {}
        for seed_feat, name in seed_gene.items():
            seed = seed_seq[seed_feat]
            collapsed_genes.setdefault(seed, set()).add(name)
            collapsed_isomirs.setdefault(seed, set()).update(
                seed_norm_members.get(seed_feat, set())
            )
            for sample in samples:
                val = seed_data[sample].get(seed_feat, 0.0)
                if not val:
                    continue
                collapsed_data[sample][seed] = (
                    collapsed_data[sample].get(seed, 0.0) + val
                )

        collapsed_feats = sorted(collapsed_genes.keys())
        collapsed_seed_col = {s: s for s in collapsed_feats}
        collapsed_gene_count = {
            s: str(len(collapsed_genes[s])) for s in collapsed_feats
        }
        collapsed_genes_col = {
            s: ";".join(sorted(collapsed_genes[s])) for s in collapsed_feats
        }
        collapsed_isomir_n = {
            s: str(len(collapsed_isomirs.get(s, set()))) for s in collapsed_feats
        }
        write_matrix(
            os.path.join(args.outdir, "manatee_seed_collapsed_counts.tsv"),
            samples,
            collapsed_feats,
            collapsed_data,
            gene_names=None,
            extra_cols={
                "seed": collapsed_seed_col,
                "gene_count": collapsed_gene_count,
                "genes": collapsed_genes_col,
                "isomir_count": collapsed_isomir_n,
            },
            extra_headers=["seed", "gene_count", "genes", "isomir_count"],
        )
        print(
            f"[seed-collapsed] wrote {len(collapsed_feats)} seeds × {len(samples)} samples "
            f"(from {len(seed_feats)} gene|seed features)",
            file=sys.stderr,
        )
        wrote_any = True

    # --- miRDeep2 (unchanged style: mature vs spike by name) ---
    mirdeep: SampleCounts = {}
    for fpath in collect_files(args.mirdeep2_dir, "other", sample_filter):
        base = os.path.basename(fpath)
        sample = sample_from_manatee_name(base)
        try:
            mirdeep[sample] = read_mirdeep2_counts(fpath)
        except Exception as exc:
            print(f"[mirdeep2] WARN skip {fpath}: {exc}", file=sys.stderr)
            continue
        print(
            f"[mirdeep2] {sample}: {len(mirdeep[sample])} features from {base}",
            file=sys.stderr,
        )

    if mirdeep:
        samples = sorted(mirdeep.keys())
        all_ids = set().union(*(d.keys() for d in mirdeep.values()))
        mature_ids = sorted(
            f
            for f in all_ids
            if not is_precursor_name(f, args.precursor_prefix)
            and not is_spike(f, spike_patterns)
        )
        spike_ids = sorted(f for f in all_ids if is_spike(f, spike_patterns))
        write_matrix(
            os.path.join(args.outdir, "mirdeep2_mature_counts.tsv"),
            samples,
            mature_ids,
            mirdeep,
            None,
        )
        write_matrix(
            os.path.join(args.outdir, "mirdeep2_spike_in_counts.tsv"),
            samples,
            spike_ids,
            mirdeep,
            None,
        )
        print(
            f"[mirdeep2] wrote mature={len(mature_ids)} spike={len(spike_ids)}",
            file=sys.stderr,
        )
        wrote_any = True

    if not wrote_any:
        print("ERROR: no count files parsed", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
