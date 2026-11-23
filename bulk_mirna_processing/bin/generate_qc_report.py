#!/usr/bin/env python3
"""
Generate a multi-sample miRNA QC HTML report:
  - read counts through the pipeline stages
  - UMI composition / logo (PWM)
  - positive-control miRNA levels (let-7a, miR-16, miR-486)
"""

from __future__ import annotations

import argparse
import csv
import glob
import os
import re
import sys
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Tuple

BASES = "ACGT"


def read_tsv(path: str) -> List[Dict[str, str]]:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_matrix(
    path: str,
) -> Tuple[List[str], Dict[str, Dict[str, float]], Dict[str, str]]:
    """Return (samples, {feature: {sample: count}}, {feature: gene_name})."""
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        gene_names: Dict[str, str] = {}
        if len(header) > 1 and header[1].strip().lower() == "gene_name":
            samples = header[2:]
            offset = 2
        else:
            samples = header[1:]
            offset = 1
        data: Dict[str, Dict[str, float]] = {}
        for row in reader:
            if not row:
                continue
            feat = row[0]
            if offset == 2:
                gene_names[feat] = row[1] if len(row) > 1 else ""
            data[feat] = {
                s: float(row[i + offset])
                if i + offset < len(row) and row[i + offset]
                else 0.0
                for i, s in enumerate(samples)
            }
        return samples, data, gene_names


def find_controls(
    features: List[str],
    patterns: List[str],
    gene_names: Optional[Dict[str, str]] = None,
) -> Dict[str, List[str]]:
    """Map control pattern → matching feature IDs (substring on ID or gene_name)."""
    out: Dict[str, List[str]] = {p: [] for p in patterns}
    for feat in features:
        labels = [feat.lower()]
        if gene_names and gene_names.get(feat):
            labels.append(gene_names[feat].lower())
        for p in patterns:
            pl = p.lower()
            if any(pl in lab for lab in labels):
                out[p].append(feat)
    return out


def umi_pwm_from_fastq(fastq_path: str, umi_len: int = 12, max_reads: int = 200_000) -> List[Dict[str, float]]:
    """
    Estimate UMI base frequencies from the first umi_len bases of each read
    (after reorder, UMI is prepended to the sequence).
    Returns list of length umi_len: each a dict base→frequency.
    """
    import gzip

    open_f = gzip.open if fastq_path.endswith(".gz") else open
    counts = [Counter() for _ in range(umi_len)]
    n = 0
    with open_f(fastq_path, "rt") as fh:  # type: ignore[arg-type]
        while n < max_reads:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().strip().upper()
            fh.readline()
            fh.readline()
            if len(seq) < umi_len:
                continue
            for i, b in enumerate(seq[:umi_len]):
                if b in BASES:
                    counts[i][b] += 1
            n += 1

    pwm = []
    for c in counts:
        total = sum(c[b] for b in BASES) or 1
        pwm.append({b: c[b] / total for b in BASES})
    return pwm


def pwm_to_matplotlib_png(pwm: List[Dict[str, float]], out_path: str) -> None:
    """Stacked UMI composition bars via matplotlib.pyplot (no logomaker)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {"A": "#4CAF50", "C": "#2196F3", "G": "#FF9800", "T": "#F44336"}
    n = len(pwm)
    fig, ax = plt.subplots(figsize=(max(6, n * 0.45), 2.5))
    x = list(range(1, n + 1))
    bottoms = [0.0] * n
    for base in BASES:
        heights = [col.get(base, 0.0) for col in pwm]
        ax.bar(x, heights, bottom=bottoms, color=colors[base], width=0.85, label=base)
        bottoms = [b + h for b, h in zip(bottoms, heights)]
    ax.set_ylim(0, 1)
    ax.set_xlim(0.5, n + 0.5)
    ax.set_xlabel("UMI position")
    ax.set_ylabel("Frequency")
    ax.set_title("UMI base composition")
    ax.legend(loc="upper right", ncol=4, fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(out_path, dpi=120)
    plt.close(fig)


def collect_stage_metrics(metrics_glob: str) -> List[Dict[str, str]]:
    rows = []
    for path in sorted(glob.glob(metrics_glob)):
        sample = os.path.basename(path).split(".")[0]
        sample = re.sub(r"_reorder_stats$", "", sample)
        with open(path, newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            d = {r["metric"]: r["value"] for r in reader if "metric" in r}
        d["sample"] = sample
        rows.append(d)
    return rows


def html_escape(s: str) -> str:
    return (
        s.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--matrix", required=True, help="Mature counts TSV (feature × samples)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument(
        "--reorder-stats-glob",
        default=None,
        help="Glob of reorder stats TSVs (e.g. 'stats/*_reorder_stats.tsv')",
    )
    ap.add_argument(
        "--umi-fastq",
        action="append",
        default=[],
        help="Reordered FASTQ for UMI logo (repeatable; first used for logo)",
    )
    ap.add_argument("--umi-length", type=int, default=12)
    ap.add_argument(
        "--positive-controls",
        default="let-7a,miR-16,miR-486",
    )
    ap.add_argument("--title", default="miRNA QC Report")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    samples, mat, gene_names = load_matrix(args.matrix)
    features = list(mat.keys())
    controls = [c.strip() for c in args.positive_controls.split(",") if c.strip()]
    ctrl_map = find_controls(features, controls, gene_names)

    # Per-sample library size
    libsize = {
        s: sum(mat[f].get(s, 0) for f in features) for s in samples
    }

    # Control table
    ctrl_rows = []
    for s in samples:
        row = {"sample": s, "libsize": int(libsize[s])}
        for c in controls:
            total = sum(mat[f].get(s, 0) for f in ctrl_map[c])
            row[c] = int(total)
            row[f"{c}_cpm"] = (total / libsize[s] * 1e6) if libsize[s] else 0.0
        ctrl_rows.append(row)

    # Stage metrics
    stage_rows = []
    if args.reorder_stats_glob:
        stage_rows = collect_stage_metrics(args.reorder_stats_glob)

    # UMI logo (matplotlib)
    logo_html = ""
    if args.umi_fastq:
        try:
            pwm = umi_pwm_from_fastq(args.umi_fastq[0], umi_len=args.umi_length)
            logo_png = os.path.join(args.outdir, "umi_logo.png")
            pwm_to_matplotlib_png(pwm, logo_png)
            logo_html = (
                '<h2>UMI composition logo</h2>'
                '<img src="umi_logo.png" alt="UMI composition" '
                'style="max-width:640px;height:auto;"/>'
            )
        except Exception as exc:
            print(f"WARN: UMI logo failed: {exc}", file=sys.stderr)

    # Write control CSV
    ctrl_csv = os.path.join(args.outdir, "positive_controls.tsv")
    with open(ctrl_csv, "w", newline="", encoding="utf-8") as fh:
        fieldnames = ["sample", "libsize"] + [
            x for c in controls for x in (c, f"{c}_cpm")
        ]
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(ctrl_rows)

    # HTML
    def table(headers, rows):
        th = "".join(f"<th>{html_escape(str(h))}</th>" for h in headers)
        body = []
        for r in rows:
            tds = "".join(f"<td>{html_escape(str(r.get(h, '')))}</td>" for h in headers)
            body.append(f"<tr>{tds}</tr>")
        return f"<table><thead><tr>{th}</tr></thead><tbody>{''.join(body)}</tbody></table>"

    ctrl_headers = ["sample", "libsize"] + [
        x for c in controls for x in (c, f"{c}_cpm")
    ]
    # Round CPM for display
    display_ctrl = []
    for r in ctrl_rows:
        d = dict(r)
        for c in controls:
            d[f"{c}_cpm"] = f"{r[f'{c}_cpm']:.1f}"
        display_ctrl.append(d)

    stage_html = ""
    if stage_rows:
        stage_headers = ["sample"] + [
            k for k in stage_rows[0].keys() if k != "sample"
        ]
        stage_html = "<h2>Reorder / control filter</h2>" + table(stage_headers, stage_rows)

    html = f"""<!DOCTYPE html>
<html><head><meta charset="utf-8"/><title>{html_escape(args.title)}</title>
<style>
body {{ font-family: -apple-system, BlinkMacSystemFont, Segoe UI, sans-serif; margin: 2rem; color: #222; }}
h1 {{ font-size: 1.6rem; }}
table {{ border-collapse: collapse; margin: 1rem 0 2rem; font-size: 0.9rem; }}
th, td {{ border: 1px solid #ddd; padding: 6px 10px; text-align: right; }}
th {{ background: #f0f0f0; }}
td:first-child, th:first-child {{ text-align: left; }}
.meta {{ color: #666; font-size: 0.85rem; }}
</style></head><body>
<h1>{html_escape(args.title)}</h1>
<p class="meta">Samples: {len(samples)} &middot; Features: {len(features)}</p>
{stage_html}
<h2>Positive-control miRNAs</h2>
<p class="meta">Patterns: {html_escape(', '.join(controls))}</p>
{table(ctrl_headers, display_ctrl)}
{logo_html}
</body></html>
"""
    out_html = os.path.join(args.outdir, "qc_report.html")
    with open(out_html, "w", encoding="utf-8") as fh:
        fh.write(html)

    print(f"[qc] wrote {out_html}", file=sys.stderr)
    print(f"[qc] wrote {ctrl_csv}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
