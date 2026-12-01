#!/usr/bin/env python3
"""Tier-2 rescue requiring joint cDNA + barcode + UMI on the same NGS BAM record."""
from __future__ import annotations

import argparse
import csv
import json
import time
from collections import Counter

from .tier2_shared import (
    build_ngs_joint_hits_by_read,
    build_segment_index,
    coords,
    fastq,
    load_tier2_rows,
    whitelist,
)
from .tier_joint_rescue_core import joint_rescue_rows


def load_spans_tsv(path: str, ids: set[str]) -> dict[str, tuple[str, int, int]]:
    out: dict[str, tuple[str, int, int]] = {}
    with open(path, encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            rid = row["read_id"]
            if rid not in ids:
                continue
            if row.get("align_status") == "mapped" and row.get("chrom"):
                out[rid] = (row["chrom"], int(row["start"]), int(row["end"]))
            else:
                out[rid] = ("", -1, -1)
    return out

OUTPUT_COLS = [
    "read_id",
    "status",
    "failed_segment",
    "tgs_umi",
    "candidate_cells",
    "passing_ngs_records",
    "cells_with_joint_evidence",
    "rescued_cell",
    "assigned_cell",
    "rescued_segment",
    "best_cell",
    "best_ngs_read",
    "best_containment",
    "second_cell_containment",
    "cell_margin",
    "best_umi_ed",
    "best_barcode_ed_total",
    "best_ngs_ur",
    "best_ngs_cr",
    "tgs_region",
]


def main() -> None:
    parser = argparse.ArgumentParser()
    for name in ("stage1-tsv", "tgs-fastq", "tgs-bam", "ngs-bam", "barcodes", "output-prefix"):
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--spans-tsv", help="Optional tier2 realigned primary spans TSV")
    parser.add_argument("--kmer-size", type=int, default=11)
    parser.add_argument("--min-containment", type=float, default=0.60)
    parser.add_argument("--max-segment-ed", type=int, default=2)
    parser.add_argument("--max-umi-ed", type=int, default=3)
    parser.add_argument("--min-cell-margin", type=float, default=0.05)
    args = parser.parse_args()

    t0 = time.time()
    cells = whitelist(args.barcodes)
    seg_index, _ = build_segment_index(cells)
    rows = load_tier2_rows(args.stage1_tsv)
    ids = {row["read_id"] for row in rows}
    seqs = fastq(args.tgs_fastq, ids)
    if args.spans_tsv:
        pos = load_spans_tsv(args.spans_tsv, ids)
        span_source = args.spans_tsv
    else:
        pos = coords(args.tgs_bam, ids)
        span_source = args.tgs_bam

    print(f"[tier2_joint] indexing NGS BAM once for {len(ids)} tier2 spans...", flush=True)
    ngs_by_read = build_ngs_joint_hits_by_read(args.ngs_bam, pos)
    print(f"[tier2_joint] NGS index ready in {time.time() - t0:.1f}s", flush=True)

    results, counts, total_passing = joint_rescue_rows(
        rows,
        seg_index,
        pos,
        seqs,
        ngs_by_read,
        rescued_status="rescued_joint",
        min_containment=args.min_containment,
        max_segment_ed=args.max_segment_ed,
        max_umi_ed=args.max_umi_ed,
        min_cell_margin=args.min_cell_margin,
        kmer_size=args.kmer_size,
        log_prefix="tier2_joint",
    )

    with open(args.output_prefix + ".tsv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_COLS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(results)

    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "method": "joint_ngs_record_cdna_barcode_umi",
        "protocol": "docs/protocols/tier2_rescue_bam_tags_no_linker_v2.md",
        "parameters": {**vars(args), "span_source": span_source},
        "tier2_reads": len(rows),
        "status_counts": dict(counts),
        "rescued_joint": counts["rescued_joint"],
        "total_passing_joint_records": total_passing,
        "duration_s": round(time.time() - t0, 3),
    }
    with open(args.output_prefix + ".summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, ensure_ascii=False)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
