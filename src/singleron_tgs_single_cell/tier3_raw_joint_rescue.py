#!/usr/bin/env python3
"""Tier-3 raw whitelist joint rescue for tier2 reads not rescued at tier2."""
from __future__ import annotations

import argparse
import csv
import json
import time
from collections import Counter

from .tier2_joint_rescue import load_spans_tsv
from .tier2_shared import (
    build_ngs_joint_hits_by_read,
    build_segment_index,
    coords,
    fastq,
    load_tier2_rows,
    whitelist,
)
from .tier_joint_rescue_core import joint_rescue_rows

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
    "assigned_cell_in_filtered",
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


def load_tier2_rescued(path: str) -> set[str]:
    rescued: set[str] = set()
    with open(path, encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("status") == "rescued_joint" and row.get("rescued_cell"):
                rescued.add(row["read_id"])
    return rescued


def main() -> None:
    parser = argparse.ArgumentParser()
    for name in (
        "stage1-tsv",
        "tgs-fastq",
        "tgs-bam",
        "ngs-bam",
        "raw-barcodes",
        "filtered-barcodes",
        "tier2-joint-tsv",
        "output-prefix",
    ):
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--spans-tsv", help="Tier2 realigned primary spans TSV")
    parser.add_argument("--kmer-size", type=int, default=11)
    parser.add_argument("--min-containment", type=float, default=0.60)
    parser.add_argument("--max-segment-ed", type=int, default=2)
    parser.add_argument("--max-umi-ed", type=int, default=3)
    parser.add_argument("--min-cell-margin", type=float, default=0.05)
    args = parser.parse_args()

    t0 = time.time()
    all_tier2 = load_tier2_rows(args.stage1_tsv)
    tier2_rescued = load_tier2_rescued(args.tier2_joint_tsv)
    rows = [row for row in all_tier2 if row["read_id"] not in tier2_rescued]

    filtered_cells = {cell for cell, *_ in whitelist(args.filtered_barcodes)}
    raw_cells = whitelist(args.raw_barcodes)
    seg_index, _ = build_segment_index(raw_cells)

    ids = {row["read_id"] for row in rows}
    seqs = fastq(args.tgs_fastq, ids)
    if args.spans_tsv:
        pos = load_spans_tsv(args.spans_tsv, ids)
        span_source = args.spans_tsv
    else:
        pos = coords(args.tgs_bam, ids)
        span_source = args.tgs_bam

    print(
        f"[tier3_raw] indexing NGS for {len(ids)} unresolved tier2 reads "
        f"(skipped {len(tier2_rescued)} tier2-rescued)...",
        flush=True,
    )
    ngs_by_read = build_ngs_joint_hits_by_read(args.ngs_bam, pos)
    print(f"[tier3_raw] NGS index ready in {time.time() - t0:.1f}s", flush=True)

    results, counts, total_passing = joint_rescue_rows(
        rows,
        seg_index,
        pos,
        seqs,
        ngs_by_read,
        rescued_status="rescued_raw_joint",
        min_containment=args.min_containment,
        max_segment_ed=args.max_segment_ed,
        max_umi_ed=args.max_umi_ed,
        min_cell_margin=args.min_cell_margin,
        kmer_size=args.kmer_size,
        filtered_cells=filtered_cells,
        log_prefix="tier3_raw",
    )

    rescued_rows = [r for r in results if r["status"] == "rescued_raw_joint"]
    raw_only_rescued = sum(1 for r in rescued_rows if not r.get("assigned_cell_in_filtered"))
    filtered_rescued = sum(1 for r in rescued_rows if r.get("assigned_cell_in_filtered"))

    with open(args.output_prefix + ".tsv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_COLS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(results)

    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "scope": "tier3_raw_whitelist_joint_rescue",
        "method": "same joint gates as tier2 but raw whitelist candidates; tier2-unresolved only",
        "caution": "raw-only rescued cells are not filtered cells; report separately from tier2",
        "parameters": {**vars(args), "span_source": span_source},
        "tier2_reads_total": len(all_tier2),
        "tier2_already_rescued_skipped": len(tier2_rescued),
        "tier3_input_reads": len(rows),
        "raw_whitelist_cells": len(raw_cells),
        "filtered_whitelist_cells": len(filtered_cells),
        "status_counts": dict(counts),
        "rescued_raw_joint": counts["rescued_raw_joint"],
        "rescued_assigned_to_filtered_cell": filtered_rescued,
        "rescued_assigned_to_raw_only_cell": raw_only_rescued,
        "tier2_plus_tier3_rescued": len(tier2_rescued) + counts["rescued_raw_joint"],
        "tier2_plus_tier3_rate": (len(tier2_rescued) + counts["rescued_raw_joint"]) / len(all_tier2),
        "total_passing_joint_records": total_passing,
        "duration_s": round(time.time() - t0, 3),
    }
    with open(args.output_prefix + ".summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, ensure_ascii=False)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
