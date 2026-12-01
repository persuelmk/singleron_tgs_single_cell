#!/usr/bin/env python3
"""Assign filtered-whitelist Tier2 reads to high/median/low confidence."""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import time
from collections import Counter
from pathlib import Path

from .layered_cb_assign import assign_confidence, build_features_for_row
from .tier2_shared import (
    build_ngs_joint_hits_by_read,
    build_segment_index,
    coords,
    fastq,
    whitelist,
)


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, encoding="utf-8")


def main() -> None:
    p = argparse.ArgumentParser(description="Filtered-only Tier2 confidence rescue")
    p.add_argument("--stage1-tsv", required=True)
    p.add_argument("--tgs-fastq", required=True)
    p.add_argument("--ngs-bam", required=True)
    p.add_argument("--barcodes", required=True)
    p.add_argument("--tier2-bam", required=True)
    p.add_argument("--output-prefix", required=True)
    p.add_argument("--min-containment", type=float, default=0.50)
    p.add_argument("--max-segment-ed", type=int, default=2)
    p.add_argument("--max-umi-ed", type=int, default=3)
    p.add_argument("--min-cell-margin", type=float, default=0.05)
    p.add_argument("--kmer-size", type=int, default=11)
    args = p.parse_args()

    started = time.time()
    with open_text(args.stage1_tsv) as handle:
        rows = [r for r in csv.DictReader(handle, delimiter="\t") if r.get("tier") == "tier2"]
    ids = {r["read_id"] for r in rows}
    seg_index, _ = build_segment_index(whitelist(args.barcodes))
    sequences = fastq(args.tgs_fastq, ids)
    positions = coords(args.tier2_bam, ids)
    pools = build_ngs_joint_hits_by_read(args.ngs_bam, positions)

    output_rows = []
    counts: Counter[str] = Counter()
    for row in rows:
        rid = row["read_id"]
        features, _ = build_features_for_row(
            row,
            sequences.get(rid, ""),
            pools.get(rid, []),
            seg_index,
            max_segment_ed=args.max_segment_ed,
            kmer_size=args.kmer_size,
        )
        assignment = assign_confidence(
            features,
            min_containment=args.min_containment,
            max_umi_ed=args.max_umi_ed,
            min_cell_margin=args.min_cell_margin,
        )
        counts[assignment.tier] += 1
        output_rows.append({
            "read_id": rid,
            "status": "assigned_confidence" if assignment.cell else "unassigned",
            "assigned_cell": assignment.cell,
            "CB_confidence": assignment.tier if assignment.cell else "",
            "containment": assignment.containment if assignment.containment is not None else "",
            "umi_ed": assignment.umi_ed if assignment.umi_ed is not None else "",
            "margin": assignment.margin,
            "n_cont_cells": assignment.n_cont_cells,
            "n_barcode_cells": assignment.n_barcode_cells,
            "n_feature_records": assignment.n_feature_records,
        })

    prefix = Path(args.output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    tsv = Path(f"{prefix}.tsv")
    with tsv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output_rows[0]) if output_rows else [
            "read_id", "status", "assigned_cell", "CB_confidence", "containment",
            "umi_ed", "margin", "n_cont_cells", "n_barcode_cells", "n_feature_records",
        ], delimiter="\t")
        writer.writeheader()
        writer.writerows(output_rows)
    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "method": "filtered_only_tier2_high_median_low",
        "raw_whitelist": "excluded",
        "tier2_reads": len(rows),
        "confidence_counts": dict(counts),
        "thresholds": {
            "min_containment": args.min_containment,
            "max_segment_ed": args.max_segment_ed,
            "max_umi_ed": args.max_umi_ed,
            "min_cell_margin": args.min_cell_margin,
        },
        "output_tsv": str(tsv),
        "duration_s": round(time.time() - started, 3),
    }
    Path(f"{prefix}.summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
