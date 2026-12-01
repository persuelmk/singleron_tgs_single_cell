#!/usr/bin/env python3
"""Merge stage-1 and tier2 rescue into a unified barcode correction table.

Streams stage1 + FASTQ in lockstep — does not keep all qualities/rows in RAM.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
from collections import Counter
from pathlib import Path

from .downstream_from_stage1 import BARCODE_TAG_FIELDS, barcode_tag_from_stage_row
from .progress import progress


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, encoding="utf-8")


def iter_fastq_quality(path: str):
    with open_text(path) as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            handle.readline()
            handle.readline()
            quality = handle.readline().rstrip("\n\r")
            if not quality:
                return
            yield header[1:].split()[0], quality


def load_tier2_rescue(path: str | None, assigned_col: str, status_ok: set[str]) -> dict[str, dict[str, str]]:
    if not path:
        return {}
    with open(path, encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    out: dict[str, dict[str, str]] = {}
    for row in rows:
        assigned = row.get(assigned_col) or row.get("rescued_cell") or row.get("assigned_cell") or ""
        status = row.get("status", "")
        if assigned and status in status_ok:
            out[row["read_id"]] = {
                "CB": assigned,
                "status": status,
                "confidence": row.get("CB_confidence", ""),
            }
    return out


def merge_tier2_rescues(*maps: dict[str, dict[str, str]]) -> dict[str, dict[str, str]]:
    merged: dict[str, dict[str, str]] = {}
    for mapping in maps:
        merged.update(mapping)
    return merged


def main() -> None:
    parser = argparse.ArgumentParser(description="Merge barcode correction sources")
    parser.add_argument("--stage1", required=True)
    parser.add_argument("--fastq", required=True)
    parser.add_argument("--tier2-rescue", help="tier2 joint rescue TSV (cDNA+barcode+UMI on same NGS record)")
    parser.add_argument("--tier2-cell-region", help="deprecated; ignored if --tier2-rescue is set")
    parser.add_argument("--tier2-rescue-umi", help="deprecated alias for legacy umi tiebreak TSV")
    parser.add_argument("--tier3-rescue", help="tier3 raw whitelist joint rescue TSV")
    parser.add_argument(
        "--promote-raw-rescue",
        action="store_true",
        help="Legacy opt-in: write raw-only rescue into CB. By default it is candidate-only.",
    )
    parser.add_argument("--output-tsv", required=True)
    parser.add_argument("--output-json", required=True)
    parser.add_argument("--no-progress", action="store_true")
    args = parser.parse_args()

    tier2_path = args.tier2_rescue or args.tier2_rescue_umi
    tier2 = load_tier2_rescue(
        tier2_path, "rescued_cell", {"rescued_joint", "assigned_confidence"}
    )
    tier3 = load_tier2_rescue(args.tier3_rescue, "rescued_cell", {"rescued_raw_joint"})
    if not tier2 and args.tier2_cell_region:
        tier2_cell = load_tier2_rescue(
            args.tier2_cell_region, "rescued_cell", {"rescued_best_cell"}
        )
        tier2_umi = load_tier2_rescue(
            tier2_path, "assigned_cell", {"strict_cdna", "umi_exact_rescue"}
        ) if tier2_path else {}
        tier2 = merge_tier2_rescues(tier2_cell, tier2_umi)

    counts: Counter[str] = Counter()
    out_path = Path(args.output_tsv)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    fq_iter = iter_fastq_quality(args.fastq)
    with open_text(args.stage1) as stage_handle, open(
        out_path, "w", newline="", encoding="utf-8"
    ) as out_handle:
        reader = csv.DictReader(stage_handle, delimiter="\t")
        writer = csv.DictWriter(out_handle, fieldnames=BARCODE_TAG_FIELDS, delimiter="\t")
        writer.writeheader()
        pbar = progress(desc="merge:stream", unit="read", disable=args.no_progress)
        for row in reader:
            try:
                read_id, quality = next(fq_iter)
            except StopIteration:
                quality = None
                read_id = None
            if quality is not None and read_id != row["read_id"]:
                raise SystemExit(
                    f"stage1/fastq order mismatch: stage1={row['read_id']} fastq={read_id}"
                )
            tag, delta = barcode_tag_from_stage_row(
                row,
                quality,
                tier2=tier2,
                tier3=tier3,
                promote_raw_rescue=args.promote_raw_rescue,
            )
            counts.update(delta)
            writer.writerow(tag)
            pbar.update(1)
        pbar.close()

    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "scope": "merged_barcode_correction",
        "inputs": {
            "stage1": args.stage1,
            "fastq": args.fastq,
            "tier2_rescue": tier2_path,
            "tier3_rescue": args.tier3_rescue,
            "tier2_cell_region": args.tier2_cell_region,
        },
        "output_tsv": str(out_path),
        "raw_rescue_policy": (
            "promoted_to_CB" if args.promote_raw_rescue else "candidate_only_not_written_to_CB"
        ),
        "counts": dict(counts),
        "note": "Streams stage1+FASTQ lockstep; includes UY column for umi step.",
    }
    with open(args.output_json, "w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
