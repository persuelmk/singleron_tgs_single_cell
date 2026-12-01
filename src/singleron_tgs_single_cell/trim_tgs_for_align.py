#!/usr/bin/env python3
"""Trim TGS reads to cDNA for minimap2 alignment.

Streams stage1 + FASTQ in lockstep (same read order) — O(1) sequence memory.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
from collections import Counter
from pathlib import Path

from .cdna_orient import DEFAULT_PRIMER_3
from .downstream_from_stage1 import (
    TRIM_TSV_FIELDS,
    clip_3prime_ispcr,
    normalize_seq_qual,
    trim_one_read,
)
from .progress import progress
from .structure_coords import polyt_start_abs as polyt_start

# Back-compat aliases for tier2_realign_spans
normalize = normalize_seq_qual


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, encoding="utf-8")


def iter_fastq(path: str):
    with open_text(path) as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence = handle.readline().strip().upper()
            handle.readline()
            quality = handle.readline().rstrip("\n\r")
            if not quality:
                return
            yield header[1:].split()[0], sequence, quality


def main() -> None:
    parser = argparse.ArgumentParser(description="Trim TGS reads to cDNA for alignment")
    parser.add_argument("--stage1", required=True)
    parser.add_argument("--fastq", required=True)
    parser.add_argument("--output-fastq", required=True)
    parser.add_argument("--output-tsv", required=True)
    parser.add_argument("--output-json", required=True)
    parser.add_argument("--min-trimmed-length", type=int, default=50)
    parser.add_argument(
        "--cdna-orientation",
        choices=("polya_sense", "polyt_5prime"),
        default="polya_sense",
        help="polya_sense=pychopper-like 5′cDNA→3′polyA (default); polyt_5prime=legacy 5′polyT→cDNA",
    )
    parser.add_argument(
        "--primer-3",
        default=DEFAULT_PRIMER_3,
        help="3′ ISPCR motif to clip after polyT start (empty string disables)",
    )
    parser.add_argument("--primer-3-max-edits", type=int, default=3)
    parser.add_argument("--primer-3-end-window", type=int, default=150)
    parser.add_argument("--no-progress", action="store_true")
    args = parser.parse_args()

    counts: Counter[str] = Counter()
    out_path = Path(args.output_fastq)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    Path(args.output_tsv).parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if str(out_path).endswith(".gz") else open

    fq_iter = iter_fastq(args.fastq)
    with open_text(args.stage1) as stage_handle, opener(out_path, "wt") as out_fq, open(
        args.output_tsv, "w", newline="", encoding="utf-8"
    ) as out_tsv:
        reader = csv.DictReader(stage_handle, delimiter="\t")
        writer = csv.DictWriter(
            out_tsv, fieldnames=TRIM_TSV_FIELDS, delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        pbar = progress(desc="trim:stream", unit="read", disable=args.no_progress)
        for row in reader:
            try:
                read_id, seq, quality = next(fq_iter)
            except StopIteration:
                counts["fastq_ended_early"] += 1
                trim_row = {"read_id": row["read_id"], "status": "missing_fastq"}
                writer.writerow(trim_row)
                counts["missing_fastq"] += 1
                counts["reads"] += 1
                pbar.update(1)
                continue
            if read_id != row["read_id"]:
                raise SystemExit(
                    f"stage1/fastq order mismatch: stage1={row['read_id']} fastq={read_id}"
                )
            trim_row, emitted, delta = trim_one_read(
                row,
                seq,
                quality,
                cdna_orientation=args.cdna_orientation,
                min_trimmed_length=args.min_trimmed_length,
                primer_3=args.primer_3,
                primer_3_max_edits=args.primer_3_max_edits,
                primer_3_end_window=args.primer_3_end_window,
            )
            counts.update(delta)
            writer.writerow(trim_row)
            if emitted is not None:
                tseq, tqual = emitted
                out_fq.write(f"@{read_id}\n{tseq}\n+\n{tqual}\n")
            pbar.update(1)
        pbar.close()

    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "scope": "trim_cdna_for_align",
        "cdna_orientation": args.cdna_orientation,
        "primer_3": args.primer_3,
        "note": (
            "Cut at polyT start, clip 3′ ISPCR on working strand, then optionally RC to "
            "polya_sense (5′cDNA→3′polyA). Streams stage1+FASTQ lockstep (O(1) seq RAM)."
        ),
        "inputs": {"stage1": args.stage1, "fastq": args.fastq},
        "outputs": {"trimmed_fastq": str(out_path), "trim_tsv": args.output_tsv},
        "counts": dict(counts),
    }
    with open(args.output_json, "w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
