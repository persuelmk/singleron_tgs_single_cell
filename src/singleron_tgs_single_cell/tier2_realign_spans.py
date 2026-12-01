#!/usr/bin/env python3
"""Trim tier2 TGS reads to polyT+cDNA, minimap2 realign, export primary spans."""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import subprocess
import time
from collections import Counter
from pathlib import Path

import pysam

from .trim_tgs_for_align import clip_3prime_ispcr, normalize, open_text, polyt_start
from .cdna_orient import DEFAULT_PRIMER_3
from .tier2_shared import load_tier2_rows


def run(cmd: list[str]) -> None:
    subprocess.run(cmd, check=True)


def trim_tier2_fastq(rows: list[dict], fastq: str, out_fq: Path, min_len: int) -> tuple[list[dict], Counter]:
    ids = {row["read_id"] for row in rows}
    sequences: dict[str, tuple[str, str]] = {}
    with open_text(fastq) as handle:
        while True:
            if len(sequences) >= len(ids):
                break
            header = handle.readline()
            if not header:
                break
            sequence = handle.readline().strip().upper()
            handle.readline()
            quality = handle.readline().rstrip("\n\r")
            if not quality:
                break
            read_id = header[1:].split()[0]
            if read_id in ids:
                sequences[read_id] = (sequence, quality)

    trim_rows: list[dict] = []
    counts: Counter[str] = Counter()
    opener = gzip.open if str(out_fq).endswith(".gz") else open
    with opener(out_fq, "wt") as out_handle:
        for row in rows:
            rid = row["read_id"]
            counts["tier2_reads"] += 1
            if row.get("structure_status") != "pass":
                counts["skipped_not_structure_pass"] += 1
                trim_rows.append({"read_id": rid, "trim_status": "skipped_not_structure_pass"})
                continue
            if rid not in sequences:
                counts["missing_fastq"] += 1
                trim_rows.append({"read_id": rid, "trim_status": "missing_fastq"})
                continue
            start = polyt_start(row)
            if start is None:
                counts["missing_coords"] += 1
                trim_rows.append({"read_id": rid, "trim_status": "missing_coords"})
                continue
            seq, qual = normalize(*sequences[rid], row.get("orientation", ""))
            trimmed_seq = seq[start:]
            trimmed_qual = qual[start:]
            trimmed_seq, trimmed_qual, clipped, _ed = clip_3prime_ispcr(
                trimmed_seq, trimmed_qual, DEFAULT_PRIMER_3
            )
            if clipped:
                counts["ispcr_3prime_clipped"] += 1
            if len(trimmed_seq) < min_len:
                counts["too_short"] += 1
                trim_rows.append(
                    {
                        "read_id": rid,
                        "trim_status": "too_short",
                        "trimmed_length": len(trimmed_seq),
                    }
                )
                continue
            out_handle.write(f"@{rid}\n{trimmed_seq}\n+\n{trimmed_qual}\n")
            counts["trimmed"] += 1
            trim_rows.append(
                {
                    "read_id": rid,
                    "trim_status": "trimmed",
                    "polyt_start": start,
                    "trimmed_length": len(trimmed_seq),
                }
            )
    return trim_rows, counts


def primary_spans(bam_path: str, read_ids: set[str]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    remain = set(read_ids)
    with pysam.AlignmentFile(bam_path) as bam:
        for aln in bam:
            rid = aln.query_name.split()[0]
            if rid not in remain or aln.is_secondary or aln.is_supplementary:
                continue
            if aln.is_unmapped:
                out[rid] = {
                    "align_status": "unmapped",
                    "chrom": "",
                    "start": -1,
                    "end": -1,
                    "span_length": 0,
                    "mapq": 0,
                    "nh": 0,
                }
            else:
                out[rid] = {
                    "align_status": "mapped",
                    "chrom": bam.get_reference_name(aln.reference_id),
                    "start": aln.reference_start,
                    "end": aln.reference_end,
                    "span_length": aln.reference_end - aln.reference_start,
                    "mapq": aln.mapping_quality,
                    "nh": int(aln.get_tag("NH")) if aln.has_tag("NH") else 1,
                }
            remain.remove(rid)
            if not remain:
                break
    for rid in remain:
        out[rid] = {
            "align_status": "missing_from_bam",
            "chrom": "",
            "start": -1,
            "end": -1,
            "span_length": 0,
            "mapq": 0,
            "nh": 0,
        }
    return out


def load_spans_tsv(path: str) -> dict[str, tuple[str, int, int]]:
    out: dict[str, tuple[str, int, int]] = {}
    with open(path, encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("align_status") == "mapped" and row.get("chrom"):
                out[row["read_id"]] = (row["chrom"], int(row["start"]), int(row["end"]))
            else:
                out[row["read_id"]] = ("", -1, -1)
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage1-tsv", required=True)
    parser.add_argument("--tgs-fastq", required=True)
    parser.add_argument("--reference-fasta", required=True)
    parser.add_argument("--output-prefix", required=True)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--min-trimmed-length", type=int, default=50)
    parser.add_argument("--samtools", default="samtools")
    args = parser.parse_args()

    t0 = time.time()
    prefix = Path(args.output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    trimmed_fq = Path(str(prefix) + ".trimmed.fq.gz")
    sorted_bam = Path(str(prefix) + ".sorted.bam")

    rows = load_tier2_rows(args.stage1_tsv)
    trim_rows, trim_counts = trim_tier2_fastq(rows, args.tgs_fastq, trimmed_fq, args.min_trimmed_length)

    if trim_counts["trimmed"] == 0:
        raise SystemExit("No tier2 reads trimmed; cannot run minimap2")

    from .align import resolve_minimap2_index

    ref = resolve_minimap2_index(
        args.reference_fasta, threads=args.threads, build_if_missing=False
    )
    log_path = Path(str(prefix) + ".minimap2.log")
    with log_path.open("w", encoding="utf-8") as log_handle:
        log_handle.write(
            f"minimap2 -ax splice -t {args.threads} -K 10M {ref} {trimmed_fq} "
            f"| samtools view -h -F 2308 | samtools sort ...\n"
        )
        mm2 = subprocess.Popen(
            [
                "minimap2",
                "-ax",
                "splice",
                "--secondary=no",
                "-t",
                str(args.threads),
                "-K",
                "10M",
                ref,
                str(trimmed_fq),
            ],
            stdout=subprocess.PIPE,
            stderr=log_handle,
        )
        assert mm2.stdout is not None
        view = subprocess.Popen(
            [args.samtools, "view", "-h", "-F", "2308", "-"],
            stdin=mm2.stdout,
            stdout=subprocess.PIPE,
            stderr=log_handle,
        )
        mm2.stdout.close()
        sort_cmd = [
            args.samtools,
            "sort",
            "-@",
            str(args.threads),
            "-o",
            str(sorted_bam),
            "-",
        ]
        assert view.stdout is not None
        subprocess.run(sort_cmd, stdin=view.stdout, check=True)
        view.stdout.close()
        view_rc = view.wait()
        rc = mm2.wait()
        if rc or view_rc:
            raise RuntimeError(f"minimap2/view failed: minimap2={rc} view={view_rc}")

    run([args.samtools, "index", "-@", str(args.threads), str(sorted_bam)])

    read_ids = {row["read_id"] for row in rows}
    spans = primary_spans(str(sorted_bam), read_ids)
    trim_by_id = {row["read_id"]: row for row in trim_rows}

    span_rows = []
    align_counts: Counter[str] = Counter()
    span_lengths: list[int] = []
    for row in rows:
        rid = row["read_id"]
        trim_info = trim_by_id.get(rid, {})
        span = spans.get(
            rid,
            {
                "align_status": "missing_from_bam",
                "chrom": "",
                "start": -1,
                "end": -1,
                "span_length": 0,
                "mapq": 0,
                "nh": 0,
            },
        )
        align_counts[span["align_status"]] += 1
        if span["align_status"] == "mapped":
            span_lengths.append(span["span_length"])
        span_rows.append(
            {
                "read_id": rid,
                "trim_status": trim_info.get("trim_status", "missing_trim_row"),
                "trimmed_length": trim_info.get("trimmed_length", ""),
                "polyt_start": trim_info.get("polyt_start", ""),
                "align_status": span["align_status"],
                "chrom": span["chrom"],
                "start": span["start"],
                "end": span["end"],
                "span_length": span["span_length"],
                "mapq": span["mapq"],
                "nh": span["nh"],
                "region": (
                    f"{span['chrom']}:{span['start'] + 1}-{span['end']}"
                    if span["align_status"] == "mapped"
                    else ""
                ),
            }
        )

    span_tsv = Path(str(prefix) + ".spans.tsv")
    cols = [
        "read_id",
        "trim_status",
        "trimmed_length",
        "polyt_start",
        "align_status",
        "chrom",
        "start",
        "end",
        "span_length",
        "mapq",
        "nh",
        "region",
    ]
    with span_tsv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(span_rows)

    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "method": "tier2_trim_polyt_cdna_then_minimap2_splice_primary_span",
        "inputs": {
            "stage1_tsv": args.stage1_tsv,
            "tgs_fastq": args.tgs_fastq,
            "reference_fasta": args.reference_fasta,
        },
        "outputs": {
            "trimmed_fastq": str(trimmed_fq),
            "sorted_bam": str(sorted_bam),
            "spans_tsv": str(span_tsv),
            "minimap2_log": str(log_path),
        },
        "trim_counts": dict(trim_counts),
        "align_status_counts": dict(align_counts),
        "mapped_span_length": {
            "n": len(span_lengths),
            "median": sorted(span_lengths)[len(span_lengths) // 2] if span_lengths else 0,
            "mean": round(sum(span_lengths) / len(span_lengths), 1) if span_lengths else 0,
            "max": max(span_lengths) if span_lengths else 0,
        },
        "duration_s": round(time.time() - t0, 3),
    }
    summary_path = Path(str(prefix) + ".summary.json")
    summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
