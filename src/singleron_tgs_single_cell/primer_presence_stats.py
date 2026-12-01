#!/usr/bin/env python3
"""Primer presence statistics on raw TGS reads (count only; never filters).

For each input read, search Illumina (5′) and ISPCR (3′) motifs in both
orientations near either end (unoriented ONT). Optionally join stage1
``structure_status`` to report ISPCR rate among linker structure_pass reads.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
from collections import Counter
from pathlib import Path

from .cdna_orient import (
    DEFAULT_PRIMER_3,
    DEFAULT_PRIMER_5,
    PrimerHit,
    _best_hit_in_region,
    revcomp,
)
from .progress import progress


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, encoding="utf-8")


def find_motif_either_orientation(
    seq: str,
    motif: str,
    *,
    max_edits: int,
    end_window: int,
) -> PrimerHit | None:
    """Best hit of motif or its RC in either end window."""
    seq = seq.upper()
    motif = motif.upper()
    n = len(seq)
    if not motif or n == 0:
        return None
    w = min(n, max(end_window, len(motif) + 8))
    regions = [(0, w)]
    if n > w:
        regions.append((n - w, n))
    best: PrimerHit | None = None
    for pattern in (motif, revcomp(motif)):
        for a, b in regions:
            hit = _best_hit_in_region(pattern, seq, a, b, max_edits)
            if hit is None:
                continue
            cand = PrimerHit(name=pattern, start=hit.start, end=hit.end, edits=hit.edits)
            if best is None or cand.edits < best.edits or (
                cand.edits == best.edits and cand.start < best.start
            ):
                best = cand
    return best


def load_structure_pass(stage1: str | None) -> dict[str, str]:
    """read_id -> structure_status (empty if no stage1)."""
    if not stage1:
        return {}
    out: dict[str, str] = {}
    with open_text(stage1) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            out[row["read_id"]] = row.get("structure_status", "")
    return out


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Count Illumina / ISPCR primer presence (no filtering)"
    )
    parser.add_argument("--fastq", required=True, help="Input TGS FASTQ (.fq/.fq.gz)")
    parser.add_argument(
        "--stage1",
        default="",
        help="Optional stage1 TSV/TSV.gz to annotate structure_pass",
    )
    parser.add_argument("--output-tsv", required=True)
    parser.add_argument("--output-json", required=True)
    parser.add_argument("--primer-5", default=DEFAULT_PRIMER_5, help="Illumina / R1 motif")
    parser.add_argument("--primer-3", default=DEFAULT_PRIMER_3, help="ISPCR motif")
    parser.add_argument("--max-edits", type=int, default=3)
    parser.add_argument("--end-window", type=int, default=150)
    parser.add_argument(
        "--limit",
        type=int,
        default=0,
        help="Only scan the first N FASTQ reads (0 = all). Match --stage1-limit smoke tests.",
    )
    parser.add_argument("--no-progress", action="store_true")
    args = parser.parse_args(argv)

    structure = load_structure_pass(args.stage1 or None)
    counts: Counter[str] = Counter()
    rows: list[dict] = []
    limit = max(0, int(args.limit))

    with open_text(args.fastq) as handle:
        pbar = progress(
            desc="primer-stats",
            unit="read",
            total=limit or None,
            disable=args.no_progress,
        )
        while True:
            if limit and counts["input_reads"] >= limit:
                break
            header = handle.readline()
            if not header:
                break
            seq = handle.readline().strip().upper()
            handle.readline()
            qual = handle.readline()
            if not qual:
                break
            rid = header[1:].split()[0]
            pbar.update(1)
            counts["input_reads"] += 1

            hit5 = find_motif_either_orientation(
                seq, args.primer_5, max_edits=args.max_edits, end_window=args.end_window
            )
            hit3 = find_motif_either_orientation(
                seq, args.primer_3, max_edits=args.max_edits, end_window=args.end_window
            )
            has_illumina = hit5 is not None
            has_ispcr = hit3 is not None
            if has_illumina:
                counts["has_illumina"] += 1
            if has_ispcr:
                counts["has_ispcr"] += 1
            if has_illumina and has_ispcr:
                counts["has_both_primers"] += 1
            if has_illumina and not has_ispcr:
                counts["illumina_only"] += 1
            if has_ispcr and not has_illumina:
                counts["ispcr_only"] += 1
            if not has_illumina and not has_ispcr:
                counts["neither_primer"] += 1

            st = structure.get(rid, "")
            structure_pass = st == "pass"
            if structure:
                counts["stage1_joined"] += 1
                if structure_pass:
                    counts["structure_pass"] += 1
                    if has_ispcr:
                        counts["structure_pass_has_ispcr"] += 1
                    if has_illumina:
                        counts["structure_pass_has_illumina"] += 1
                    if has_illumina and has_ispcr:
                        counts["structure_pass_has_both"] += 1

            rows.append(
                {
                    "read_id": rid,
                    "read_length": len(seq),
                    "has_illumina": int(has_illumina),
                    "illumina_edits": hit5.edits if hit5 else "",
                    "illumina_start": hit5.start if hit5 else "",
                    "illumina_end": hit5.end if hit5 else "",
                    "has_ispcr": int(has_ispcr),
                    "ispcr_edits": hit3.edits if hit3 else "",
                    "ispcr_start": hit3.start if hit3 else "",
                    "ispcr_end": hit3.end if hit3 else "",
                    "has_both_primers": int(has_illumina and has_ispcr),
                    "structure_status": st,
                    "structure_pass": int(structure_pass) if structure else "",
                }
            )
        pbar.close()

    n = counts["input_reads"] or 1
    sp = counts["structure_pass"] or 1
    rates = {
        "frac_has_ispcr": counts["has_ispcr"] / n,
        "frac_has_illumina": counts["has_illumina"] / n,
        "frac_has_both_primers": counts["has_both_primers"] / n,
        "frac_structure_pass_has_ispcr": (
            counts["structure_pass_has_ispcr"] / sp if counts["structure_pass"] else None
        ),
        "frac_structure_pass_has_illumina": (
            counts["structure_pass_has_illumina"] / sp if counts["structure_pass"] else None
        ),
    }

    out_tsv = Path(args.output_tsv)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0].keys()) if rows else ["read_id"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)

    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "scope": "primer_presence_stats_no_filter",
        "note": (
            "Count-only: motif or RC sought in either end window; does not filter reads. "
            "Primers: Illumina (5′) and ISPCR (3′)."
        ),
        "parameters": {
            "primer_5_illumina": args.primer_5,
            "primer_3_ispcr": args.primer_3,
            "max_edits": args.max_edits,
            "end_window": args.end_window,
            "limit": limit or None,
            "fastq": args.fastq,
            "stage1": args.stage1 or None,
        },
        "counts": dict(counts),
        "rates": rates,
        "outputs": {"per_read_tsv": str(out_tsv), "summary_json": args.output_json},
    }
    with open(args.output_json, "w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
