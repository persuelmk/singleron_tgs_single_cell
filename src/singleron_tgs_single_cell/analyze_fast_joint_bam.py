#!/usr/bin/env python3
"""Fast TGS-NGS joint rate using tagged BAMs + CB-indexed regional lookup."""
from __future__ import annotations

import argparse
import json
import time
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

import pysam

from .barcode_format import parse_cr
from .tier2_shared import evidence, kmers, lev

BIN = 10000


def barcode_ok(tgs: tuple[str, str, str], ngs: tuple[str, str, str], max_ed: int) -> bool:
    return all(lev(tgs[i], ngs[i], max_ed) <= max_ed for i in range(3))


@dataclass(slots=True)
class NgsRec:
    start: int
    end: int
    cb: str
    cr: tuple[str, str, str]
    ur: str
    r2: str


@dataclass
class NgsIndex:
    by_bin: dict[tuple[str, int], list[NgsRec]]
    by_cb: dict[tuple[str, int, str], list[NgsRec]]


def build_ngs_index(ngs_bam: str, bin_size: int) -> NgsIndex:
    by_bin: dict[tuple[str, int], list[NgsRec]] = defaultdict(list)
    by_cb: dict[tuple[str, int, str], list[NgsRec]] = defaultdict(list)
    n = 0
    with pysam.AlignmentFile(ngs_bam) as bam:
        for aln in bam:
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                continue
            if not all(aln.has_tag(t) for t in ("CB", "CR", "UR")):
                continue
            if aln.has_tag("NH") and int(aln.get_tag("NH")) > 1:
                continue
            cr = parse_cr(str(aln.get_tag("CR")))
            if cr is None:
                continue
            chrom = bam.get_reference_name(aln.reference_id)
            start, end = aln.reference_start, aln.reference_end
            cb = aln.get_tag("CB").strip().upper().replace("-", "_")
            rec = NgsRec(
                start=start,
                end=end,
                cb=cb,
                cr=cr,
                ur=str(aln.get_tag("UR")).strip().upper(),
                r2=(aln.query_sequence or "").upper(),
            )
            lo = start // bin_size
            hi = max(start, end - 1) // bin_size
            for b in range(lo, hi + 1):
                by_bin[(chrom, b)].append(rec)
                by_cb[(chrom, b, cb)].append(rec)
            n += 1
    print(f"[fast_joint] NGS indexed: {n} records", flush=True)
    return NgsIndex(by_bin=by_bin, by_cb=by_cb)


def candidates(
    index: NgsIndex,
    chrom: str,
    start: int,
    end: int,
    bin_size: int,
    tgs_cb: str,
) -> list[NgsRec]:
    lo = start // bin_size
    hi = max(start, end - 1) // bin_size
    seen: set[tuple[str, int, int]] = set()
    out: list[NgsRec] = []
    for b in range(lo, hi + 1):
        pool = (
            index.by_cb.get((chrom, b, tgs_cb), ())
            if tgs_cb
            else index.by_bin.get((chrom, b), ())
        )
        for rec in pool:
            key = (rec.cb, rec.start, rec.end)
            if key in seen:
                continue
            if rec.start < end and rec.end > start:
                seen.add(key)
                out.append(rec)
    return out


def try_joint(
    tgs_cr: tuple[str, str, str],
    tgs_ur: str,
    tk: set[str],
    rec: NgsRec,
    *,
    max_segment_ed: int,
    max_umi_ed: int,
    min_containment: float,
    kmer_size: int,
) -> bool:
    if not barcode_ok(tgs_cr, rec.cr, max_segment_ed):
        return False
    if lev(tgs_ur, rec.ur, max_umi_ed) > max_umi_ed:
        return False
    if len(rec.r2) < kmer_size:
        return False
    ev = evidence(rec.r2, tk, kmer_size)
    return ev is not None and ev[0] > min_containment


def analyze(
    tgs_bam: str,
    index: NgsIndex,
    *,
    max_segment_ed: int,
    max_umi_ed: int,
    min_containment: float,
    kmer_size: int,
    bin_size: int,
) -> dict:
    counts: Counter[str] = Counter()
    strict: Counter[str] = Counter()
    seen: set[str] = set()

    with pysam.AlignmentFile(tgs_bam) as bam:
        for aln in bam:
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                continue
            rid = aln.query_name
            if rid in seen:
                continue
            if not aln.has_tag("CR") or not aln.has_tag("UR"):
                counts["tgs_no_cr_ur"] += 1
                continue
            tgs_cr = parse_cr(str(aln.get_tag("CR")))
            if tgs_cr is None:
                counts["tgs_bad_cr"] += 1
                continue
            seq = (aln.query_sequence or "").upper()
            if len(seq) < kmer_size:
                counts["tgs_short_seq"] += 1
                continue

            seen.add(rid)
            counts["tgs_input"] += 1
            chrom = bam.get_reference_name(aln.reference_id)
            start, end = aln.reference_start, aln.reference_end
            tgs_ur = str(aln.get_tag("UR")).strip().upper()
            tgs_cb = aln.get_tag("CB").strip().upper().replace("-", "_") if aln.has_tag("CB") else ""
            if tgs_cb:
                counts["tgs_with_cb"] += 1

            tk = kmers(seq, kmer_size)
            joint = False
            exact = False
            for rec in candidates(index, chrom, start, end, bin_size, tgs_cb):
                if not try_joint(
                    tgs_cr, tgs_ur, tk, rec,
                    max_segment_ed=max_segment_ed,
                    max_umi_ed=max_umi_ed,
                    min_containment=min_containment,
                    kmer_size=kmer_size,
                ):
                    continue
                joint = True
                if all(tgs_cr[i] == rec.cr[i] for i in range(3)) and tgs_ur == rec.ur:
                    exact = True
                break

            if joint:
                counts["joint_pass"] += 1
            if exact:
                strict["exact_barcode_umi"] += 1

            if counts["tgs_input"] % 1000 == 0:
                print(f"[fast_joint] checked {counts['tgs_input']} TGS reads", flush=True)

    n = counts["tgs_input"] or 1
    return {
        "counts": dict(counts),
        "strict_counts": dict(strict),
        "rates": {
            "joint_pass_over_tgs": round(counts["joint_pass"] / n, 6),
            "exact_barcode_umi_over_tgs": round(strict.get("exact_barcode_umi", 0) / n, 6),
        },
    }


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--tgs-bam", required=True)
    p.add_argument("--ngs-bam", required=True)
    p.add_argument("--output-json", required=True)
    p.add_argument("--max-segment-ed", type=int, default=2)
    p.add_argument("--max-umi-ed", type=int, default=3)
    p.add_argument("--min-containment", type=float, default=0.60)
    p.add_argument("--kmer-size", type=int, default=11)
    p.add_argument("--bin-size", type=int, default=BIN)
    args = p.parse_args()

    t0 = time.time()
    idx = build_ngs_index(args.ngs_bam, args.bin_size)
    result = analyze(
        args.tgs_bam,
        idx,
        max_segment_ed=args.max_segment_ed,
        max_umi_ed=args.max_umi_ed,
        min_containment=args.min_containment,
        kmer_size=args.kmer_size,
        bin_size=args.bin_size,
    )
    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "scope": "fast_tgs_ngs_joint_same_locus",
        "inputs": {"tgs_bam": args.tgs_bam, "ngs_bam": args.ngs_bam},
        "definition": {
            "locus": "TGS/NGS primary alignments overlap (10kb bins); same NGS record passes CR+UR+cDNA gates",
            "joint_pass": "3xCR ED<=2, UR ED<=3, R2 containment>0.60; uses TGS CB to narrow NGS candidates when present",
        },
        "parameters": vars(args),
        **result,
        "duration_s": round(time.time() - t0, 3),
    }
    out = Path(args.output_json)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
