#!/usr/bin/env python3
"""Count TGS reads with full barcode+UMI+cDNA joint alignment to same NGS record."""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import time
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import pysam

from .barcode_format import parse_cr
from .structure_coords import offsets_after_b_end
from .tier2_shared import TgsSpanIndex, evidence, kmers, lev, rc


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, encoding="utf-8")


def load_stage1(path: str) -> list[dict]:
    with open_text(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_barcode_tags(path: str) -> dict[str, dict[str, str]]:
    with open(path, encoding="utf-8") as handle:
        return {row["read_id"]: row for row in csv.DictReader(handle, delimiter="\t")}


def load_fastq_seqs(path: str, ids: set[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    need = set(ids)
    with open_text(path) as handle:
        while need:
            header = handle.readline()
            if not header:
                break
            seq = handle.readline().strip().upper()
            handle.readline()
            handle.readline()
            rid = header[1:].split()[0]
            if rid in need:
                out[rid] = seq
                need.remove(rid)
    return out


def primary_spans(bam_path: str, ids: set[str]) -> dict[str, tuple[str, int, int]]:
    out: dict[str, tuple[str, int, int]] = {}
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for aln in bam:
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                continue
            rid = aln.query_name
            if rid not in ids or rid in out:
                continue
            out[rid] = (bam.get_reference_name(aln.reference_id), aln.reference_start, aln.reference_end)
    return out


@dataclass
class TgsContext:
    cbs: tuple[str, str, str]
    tumi: str
    tk: set[str]
    tier: str
    reason: str
    assigned_cb: str


@dataclass
class ReadJointState:
    n_pass: int = 0
    n_strict: int = 0
    pass_assigned_cb: bool = False
    best: dict | None = None
    best_strict: dict | None = None


def check_record(
    cbs: tuple[str, str, str],
    tumi: str,
    tk: set[str],
    r2: str,
    cb: str,
    cr: str,
    ur: str,
    *,
    max_segment_ed: int,
    max_umi_ed: int,
    min_containment: float,
    kmer_size: int,
) -> dict | None:
    cr_parts = parse_cr(cr)
    if cr_parts is None:
        return None
    barcode_eds = [lev(cbs[i], cr_parts[i], max_segment_ed) for i in range(3)]
    if not all(ed <= max_segment_ed for ed in barcode_eds):
        return None
    umi_ed = lev(tumi, ur.upper(), max_umi_ed)
    if umi_ed > max_umi_ed:
        return None
    if len(r2) < kmer_size:
        return None
    ev = evidence(r2, tk, kmer_size)
    if ev is None:
        return None
    cont, shared = ev[0], ev[1]
    if cont <= min_containment:
        return None
    return {
        "cb": cb,
        "barcode_eds": barcode_eds,
        "umi_ed": umi_ed,
        "containment": cont,
        "shared_kmers": shared,
        "exact_barcode": all(ed == 0 for ed in barcode_eds),
        "exact_all": all(ed == 0 for ed in barcode_eds) and umi_ed == 0,
    }


def update_state(state: ReadJointState, hit: dict, assigned_cb: str) -> None:
    state.n_pass += 1
    if state.best is None or hit["containment"] > state.best["containment"]:
        state.best = hit
    if hit["exact_all"]:
        state.n_strict += 1
        if state.best_strict is None or hit["containment"] > state.best_strict["containment"]:
            state.best_strict = hit
    if assigned_cb and hit["cb"] == assigned_cb:
        state.pass_assigned_cb = True


def prepare_contexts(
    rows: list[dict],
    pos: dict[str, tuple[str, int, int]],
    seqs: dict[str, str],
    tags: dict[str, dict[str, str]],
    kmer_size: int,
) -> tuple[dict[str, TgsContext], Counter[str]]:
    counts: Counter[str] = Counter()
    contexts: dict[str, TgsContext] = {}
    for row in rows:
        rid = row["read_id"]
        counts["input"] += 1
        if row.get("structure_status") != "pass":
            counts["not_structure_pass"] += 1
            continue
        counts["structure_pass"] += 1
        if not (row.get("cb1") and row.get("cb2") and row.get("cb3")):
            counts["missing_tgs_barcode_segments"] += 1
            continue
        counts["has_three_tgs_segments"] += 1
        chrom, start, end = pos.get(rid, ("", -1, -1))
        if not chrom or start < 0 or end <= start or rid not in seqs:
            counts["missing_span_or_seq"] += 1
            continue
        counts["ready_for_joint"] += 1
        seq = rc(seqs[rid]) if row.get("orientation") == "reverse_complement" else seqs[rid]
        off = offsets_after_b_end(row, polyt_window=18)
        if off is None:
            continue
        cdna = seq[int(row["b_end"]) + off[3] :]
        contexts[rid] = TgsContext(
            cbs=tuple(row[f"cb{i}"] for i in (1, 2, 3)),
            tumi=row.get("umi", "").upper(),
            tk=kmers(cdna, kmer_size),
            tier=row.get("tier", ""),
            reason=row.get("reason", ""),
            assigned_cb=tags.get(rid, {}).get("CB", "") or row.get("best_cell", ""),
        )
        if contexts[rid].assigned_cb:
            counts["has_assigned_cb"] += 1
    return contexts, counts


def stream_joint_pass(
    ngs_bam_path: str,
    spans: dict[str, tuple[str, int, int]],
    contexts: dict[str, TgsContext],
    *,
    max_segment_ed: int,
    max_umi_ed: int,
    min_containment: float,
    kmer_size: int,
) -> dict[str, ReadJointState]:
    eligible = set(contexts)
    span_index = TgsSpanIndex({rid: spans[rid] for rid in eligible if rid in spans})
    states: dict[str, ReadJointState] = defaultdict(ReadJointState)
    n_ngs = 0
    n_pairs = 0

    with pysam.AlignmentFile(ngs_bam_path) as bam:
        for aln in bam:
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                continue
            if not all(aln.has_tag(tag) for tag in ("CB", "CR", "UR")):
                continue
            if aln.has_tag("NH") and int(aln.get_tag("NH")) > 1:
                continue
            n_ngs += 1
            if n_ngs % 100000 == 0:
                print(f"[full_joint] scanned {n_ngs} NGS records, {n_pairs} joint checks", flush=True)

            chrom = bam.get_reference_name(aln.reference_id)
            matched = span_index.query(chrom, aln.reference_start, aln.reference_end)
            if not matched:
                continue

            cb = aln.get_tag("CB").strip().upper().replace("-", "_")
            cr = str(aln.get_tag("CR")).strip().upper().replace("-", "_")
            ur = str(aln.get_tag("UR")).strip().upper()
            r2 = (aln.query_sequence or "").upper()

            for rid in matched:
                if rid not in eligible:
                    continue
                ctx = contexts[rid]
                hit = check_record(
                    ctx.cbs,
                    ctx.tumi,
                    ctx.tk,
                    r2,
                    cb,
                    cr,
                    ur,
                    max_segment_ed=max_segment_ed,
                    max_umi_ed=max_umi_ed,
                    min_containment=min_containment,
                    kmer_size=kmer_size,
                )
                if hit:
                    n_pairs += 1
                    update_state(states[rid], hit, ctx.assigned_cb)

    print(
        f"[full_joint] NGS scan done: {n_ngs} records, {n_pairs} passing joint checks",
        flush=True,
    )
    return states


def finalize(
    rows: list[dict],
    contexts: dict[str, TgsContext],
    base_counts: Counter[str],
    states: dict[str, ReadJointState],
) -> dict:
    counts = Counter(base_counts)
    strict_counts: Counter[str] = Counter()
    subgroup: Counter[str] = Counter()

    for row in rows:
        subgroup[f"tier:{row.get('tier', '')}"] += 1

    for rid, ctx in contexts.items():
        st = states.get(rid, ReadJointState())
        if st.n_pass:
            counts["joint_pass_any_record"] += 1
            if ctx.reason == "unique_best":
                counts["joint_pass_tier1_unique"] += 1
            if ctx.tier == "tier2":
                counts["joint_pass_tier2"] += 1
        else:
            counts["no_joint_pass"] += 1
        if st.pass_assigned_cb:
            counts["pass_with_assigned_cb"] += 1
        if st.n_strict:
            strict_counts["exact_barcode_umi_any_record"] += 1
        if st.best and st.best["exact_barcode"] and st.best["umi_ed"] == 0:
            strict_counts["exact_barcode_umi_best_record"] += 1
        if st.best_strict:
            strict_counts["exact_all_best_record"] += 1

    total = counts["input"] or 1
    sp = counts["structure_pass"] or 1
    three = counts["has_three_tgs_segments"] or 1
    ready = counts["ready_for_joint"] or 1

    return {
        "counts": dict(counts),
        "strict_counts": dict(strict_counts),
        "subgroup": dict(subgroup),
        "rates": {
            "joint_pass_over_all_tgs": round(counts["joint_pass_any_record"] / total, 6),
            "joint_pass_over_structure_pass": round(counts["joint_pass_any_record"] / sp, 6),
            "joint_pass_over_three_segment": round(counts["joint_pass_any_record"] / three, 6),
            "joint_pass_over_ready": round(counts["joint_pass_any_record"] / ready, 6),
            "exact_all_over_all_tgs": round(strict_counts.get("exact_all_best_record", 0) / total, 6),
            "exact_all_over_structure_pass": round(strict_counts.get("exact_all_best_record", 0) / sp, 6),
            "pass_with_assigned_cb_over_has_cb": round(
                counts["pass_with_assigned_cb"] / (counts["has_assigned_cb"] or 1), 6
            ),
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage1-tsv", required=True)
    parser.add_argument("--barcode-tags", required=True)
    parser.add_argument("--tgs-fastq", required=True)
    parser.add_argument("--tgs-align-bam", required=True, help="trimmed sorted BAM for TGS spans")
    parser.add_argument("--ngs-bam", required=True)
    parser.add_argument("--output-json", required=True)
    parser.add_argument("--max-segment-ed", type=int, default=2)
    parser.add_argument("--max-umi-ed", type=int, default=3)
    parser.add_argument("--min-containment", type=float, default=0.60)
    parser.add_argument("--kmer-size", type=int, default=11)
    args = parser.parse_args()

    t0 = time.time()
    stage_rows = load_stage1(args.stage1_tsv)
    tags = load_barcode_tags(args.barcode_tags)
    target_ids = {row["read_id"] for row in stage_rows if row.get("structure_status") == "pass"}
    seqs = load_fastq_seqs(args.tgs_fastq, target_ids)
    pos = primary_spans(args.tgs_align_bam, target_ids)

    contexts, base_counts = prepare_contexts(stage_rows, pos, seqs, tags, args.kmer_size)
    print(f"[full_joint] {len(contexts)} TGS reads ready; single-pass NGS scan...", flush=True)

    states = stream_joint_pass(
        args.ngs_bam,
        pos,
        contexts,
        max_segment_ed=args.max_segment_ed,
        max_umi_ed=args.max_umi_ed,
        min_containment=args.min_containment,
        kmer_size=args.kmer_size,
    )
    result = finalize(stage_rows, contexts, base_counts, states)

    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "scope": "tgs_ngs_full_barcode_umi_cdna_joint_alignment",
        "definition": {
            "joint_pass": (
                "same NGS record: all 3 TGS cb segments vs NGS CR each ED<=max_segment_ed, "
                "TGS UMI vs NGS UR ED<=max_umi_ed, R2-TGS cDNA 11-mer containment>min_containment"
            ),
            "exact_all": "joint_pass with barcode ED=0 for all 3 segments and UMI ED=0 (best record)",
            "span_source": "TGS trimmed minimap2 primary alignment",
            "method": "single NGS BAM scan + TgsSpanIndex overlap assignment",
        },
        "parameters": {
            "max_segment_ed": args.max_segment_ed,
            "max_umi_ed": args.max_umi_ed,
            "min_containment": args.min_containment,
            "kmer_size": args.kmer_size,
        },
        **result,
        "duration_s": round(time.time() - t0, 3),
    }

    out = Path(args.output_json)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
