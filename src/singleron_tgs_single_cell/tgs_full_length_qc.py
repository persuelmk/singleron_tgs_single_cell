"""Classify TGS stage-1 reads as full-length / chimera and export normalized FASTQ.

Definitions (CURRENT) — two *independent* flags, not a partition:
  - full_length (both_primers): both end primers present — independent of
    structure_pass / linker / polyT / cassette position
  - chimera (is_chimera): structure_pass AND cassette_start > chimera_prefix_bp
    (linker/cassette far from read 5' start). Does NOT require missing primers.
  - not_both_primers: structure_pass, not full_length, not chimera (residual
    label only; not a peer biological class for pie charts)
  - no_linker / orientation_ambiguous / linker_not_full_length: structure
    failures when not already called full_length

A read can be both full_length and chimera. Do not force these into one pie.

Primers default to CROP Illumina / ISPCR; pipeline overrides from sample
``orientation.primer_5`` / ``primer_3``.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
from collections import Counter
from dataclasses import dataclass
from typing import Optional

RC = str.maketrans("ACGTN", "TGCAN")

# Defaults kept for CLI/legacy; pipeline passes orientation.primer_5/3 from sample config.
DEFAULT_PRIMER_5 = "TCCCTACACGACGCTCTTCCGATCT"  # Illumina / R1 (CROP)
DEFAULT_PRIMER_3 = "AAGCAGTGGTATCAACGCAGAGT"  # ISPCR core (CROP)


def revcomp(seq: str) -> str:
    return seq.translate(RC)[::-1]


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, encoding="utf-8")


def iter_fastq(path: str):
    """Yield (read_id, sequence, quality) — O(1) RAM."""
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


def fastq_by_id(path: str) -> dict[str, tuple[str, str]]:
    """Legacy full-index helper (OOM on large FASTQ). Prefer ``iter_fastq``."""
    out: dict[str, tuple[str, str]] = {}
    for read_id, sequence, quality in iter_fastq(path):
        out[read_id] = (sequence, quality)
    return out


QC_FIELDNAMES = [
    "read_id",
    "category",
    "structure_status",
    "reason",
    "cassette_start",
    "primer_to_linker_gap",
    "primer5_start",
    "primer5_end",
    "primer5_identity",
    "primer3_start",
    "primer3_end",
    "primer3_identity",
    "both_primers",
    "is_chimera",
    "a_edits",
    "b_edits",
    "polyt_t",
    "orientation",
    "stage1_orientation",
    "sequence_length",
]


@dataclass(frozen=True)
class PrimerHit:
    start: int  # inclusive, 0-based on oriented read
    end: int  # exclusive
    identity: float
    motif: str


def _identity(a: str, b: str) -> float:
    if not a or len(a) != len(b):
        return 0.0
    return sum(x == y for x, y in zip(a, b)) / len(a)


def find_primer_in_region(
    region: str,
    motif: str,
    region_offset: int,
    min_identity: float,
) -> Optional[PrimerHit]:
    """Best Hamming-identity hit of motif inside region (motif-length windows)."""
    motif = motif.upper()
    region = region.upper()
    m = len(motif)
    if m == 0 or len(region) < m:
        return None
    best: Optional[PrimerHit] = None
    for i in range(0, len(region) - m + 1):
        ident = _identity(region[i : i + m], motif)
        if ident < min_identity:
            continue
        hit = PrimerHit(
            start=region_offset + i,
            end=region_offset + i + m,
            identity=ident,
            motif=motif,
        )
        if best is None or hit.identity > best.identity or (
            hit.identity == best.identity and hit.start < best.start
        ):
            best = hit
    return best


def find_end_primers(
    seq: str,
    primer_5: str = DEFAULT_PRIMER_5,
    primer_3: str = DEFAULT_PRIMER_3,
    search_window_bp: int = 40,
    min_identity: float = 0.80,
) -> tuple[Optional[PrimerHit], Optional[PrimerHit]]:
    """Locate 5' and 3' primers on an orientation-normalized read."""
    if not seq:
        return None, None
    w5 = min(search_window_bp, len(seq))
    hit5 = find_primer_in_region(seq[:w5], primer_5, 0, min_identity)
    w3 = min(search_window_bp, len(seq))
    hit3 = find_primer_in_region(seq[-w3:], primer_3, len(seq) - w3, min_identity)
    return hit5, hit3


def normalize_sequence(seq: str, orientation: str) -> str:
    return revcomp(seq) if orientation == "reverse_complement" else seq


def _primer_rank(hit5: Optional[PrimerHit], hit3: Optional[PrimerHit]) -> tuple[int, float]:
    n = int(hit5 is not None) + int(hit3 is not None)
    ident = (hit5.identity if hit5 else 0.0) + (hit3.identity if hit3 else 0.0)
    return n, ident


def resolve_orientation_and_primers(
    raw_seq: str,
    orientation_hint: str,
    primer_5: str = DEFAULT_PRIMER_5,
    primer_3: str = DEFAULT_PRIMER_3,
    search_window_bp: int = 40,
    min_identity: float = 0.80,
) -> tuple[str, str, Optional[PrimerHit], Optional[PrimerHit]]:
    """Pick oriented sequence + primer hits.

    Prefer stage1 orientation when set; if missing/ambiguous, try both and keep
    the orientation with stronger primer support (both primers wins).
    """
    if not raw_seq:
        return "", orientation_hint or "forward", None, None

    def evaluate(ori: str):
        seq = normalize_sequence(raw_seq, ori)
        hit5, hit3 = find_end_primers(
            seq,
            primer_5=primer_5,
            primer_3=primer_3,
            search_window_bp=search_window_bp,
            min_identity=min_identity,
        )
        return ori, seq, hit5, hit3

    if orientation_hint in ("forward", "reverse_complement"):
        ori, seq, hit5, hit3 = evaluate(orientation_hint)
        if hit5 is not None and hit3 is not None:
            return seq, ori, hit5, hit3
        other = "reverse_complement" if orientation_hint == "forward" else "forward"
        ori2, seq2, hit5b, hit3b = evaluate(other)
        if _primer_rank(hit5b, hit3b) > _primer_rank(hit5, hit3):
            return seq2, ori2, hit5b, hit3b
        return seq, ori, hit5, hit3

    fwd = evaluate("forward")
    rc = evaluate("reverse_complement")
    best = max(
        (fwd, rc),
        key=lambda item: (_primer_rank(item[2], item[3]), item[0] == "forward"),
    )
    return best[1], best[0], best[2], best[3]


def primer_to_linker_gap(cassette_start: int, hit5: Optional[PrimerHit]) -> int:
    """Bases between 5' primer end and cassette/linker start; >=0."""
    if hit5 is None:
        return max(0, cassette_start)
    return max(0, cassette_start - hit5.end)


def classify_after_primers(
    row: dict,
    hit5: Optional[PrimerHit],
    hit3: Optional[PrimerHit],
    chimera_prefix_bp: int,
) -> tuple[str, int, int]:
    """Category + independent chimera flag given primer hits.

    Returns: (category, primer_to_linker_gap_or_cassette_start, is_chimera).

    - full_length: both end primers present (regardless of cassette position)
    - is_chimera: structure_pass AND cassette_start > threshold (independent of
      primers; a full_length read can also be chimera)
    - category among structure_pass residuals: ``chimera`` if is_chimera and not
      full_length; ``not_both_primers`` if neither; full_length keeps that label
      even when is_chimera=1
    """
    try:
        cassette_start = int(row.get("cassette_start", "0") or 0) if row.get("cassette_start", "") != "" else -1
    except ValueError:
        cassette_start = -1

    both_primers = hit5 is not None and hit3 is not None
    gap = (
        primer_to_linker_gap(max(cassette_start, 0), hit5)
        if cassette_start >= 0
        else -1
    )

    reason = row.get("reason", "")
    structure = row.get("structure_status", "")
    structure_pass = structure == "pass"
    is_chimera = int(structure_pass and cassette_start > chimera_prefix_bp)

    if both_primers:
        return "full_length", gap, is_chimera

    if reason == "no_valid_linker_pair" or not structure:
        return "no_linker", -1, 0
    if structure == "ambiguous":
        return "orientation_ambiguous", -1, 0
    if not structure_pass:
        return "linker_not_full_length", -1, 0

    if is_chimera:
        return "chimera", cassette_start, 1
    return "not_both_primers", cassette_start if cassette_start >= 0 else -1, 0


def classify_row(
    row: dict,
    raw_seq: str,
    chimera_prefix_bp: int,
    primer_5: str = DEFAULT_PRIMER_5,
    primer_3: str = DEFAULT_PRIMER_3,
    search_window_bp: int = 40,
    min_identity: float = 0.80,
    *,
    reuse_stage1_primers: bool = True,
) -> tuple[str, Optional[PrimerHit], Optional[PrimerHit], int, str, str, int]:
    """Classify one read.

    Returns: category, hit5, hit3, gap, oriented_seq, orientation_used, is_chimera.
    ``raw_seq`` is the FASTQ sequence before orientation normalization.

    When ``reuse_stage1_primers`` and stage1 columns ``has_illumina``/``has_ispcr``
    are present, skip end-window primer re-search (Stage1 already used indel-aware
    Levenshtein). Orientation for export still follows stage1 ``orientation``.
    """
    orientation_hint = row.get("orientation", "") or ""

    if reuse_stage1_primers and "has_illumina" in row and row.get("has_illumina", "") != "":
        has5 = str(row.get("has_illumina", "0")).strip() in ("1", "true", "True")
        has3 = str(row.get("has_ispcr", "0")).strip() in ("1", "true", "True")
        hit5 = hit3 = None
        if has5:
            try:
                s = int(row["primer5_start"]) if row.get("primer5_start", "") != "" else 0
                e = int(row["primer5_end"]) if row.get("primer5_end", "") != "" else len(primer_5)
            except ValueError:
                s, e = 0, len(primer_5)
            hit5 = PrimerHit(start=s, end=e, identity=1.0, motif=primer_5)
        if has3:
            try:
                s = int(row["primer3_start"]) if row.get("primer3_start", "") != "" else 0
                e = int(row["primer3_end"]) if row.get("primer3_end", "") != "" else len(primer_3)
            except ValueError:
                s, e = 0, len(primer_3)
            hit3 = PrimerHit(start=s, end=e, identity=1.0, motif=primer_3)
        ori = orientation_hint if orientation_hint in ("forward", "reverse_complement") else "forward"
        seq = normalize_sequence(raw_seq, ori) if raw_seq else ""
        category, gap, is_chimera = classify_after_primers(row, hit5, hit3, chimera_prefix_bp)
        return category, hit5, hit3, gap, seq, ori, is_chimera

    seq, ori, hit5, hit3 = resolve_orientation_and_primers(
        raw_seq,
        orientation_hint,
        primer_5=primer_5,
        primer_3=primer_3,
        search_window_bp=search_window_bp,
        min_identity=min_identity,
    )
    category, gap, is_chimera = classify_after_primers(row, hit5, hit3, chimera_prefix_bp)
    return category, hit5, hit3, gap, seq, ori, is_chimera


def main() -> None:
    parser = argparse.ArgumentParser(description="Full-length and chimera QC from stage-1")
    parser.add_argument("--stage1", required=True)
    parser.add_argument("--fastq", required=True)
    parser.add_argument("--output-prefix", required=True)
    parser.add_argument(
        "--chimera-prefix-bp",
        type=int,
        default=50,
        help=(
            "Chimera if structure_pass and cassette_start exceeds this (bp); "
            "independent of primer presence (default 50)"
        ),
    )
    parser.add_argument("--primer-5", default=DEFAULT_PRIMER_5)
    parser.add_argument("--primer-3", default=DEFAULT_PRIMER_3)
    parser.add_argument("--primer-search-window-bp", type=int, default=40)
    parser.add_argument("--primer-min-identity", type=float, default=0.80)
    parser.add_argument(
        "--ram-index-fastq",
        action="store_true",
        help="LEGACY: load entire FASTQ into RAM (will OOM on large inputs)",
    )
    parser.add_argument(
        "--no-reuse-stage1-primers",
        action="store_true",
        help="Force re-search primers even when stage1 has has_illumina/has_ispcr columns",
    )
    args = parser.parse_args()

    counts: Counter[str] = Counter()
    structure_pass = 0
    full_length_path = args.output_prefix + ".full_length.fq.gz"
    qc_tsv = args.output_prefix + ".structure_qc.tsv"
    qc_partial = qc_tsv + ".partial"
    fl_partial = full_length_path + ".partial"

    sequences: dict[str, tuple[str, str]] | None = None
    if args.ram_index_fastq:
        sequences = fastq_by_id(args.fastq)

    fq_iter = None if sequences is not None else iter_fastq(args.fastq)

    with open_text(args.stage1) as stage_handle, open(
        qc_partial, "w", newline="", encoding="utf-8"
    ) as qc_handle, gzip.open(fl_partial, "wt") as out_handle:
        reader = csv.DictReader(stage_handle, delimiter="\t")
        writer = csv.DictWriter(qc_handle, fieldnames=QC_FIELDNAMES, delimiter="\t")
        writer.writeheader()
        for row in reader:
            read_id = row["read_id"]
            counts["reads"] += 1
            if row.get("structure_status") == "pass":
                structure_pass += 1

            raw_seq = ""
            raw_q = ""
            if sequences is not None:
                raw_seq, raw_q = sequences.get(read_id, ("", ""))
            else:
                assert fq_iter is not None
                try:
                    fq_id, raw_seq, raw_q = next(fq_iter)
                except StopIteration:
                    raise SystemExit(
                        f"fastq ended before stage1 finished (missing {read_id})"
                    ) from None
                if fq_id != read_id:
                    raise SystemExit(
                        f"stage1/fastq order mismatch: stage1={read_id} fastq={fq_id}"
                    )

            category, hit5, hit3, gap, seq, ori, is_chimera = classify_row(
                row,
                raw_seq,
                args.chimera_prefix_bp,
                primer_5=args.primer_5,
                primer_3=args.primer_3,
                search_window_bp=args.primer_search_window_bp,
                min_identity=args.primer_min_identity,
                reuse_stage1_primers=not args.no_reuse_stage1_primers,
            )
            counts[category] += 1
            both_primers = int(hit5 is not None and hit3 is not None)
            counts["both_primers"] += both_primers
            counts["is_chimera"] += is_chimera
            if both_primers and is_chimera:
                counts["full_length_and_chimera"] += 1
            writer.writerow(
                {
                    "read_id": read_id,
                    "category": category,
                    "structure_status": row.get("structure_status", ""),
                    "reason": row.get("reason", ""),
                    "cassette_start": row.get("cassette_start", ""),
                    "primer_to_linker_gap": gap if gap >= 0 else "",
                    "primer5_start": hit5.start if hit5 else "",
                    "primer5_end": hit5.end if hit5 else "",
                    "primer5_identity": round(hit5.identity, 4) if hit5 else "",
                    "primer3_start": hit3.start if hit3 else "",
                    "primer3_end": hit3.end if hit3 else "",
                    "primer3_identity": round(hit3.identity, 4) if hit3 else "",
                    "both_primers": both_primers,
                    "is_chimera": is_chimera,
                    "a_edits": row.get("a_edits", ""),
                    "b_edits": row.get("b_edits", ""),
                    "polyt_t": row.get("polyt_t", ""),
                    "orientation": ori,
                    "stage1_orientation": row.get("orientation", ""),
                    "sequence_length": len(seq),
                }
            )
            if category == "full_length" and seq and raw_q:
                out_handle.write(f"@{read_id}\n{seq}\n+\n")
                out_q = raw_q[::-1] if ori == "reverse_complement" else raw_q
                out_handle.write(out_q + "\n")

    os.replace(qc_partial, qc_tsv)
    os.replace(fl_partial, full_length_path)

    reads = counts["reads"] or 1
    sp = structure_pass or 1
    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "scope": "full_length_and_chimera_qc",
        "definition": {
            "full_length": "both end primers present (ignores structure_pass)",
            "chimera": (
                "structure_pass AND cassette_start > chimera_prefix_bp; "
                "independent of primer presence"
            ),
            "not_both_primers": (
                "structure_pass residual: not both primers AND not chimera "
                "(not a peer class for pie charts)"
            ),
            "primer_5": args.primer_5,
            "primer_3": args.primer_3,
            "note": (
                "full_length and chimera are independent flags; a read can be "
                "both. Do not sum category counts into one 100% pie of peers."
            ),
        },
        "inputs": {"stage1": args.stage1, "fastq": args.fastq},
        "outputs": {"structure_qc_tsv": qc_tsv, "full_length_fastq": full_length_path},
        "parameters": {
            "chimera_prefix_bp": args.chimera_prefix_bp,
            "primer_search_window_bp": args.primer_search_window_bp,
            "primer_min_identity": args.primer_min_identity,
            "stream_mode": "ram_index" if args.ram_index_fastq else "stage1_fastq_lockstep",
            "reuse_stage1_primers": not args.no_reuse_stage1_primers,
        },
        "counts": dict(counts),
        "rates": {
            "full_length_over_all": round(counts["full_length"] / reads, 6),
            "full_length_over_structure_pass": round(counts["full_length"] / sp, 6),
            "chimera_flag_over_all": round(counts["is_chimera"] / reads, 6),
            "chimera_flag_over_structure_pass": round(counts["is_chimera"] / sp, 6),
            "full_length_and_chimera_over_structure_pass": round(
                counts["full_length_and_chimera"] / sp, 6
            ),
            "category_chimera_over_structure_pass": round(
                counts["chimera"] / sp, 6
            ),
            "not_both_primers_over_all": round(counts["not_both_primers"] / reads, 6),
            "no_linker_over_all": round(counts["no_linker"] / reads, 6),
        },
    }
    summary_path = args.output_prefix + ".structure_qc.summary.json"
    with open(summary_path, "w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
