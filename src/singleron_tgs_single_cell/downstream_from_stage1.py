"""Shared stage1→downstream helpers (trim, CY/UY tags, primer presence).

Used by standalone trim/merge steps and by stage1 single-pass side products.
"""
from __future__ import annotations

from collections import Counter
from typing import Any

from .cdna_orient import DEFAULT_PRIMER_3, DEFAULT_PRIMER_5
from .primer_presence_stats import find_motif_either_orientation
from .structure_coords import polyt_start_abs as polyt_start
from .structure_coords import slice_umi_quality

RC = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq: str) -> str:
    return seq.translate(RC)[::-1]


def oriented_quality(quality: str, orientation: str) -> str:
    if orientation == "reverse_complement":
        return quality[::-1]
    return quality


def normalize_seq_qual(seq: str, quality: str, orientation: str) -> tuple[str, str]:
    if orientation == "reverse_complement":
        return revcomp(seq), quality[::-1]
    return seq, quality


def slice_cy(quality: str, row: dict, cb_len: int) -> tuple[str, str, str] | None:
    try:
        a_start = int(row["a_start"])
        a_end = int(row["a_end"])
        b_start = int(row["b_start"])
        b_end = int(row["b_end"])
    except (KeyError, TypeError, ValueError):
        return None
    cy1 = quality[a_start - cb_len : a_start]
    cy2 = quality[a_end:b_start]
    cy3 = quality[b_end : b_end + cb_len]
    if len(cy1) != cb_len or len(cy2) != cb_len or len(cy3) != cb_len:
        return None
    return cy1, cy2, cy3


def clip_3prime_ispcr(
    seq: str,
    qual: str,
    primer: str,
    *,
    max_edits: int = 3,
    end_window: int = 150,
    known_start: int | None = None,
    known_edits: int | None = None,
) -> tuple[str, str, bool, int]:
    """Clip 3' ISPCR from ``seq``.

    If ``known_start`` is set (absolute index on the oriented full read, already
    adjusted by the caller to the current ``seq`` coordinate), skip re-search.
    """
    from .cdna_orient import _best_hit_in_region

    if known_start is not None and known_start >= 0:
        if known_start >= len(seq):
            return seq, qual, False, -1 if known_edits is None else int(known_edits)
        edits = -1 if known_edits is None else int(known_edits)
        return seq[:known_start], qual[:known_start], True, edits

    primer = (primer or "").upper()
    if not primer or not seq:
        return seq, qual, False, -1
    n = len(seq)
    w = min(n, max(end_window, len(primer) + 8))
    start0, end0 = n - w, n
    best = None
    for motif in (primer, revcomp(primer)):
        hit = _best_hit_in_region(motif, seq.upper(), start0, end0, max_edits)
        if hit is None:
            continue
        if best is None or hit.edits < best.edits or (
            hit.edits == best.edits and hit.start > best.start
        ):
            best = hit
    if best is None:
        return seq, qual, False, -1
    return seq[: best.start], qual[: best.start], True, best.edits


def primer_presence_flags(
    seq: str,
    *,
    primer_5: str = DEFAULT_PRIMER_5,
    primer_3: str = DEFAULT_PRIMER_3,
    max_edits: int = 3,
    end_window: int = 150,
) -> tuple[bool, bool]:
    hit5 = find_motif_either_orientation(
        seq, primer_5, max_edits=max_edits, end_window=end_window
    )
    hit3 = find_motif_either_orientation(
        seq, primer_3, max_edits=max_edits, end_window=end_window
    )
    return hit5 is not None, hit3 is not None


def update_primer_counts(
    counts: Counter[str],
    *,
    has_illumina: bool,
    has_ispcr: bool,
    structure_status: str,
) -> None:
    counts["input_reads"] += 1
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
    if structure_status == "pass":
        counts["structure_pass"] += 1
        if has_ispcr:
            counts["structure_pass_has_ispcr"] += 1
        if has_illumina:
            counts["structure_pass_has_illumina"] += 1
        if has_illumina and has_ispcr:
            counts["structure_pass_has_both"] += 1


def barcode_tag_from_stage_row(
    row: dict[str, Any],
    quality: str | None,
    *,
    tier2: dict[str, dict[str, str]] | None = None,
    tier3: dict[str, dict[str, str]] | None = None,
    promote_raw_rescue: bool = False,
) -> tuple[dict[str, str], Counter[str]]:
    """Build one barcode_tags row (merge step logic) + count deltas."""
    counts: Counter[str] = Counter()
    counts["reads"] = 1
    read_id = str(row.get("read_id", ""))
    cb1, cb2, cb3 = row.get("cb1", ""), row.get("cb2", ""), row.get("cb3", "")
    empty = {
        "read_id": read_id,
        "CR": "",
        "CY": "",
        "UY": "",
        "CB": "",
        "CB_confidence": "",
        "tier": str(row.get("tier", "")),
        "correction_source": "unresolved",
        "raw_candidate_cell": "",
        "raw_candidate_status": "",
    }
    if not (cb1 and cb2 and cb3):
        counts["no_raw_barcode"] = 1
        return empty, counts
    if quality is None:
        counts["missing_fastq"] = 1
        return empty, counts

    cb_len = len(cb1)
    oriented = oriented_quality(quality, row.get("orientation", ""))
    cy = slice_cy(oriented, row, cb_len)
    uy = slice_umi_quality(oriented, row) or ""
    cr = f"{cb1}_{cb2}_{cb3}"
    cy_tag = ""
    if cy is None:
        counts["cy_slice_fail"] = 1
    else:
        cy_tag = f"{cy[0]}_{cy[1]}_{cy[2]}"
        counts["with_cr_cy"] = 1

    tier = row.get("tier", "")
    cb = ""
    cb_confidence = ""
    source = "unresolved"
    raw_candidate_cell = ""
    raw_candidate_status = ""
    tier2 = tier2 or {}
    tier3 = tier3 or {}

    if tier == "tier1" and row.get("reason") == "unique_best" and row.get("best_cell"):
        cb = row["best_cell"]
        cb_confidence = "high"
        source = "tier1_unique"
        counts["tier1_unique"] = 1
    elif tier == "tier2" and read_id in tier2:
        cb = tier2[read_id]["CB"]
        cb_confidence = tier2[read_id].get("confidence", "") or "high"
        source = f"tier2_{cb_confidence}"
        counts[source] = 1
    elif tier == "tier2" and read_id in tier3:
        raw_candidate_cell = tier3[read_id]["CB"]
        raw_candidate_status = tier3[read_id]["status"]
        counts["raw_candidate_only"] = 1
        if promote_raw_rescue:
            cb = raw_candidate_cell
            source = "tier3_raw_rescue_promoted"
            counts["raw_rescue_promoted"] = 1
        else:
            source = "raw_candidate_only"
    elif tier == "tier1" and row.get("best_cell"):
        counts["tier1_ambiguous"] = 1
    elif tier == "tier2":
        counts["tier2_unresolved"] = 1

    if cb:
        counts["with_cb"] = 1
    return {
        "read_id": read_id,
        "CR": cr,
        "CY": cy_tag,
        "UY": uy,
        "CB": cb,
        "CB_confidence": cb_confidence,
        "tier": str(tier),
        "correction_source": source,
        "raw_candidate_cell": raw_candidate_cell,
        "raw_candidate_status": raw_candidate_status,
    }, counts


def trim_one_read(
    row: dict[str, Any],
    seq: str,
    quality: str,
    *,
    cdna_orientation: str = "polya_sense",
    min_trimmed_length: int = 50,
    primer_3: str = DEFAULT_PRIMER_3,
    primer_3_max_edits: int = 3,
    primer_3_end_window: int = 150,
    ispcr_start_on_oriented: int | None = None,
    ispcr_edits_hint: int | None = None,
) -> tuple[dict[str, Any], tuple[str, str] | None, Counter[str]]:
    """Return (trim_tsv_row, optional (seq,qual) for FASTQ, counts).

    ``ispcr_start_on_oriented`` is the ISPCR start on the oriented full read
    (same coordinate system as polyT / cassette). When set, 3' clip skips
    a second end-window search.
    """
    counts: Counter[str] = Counter()
    counts["reads"] = 1
    read_id = str(row.get("read_id", ""))
    if row.get("structure_status") != "pass":
        counts["skipped_not_structure_pass"] = 1
        return {"read_id": read_id, "status": "skipped_not_structure_pass"}, None, counts
    start = polyt_start(row)
    if start is None:
        counts["missing_coords"] = 1
        return {"read_id": read_id, "status": "missing_coords"}, None, counts

    work_seq, work_qual = normalize_seq_qual(seq, quality, row.get("orientation", ""))
    trimmed_seq = work_seq[start:]
    trimmed_qual = work_qual[start:]
    clipped = False
    ispcr_edits = -1
    if primer_3:
        known_rel: int | None = None
        if ispcr_start_on_oriented is not None and ispcr_start_on_oriented >= start:
            known_rel = ispcr_start_on_oriented - start
        trimmed_seq, trimmed_qual, clipped, ispcr_edits = clip_3prime_ispcr(
            trimmed_seq,
            trimmed_qual,
            primer_3,
            max_edits=primer_3_max_edits,
            end_window=primer_3_end_window,
            known_start=known_rel,
            known_edits=ispcr_edits_hint,
        )
        if clipped:
            counts["ispcr_3prime_clipped"] = 1
        else:
            counts["ispcr_3prime_not_found"] = 1
    if len(trimmed_seq) < min_trimmed_length:
        counts["too_short"] = 1
        return (
            {
                "read_id": read_id,
                "status": "too_short",
                "polyt_start": start,
                "trimmed_length": len(trimmed_seq),
                "ispcr_clipped": int(clipped),
                "ispcr_edits": ispcr_edits,
                "cdna_orientation": cdna_orientation,
            },
            None,
            counts,
        )
    if cdna_orientation == "polya_sense":
        trimmed_seq = revcomp(trimmed_seq)
        trimmed_qual = trimmed_qual[::-1]
        counts["emitted_polya_sense"] = 1
    else:
        counts["emitted_polyt_5prime"] = 1
    counts["trimmed"] = 1
    return (
        {
            "read_id": read_id,
            "status": "trimmed",
            "polyt_start": start,
            "trimmed_length": len(trimmed_seq),
            "ispcr_clipped": int(clipped),
            "ispcr_edits": ispcr_edits,
            "cdna_orientation": cdna_orientation,
        },
        (trimmed_seq, trimmed_qual),
        counts,
    )


BARCODE_TAG_FIELDS = [
    "read_id",
    "CR",
    "CY",
    "UY",
    "CB",
    "CB_confidence",
    "tier",
    "correction_source",
    "raw_candidate_cell",
    "raw_candidate_status",
]

TRIM_TSV_FIELDS = [
    "read_id",
    "status",
    "polyt_start",
    "trimmed_length",
    "ispcr_clipped",
    "ispcr_edits",
    "cdna_orientation",
]
