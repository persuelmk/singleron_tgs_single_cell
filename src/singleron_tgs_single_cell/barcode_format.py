"""Parse three-segment cell barcodes without hard-coding 8 bp or 9 bp.

Accepts underscore-separated (``A_B_C``) or compact concatenated forms.
Segment length is taken from ``cb_len`` when given, otherwise inferred from
the token (underscore parts must be equal length; compact length must be
divisible by 3 with segment length ≥ 6).
"""
from __future__ import annotations

MIN_CB_SEGMENT = 6


def normalize_cb_token(raw: str) -> str:
    return (raw or "").strip().split("\t")[0].removesuffix("-1").upper().replace("-", "_")


def parse_triplet_barcode(
    raw: str,
    cb_len: int | None = None,
) -> tuple[str, str, str, str] | None:
    """Return ``(cell_id, cb1, cb2, cb3)`` or None if unparseable."""
    token = normalize_cb_token(raw)
    if not token:
        return None

    if "_" in token:
        parts = token.split("_")
        if len(parts) != 3:
            return None
        lengths = {len(p) for p in parts}
        if len(lengths) != 1:
            return None
        seg = lengths.pop()
        if seg < MIN_CB_SEGMENT:
            return None
        if cb_len is not None and seg != cb_len:
            return None
        return "_".join(parts), parts[0], parts[1], parts[2]

    compact = token.replace("_", "")
    if cb_len is not None:
        if len(compact) != cb_len * 3:
            return None
        parts = [
            compact[0:cb_len],
            compact[cb_len : 2 * cb_len],
            compact[2 * cb_len : 3 * cb_len],
        ]
        return "_".join(parts), parts[0], parts[1], parts[2]

    if len(compact) % 3 != 0:
        return None
    seg = len(compact) // 3
    if seg < MIN_CB_SEGMENT:
        return None
    parts = [compact[0:seg], compact[seg : 2 * seg], compact[2 * seg : 3 * seg]]
    return "_".join(parts), parts[0], parts[1], parts[2]


def parse_cr(cr: str, cb_len: int | None = None) -> tuple[str, str, str] | None:
    """Parse NGS ``CR`` tag into three equal-length segments."""
    parsed = parse_triplet_barcode(cr, cb_len=cb_len)
    if parsed is None:
        return None
    return parsed[1], parsed[2], parsed[3]


def cb_len_from_stage1_row(row: dict) -> int | None:
    """Infer segment length from stage1 cb1/cb2/cb3 columns."""
    lengths = []
    for key in ("cb1", "cb2", "cb3"):
        val = (row.get(key) or "").strip()
        if val:
            lengths.append(len(val))
    if not lengths:
        return None
    if len(set(lengths)) != 1:
        return None
    return lengths[0]
