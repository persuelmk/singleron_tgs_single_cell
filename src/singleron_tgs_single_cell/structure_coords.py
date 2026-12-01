"""Offsets after linker-B end on the Illumina->polyT working strand.

Layout: CB3 - spacer(0 or 1) - UMI - polyT - cDNA
"""
from __future__ import annotations

DEFAULT_SPACER_LEN = 1


def _resolve_spacer_len(row: dict, spacer_len: int | None) -> int:
    if spacer_len is not None:
        return int(spacer_len)
    if "spacer" in row and row["spacer"] is not None:
        return len(str(row["spacer"]))
    return DEFAULT_SPACER_LEN


def offsets_after_b_end(
    row: dict,
    *,
    spacer_len: int | None = None,
    polyt_window: int = 0,
) -> tuple[int, int, int, int] | None:
    """Return (umi_start, umi_end, polyt_start, cdna_kmer_start) relative to b_end."""
    cb3 = row.get("cb3") or ""
    umi = row.get("umi") or ""
    cb = len(cb3)
    umi_len = len(umi)
    if cb == 0 or umi_len == 0:
        return None
    sp = _resolve_spacer_len(row, spacer_len)
    umi_start = cb + sp
    umi_end = umi_start + umi_len
    polyt_start = umi_end
    cdna_kmer_start = polyt_start + max(0, int(polyt_window))
    return umi_start, umi_end, polyt_start, cdna_kmer_start


def polyt_start_abs(row: dict, *, spacer_len: int | None = None) -> int | None:
    try:
        b_end = int(row["b_end"])
    except (KeyError, TypeError, ValueError):
        return None
    off = offsets_after_b_end(row, spacer_len=spacer_len)
    if off is None:
        return None
    return b_end + off[2]


def slice_umi_quality(
    quality: str,
    row: dict,
    *,
    spacer_len: int | None = None,
) -> str | None:
    try:
        b_end = int(row["b_end"])
    except (KeyError, TypeError, ValueError):
        return None
    off = offsets_after_b_end(row, spacer_len=spacer_len)
    if off is None:
        return None
    umi_start, umi_end, _, _ = off
    umi_len = umi_end - umi_start
    uy = quality[b_end + umi_start : b_end + umi_end]
    return uy if len(uy) == umi_len else None
