#!/usr/bin/env python3
"""Layered cell-barcode assignment: CB_high / CB_unique / CB_struct.

Cascade (first hit wins):
  1. CB_high   — same NGS record: barcode + cDNA containment + UMI ED
  2. CB_unique — exactly one cont-passing cell (no UMI hard gate)
  3. CB_struct — multi-cell; see ``struct_mode``:
       - ``cont_margin`` (default): rank by cont + margin; UMI soft-ranks only
       - ``umi_prefer``: among cont cells, prefer those with any UMI ED<=max
         record, then cont+margin (exploratory; ~48% precision on hard subset)

Design notes and calibration: ``docs/LAYERED_CB_ASSIGN.md``.
Empty pool / ambiguous margin → unassigned.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from .tier2_shared import (
    candidates_indexed,
    evidence,
    kmers,
    lev,
    rc,
)
from .tier_joint_rescue_core import parse_cr

Feature = Dict[str, Any]
STRUCT_MODES = ("cont_margin", "umi_prefer")


@dataclass
class LayeredAssignment:
    tier: str  # CB_high | CB_unique | CB_struct | unassigned
    cell: str
    margin: float
    containment: Optional[float]
    umi_ed: Optional[int]
    n_cont_cells: int
    n_barcode_cells: int
    n_feature_records: int
    struct_mode: str = "cont_margin"

    def as_dict(self) -> Dict[str, Any]:
        return asdict(self)


def build_features_for_row(
    row: dict,
    seq: str,
    pool: Sequence[Tuple[str, str, str, str, str]],
    seg_index,
    *,
    max_segment_ed: int = 2,
    kmer_size: int = 11,
    umi_cap: int = 12,
) -> Tuple[List[Feature], Optional[int]]:
    """Barcode-gated NGS features; UMI ED recorded but not filtered."""
    cbs = tuple(row[f"cb{i}"] for i in (1, 2, 3))
    # Empty d* (e.g. tier=none / no_filtered_barcode_candidate) → treat as unmatched.
    ds = []
    for i in (1, 2, 3):
        raw = row.get(f"d{i}", "")
        if raw is None or str(raw).strip() == "":
            ds.append(99)
        else:
            ds.append(int(raw))
    ds = tuple(ds)
    # Need at least two segments within ED for 2/3 rescue.
    if sum(1 for d in ds if d <= max_segment_ed) < 2:
        return [], -1
    cells, bad = candidates_indexed(seg_index, cbs, ds, max_segment_ed)
    if not cells or bad < 0:
        return [], bad
    if not pool:
        return [], bad
    use = rc(seq) if row.get("orientation") == "reverse_complement" else seq
    from .structure_coords import offsets_after_b_end

    off = offsets_after_b_end(row, polyt_window=18)
    if off is None:
        return [], bad
    tk = kmers(use[int(row["b_end"]) + off[3] :], kmer_size)
    good = [i for i in range(3) if i != bad]
    tumi = (row.get("umi") or "").upper()
    feats: List[Feature] = []
    for qname, r2, cb, cr, ur in pool:
        if cb not in cells or len(r2) < kmer_size:
            continue
        parts = parse_cr(cr, cb_len=len(cbs[0]) if cbs[0] else None)
        if parts is None:
            continue
        beds = [lev(cbs[i], parts[i], max_segment_ed) for i in good]
        if not all(ed <= max_segment_ed for ed in beds):
            continue
        cont, shared, *_ = evidence(r2, tk, kmer_size)
        feats.append(
            {
                "cell": cb,
                "containment": cont,
                "shared_kmers": shared,
                "umi_ed": lev(tumi, (ur or "").upper(), umi_cap),
                "barcode_ed_total": sum(beds),
                "ngs_read_id": qname,
            }
        )
    return feats, bad


def _rank_cells(passing: List[Feature], *, rank_umi: bool) -> List[Tuple[str, Feature, Tuple]]:
    cell_best: Dict[str, Tuple[Tuple, Feature]] = {}
    for item in passing:
        cell = item["cell"]
        if rank_umi:
            key = (
                item["containment"],
                item["shared_kmers"],
                -item["umi_ed"],
                -item["barcode_ed_total"],
            )
        else:
            key = (item["containment"], item["shared_kmers"], -item["barcode_ed_total"])
        if cell not in cell_best or key > cell_best[cell][0]:
            cell_best[cell] = (key, item)
    ranked = sorted(cell_best.items(), key=lambda x: x[1][0], reverse=True)
    return [(cell, item, key) for cell, (key, item) in ranked]


def _pack(
    tier: str,
    cell: str,
    margin: float,
    best: Optional[Feature],
    n_cont_cells: int,
    n_barcode_cells: int,
    n_feature_records: int,
    struct_mode: str = "cont_margin",
) -> LayeredAssignment:
    return LayeredAssignment(
        tier=tier,
        cell=cell,
        margin=float(margin),
        containment=None if best is None else float(best["containment"]),
        umi_ed=None if best is None else int(best["umi_ed"]),
        n_cont_cells=n_cont_cells,
        n_barcode_cells=n_barcode_cells,
        n_feature_records=n_feature_records,
        struct_mode=struct_mode,
    )


def _cells_with_umi(
    features: List[Feature], cells: Iterable[str], max_umi_ed: int
) -> set[str]:
    wanted = set(cells)
    return {
        x["cell"]
        for x in features
        if x["cell"] in wanted and x["umi_ed"] <= max_umi_ed
    }


def _assign_multi_cont(
    cont_ranked: List[Tuple[str, Feature, Tuple]],
    features: List[Feature],
    *,
    n_bc: int,
    n_rec: int,
    min_cell_margin: float,
    max_umi_ed: int,
    struct_mode: str,
) -> LayeredAssignment:
    """CB_struct branch for >=2 cont-passing cells."""
    n_cont = len(cont_ranked)
    ranked = cont_ranked
    if struct_mode == "umi_prefer":
        umi_cells = _cells_with_umi(
            features, [c for c, _, _ in cont_ranked], max_umi_ed
        )
        if umi_cells:
            ranked = [row for row in cont_ranked if row[0] in umi_cells]
            if len(ranked) == 1:
                return _pack(
                    "CB_struct",
                    ranked[0][0],
                    ranked[0][1]["containment"],
                    ranked[0][1],
                    n_cont,
                    n_bc,
                    n_rec,
                    struct_mode=struct_mode,
                )
            if len(ranked) == 0:
                ranked = cont_ranked

    if len(ranked) == 1:
        return _pack(
            "CB_struct",
            ranked[0][0],
            ranked[0][1]["containment"],
            ranked[0][1],
            n_cont,
            n_bc,
            n_rec,
            struct_mode=struct_mode,
        )

    second = ranked[1][1]["containment"]
    margin = ranked[0][1]["containment"] - second
    if margin > min_cell_margin:
        return _pack(
            "CB_struct",
            ranked[0][0],
            margin,
            ranked[0][1],
            n_cont,
            n_bc,
            n_rec,
            struct_mode=struct_mode,
        )
    return _pack(
        "unassigned", "", margin, None, n_cont, n_bc, n_rec, struct_mode=struct_mode
    )


def assign_layered(
    features: List[Feature],
    *,
    min_containment: float = 0.50,
    max_umi_ed: int = 3,
    min_cell_margin: float = 0.05,
    struct_mode: str = "cont_margin",
) -> LayeredAssignment:
    """Apply CB_high → CB_unique → CB_struct cascade.

    Parameters
    ----------
    struct_mode:
        ``cont_margin`` (default) or ``umi_prefer`` (see docs/LAYERED_CB_ASSIGN.md).
    """
    if struct_mode not in STRUCT_MODES:
        raise ValueError(f"struct_mode must be one of {STRUCT_MODES}, got {struct_mode!r}")

    n_rec = len(features)
    barcode_cells = {x["cell"] for x in features}
    n_bc = len(barcode_cells)

    # --- CB_high: cont AND UMI on same record ---
    high_pass = [
        x
        for x in features
        if x["containment"] > min_containment and x["umi_ed"] <= max_umi_ed
    ]
    high_ranked = _rank_cells(high_pass, rank_umi=True)
    if high_ranked:
        second = high_ranked[1][1]["containment"] if len(high_ranked) > 1 else 0.0
        margin = high_ranked[0][1]["containment"] - second
        if len(high_ranked) == 1 or margin > min_cell_margin:
            return _pack(
                "CB_high",
                high_ranked[0][0],
                margin,
                high_ranked[0][1],
                len(high_ranked),
                n_bc,
                n_rec,
                struct_mode=struct_mode,
            )

    # cont-passing cells (no UMI gate)
    cont_pass = [x for x in features if x["containment"] > min_containment]
    cont_ranked = _rank_cells(cont_pass, rank_umi=True)
    n_cont = len(cont_ranked)

    if n_cont == 0:
        return _pack("unassigned", "", 0.0, None, 0, n_bc, n_rec, struct_mode=struct_mode)

    # --- CB_unique: exactly one cont-passing cell ---
    if n_cont == 1:
        return _pack(
            "CB_unique",
            cont_ranked[0][0],
            cont_ranked[0][1]["containment"],
            cont_ranked[0][1],
            1,
            n_bc,
            n_rec,
            struct_mode=struct_mode,
        )

    # --- CB_struct ---
    return _assign_multi_cont(
        cont_ranked,
        features,
        n_bc=n_bc,
        n_rec=n_rec,
        min_cell_margin=min_cell_margin,
        max_umi_ed=max_umi_ed,
        struct_mode=struct_mode,
    )


def summarize_assignments(rows: Iterable[LayeredAssignment]) -> Dict[str, Any]:
    c = Counter(r.tier for r in rows)
    return {
        "n": sum(c.values()),
        "by_tier": dict(c),
        "assigned": sum(c[t] for t in ("CB_high", "CB_unique", "CB_struct")),
    }


def _pick_mode_cell(features: List[Feature]) -> Tuple[str, Feature, float, int]:
    """Pick the barcode-compatible cell with the highest NGS record count.

    Ties break by best-record containment, then shared kmers, then lower UMI
    ED, then lexicographic cell ID. Returns cell, representative feature,
    count-margin (top - second), and number of distinct cells.
    """
    counts = Counter(x["cell"] for x in features)
    by_cell: Dict[str, List[Feature]] = {}
    for item in features:
        by_cell.setdefault(item["cell"], []).append(item)

    def sort_key(cell: str) -> Tuple:
        best = max(
            by_cell[cell],
            key=lambda x: (x["containment"], x["shared_kmers"], -x["umi_ed"], -x["barcode_ed_total"]),
        )
        return (
            counts[cell],
            best["containment"],
            best["shared_kmers"],
            -best["umi_ed"],
            -best["barcode_ed_total"],
            cell,
        )

    ranked_cells = sorted(counts.keys(), key=sort_key, reverse=True)
    top = ranked_cells[0]
    second_count = counts[ranked_cells[1]] if len(ranked_cells) > 1 else 0
    best = max(
        by_cell[top],
        key=lambda x: (x["containment"], x["shared_kmers"], -x["umi_ed"], -x["barcode_ed_total"]),
    )
    return top, best, float(counts[top] - second_count), len(ranked_cells)


def assign_confidence(
    features: List[Feature],
    *,
    min_containment: float = 0.50,
    max_umi_ed: int = 3,
    min_cell_margin: float = 0.05,
) -> LayeredAssignment:
    """Assign a filtered-whitelist cell with high / median / low confidence.

    ``high`` requires cDNA and UMI evidence on the same NGS record plus a
    unique cell or sufficient cell margin. ``median`` is used when exactly one
    cell passes the cDNA threshold without a hard UMI requirement. ``low``
    counts barcode-compatible NGS records per cell and picks the mode
    (highest frequency); it is intentionally permissive and must remain
    separately labelled.
    """
    n_rec = len(features)
    n_bc = len({x["cell"] for x in features})
    if not features:
        return _pack("unassigned", "", 0.0, None, 0, 0, 0, struct_mode="confidence")

    high_pass = [
        x for x in features
        if x["containment"] > min_containment and x["umi_ed"] <= max_umi_ed
    ]
    high_ranked = _rank_cells(high_pass, rank_umi=True)
    if high_ranked:
        second = high_ranked[1][1]["containment"] if len(high_ranked) > 1 else 0.0
        margin = high_ranked[0][1]["containment"] - second
        if len(high_ranked) == 1 or margin > min_cell_margin:
            return _pack(
                "high", high_ranked[0][0], margin, high_ranked[0][1],
                len(high_ranked), n_bc, n_rec, struct_mode="confidence",
            )

    cont_ranked = _rank_cells(
        [x for x in features if x["containment"] > min_containment],
        rank_umi=True,
    )
    if len(cont_ranked) == 1:
        return _pack(
            "median", cont_ranked[0][0], cont_ranked[0][1]["containment"],
            cont_ranked[0][1], 1, n_bc, n_rec, struct_mode="confidence",
        )

    # low: among all barcode-compatible NGS features, pick modal CB by count
    cell, best, count_margin, n_mode_cells = _pick_mode_cell(features)
    return _pack(
        "low", cell, count_margin, best, len(cont_ranked),
        n_bc, n_rec, struct_mode="confidence",
    )
