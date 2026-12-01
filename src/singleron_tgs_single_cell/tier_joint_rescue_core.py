#!/usr/bin/env python3
"""Shared joint rescue loop for tier2 (filtered) and tier3 (raw whitelist)."""
from __future__ import annotations

from collections import Counter

from .barcode_format import parse_cr
from .structure_coords import offsets_after_b_end
from .tier2_shared import candidates_indexed, evidence, kmers, lev, rc

# Re-export for callers that imported parse_cr from this module.
__all__ = ["parse_cr", "best_record_for_cell", "joint_rescue_rows"]


def best_record_for_cell(records: list[dict]) -> dict:
    return max(
        records,
        key=lambda item: (
            item["containment"],
            item["shared_kmers"],
            -item["umi_ed"],
            -item["barcode_ed_total"],
        ),
    )


def joint_rescue_rows(
    rows: list[dict],
    seg_index,
    pos: dict[str, tuple[str, int, int]],
    seqs: dict[str, str],
    ngs_by_read: dict,
    *,
    rescued_status: str,
    ambiguous_status: str = "ambiguous_multi_cell",
    min_containment: float = 0.60,
    max_segment_ed: int = 2,
    max_umi_ed: int = 3,
    min_cell_margin: float = 0.05,
    kmer_size: int = 11,
    filtered_cells: set[str] | None = None,
    log_prefix: str = "joint",
    cb_len: int | None = None,
    polyt_window: int = 18,
) -> tuple[list[dict], Counter[str], int]:
    results: list[dict] = []
    counts: Counter[str] = Counter()
    total_passing_records = 0

    for idx, row in enumerate(rows, 1):
        rid = row["read_id"]
        tumi = row.get("umi", "").upper()
        cbs = tuple(row[f"cb{i}"] for i in (1, 2, 3))
        row_cb_len = cb_len or (len(cbs[0]) if cbs[0] else None)
        ds = tuple(int(row[f"d{i}"]) for i in (1, 2, 3))
        cells_hit, bad = candidates_indexed(seg_index, cbs, ds, max_segment_ed)
        good = [i for i in range(3) if i != bad]
        chrom, start, end = pos.get(rid, ("", -1, -1))
        base = {
            "read_id": rid,
            "failed_segment": f"CB{bad + 1}" if bad >= 0 else "",
            "tgs_umi": tumi,
            "candidate_cells": len(cells_hit),
            "tgs_region": f"{chrom}:{start + 1}-{end}" if chrom else "",
            "passing_ngs_records": 0,
        }

        if not cells_hit or bad < 0 or not chrom or start < 0 or end <= start or rid not in seqs:
            status = "missing_input"
            results.append({**base, "status": status, "rescued_cell": "", "rescued_segment": ""})
            counts[status] += 1
            continue

        seq = rc(seqs[rid]) if row["orientation"] == "reverse_complement" else seqs[rid]
        off = offsets_after_b_end(row, polyt_window=polyt_window)
        if off is None:
            results.append({**base, "status": "missing_input", "rescued_cell": "", "rescued_segment": ""})
            counts["missing_input"] += 1
            continue
        cdna = seq[int(row["b_end"]) + off[3] :]
        tk = kmers(cdna, kmer_size)
        passing_by_cell: dict[str, list[dict]] = {}

        for qname, r2, cb, cr, ur in ngs_by_read.get(rid, ()):
            if cb not in cells_hit or len(r2) < kmer_size:
                continue
            cr_parts = parse_cr(cr, cb_len=row_cb_len)
            if cr_parts is None:
                continue
            barcode_eds = [lev(cbs[i], cr_parts[i], max_segment_ed) for i in good]
            if not all(ed <= max_segment_ed for ed in barcode_eds):
                continue
            umi_ed = lev(tumi, ur.upper(), max_umi_ed)
            if umi_ed > max_umi_ed:
                continue
            ev = evidence(r2, tk, kmer_size)
            containment = ev[0]
            if containment <= min_containment:
                continue
            passing_by_cell.setdefault(cb, []).append(
                {
                    "ngs_read_id": qname,
                    "cell": cb,
                    "containment": containment,
                    "shared_kmers": ev[1],
                    "umi_ed": umi_ed,
                    "barcode_ed_total": sum(barcode_eds),
                    "cr": cr,
                    "ur": ur.upper(),
                }
            )

        passing_records = sum(len(v) for v in passing_by_cell.values())
        total_passing_records += passing_records
        base["passing_ngs_records"] = passing_records

        if not passing_by_cell:
            results.append(
                {
                    **base,
                    "status": "no_passing_joint_record",
                    "rescued_cell": "",
                    "rescued_segment": "",
                    "cells_with_joint_evidence": 0,
                }
            )
            counts["no_passing_joint_record"] += 1
            continue

        cell_best = {cell: best_record_for_cell(recs) for cell, recs in passing_by_cell.items()}
        ranked = sorted(
            cell_best.items(),
            key=lambda item: (
                item[1]["containment"],
                item[1]["shared_kmers"],
                -item[1]["umi_ed"],
                -item[1]["barcode_ed_total"],
            ),
            reverse=True,
        )
        best_cell, best = ranked[0]
        second_cont = ranked[1][1]["containment"] if len(ranked) > 1 else 0.0
        margin = best["containment"] - second_cont

        if len(ranked) == 1 or margin > min_cell_margin:
            status = rescued_status
            rescued_cell = best_cell
            rescued_segment = best_cell.split("_")[bad]
        else:
            status = ambiguous_status
            rescued_cell = ""
            rescued_segment = ""

        extra = {}
        if filtered_cells is not None and rescued_cell:
            extra["assigned_cell_in_filtered"] = rescued_cell in filtered_cells

        results.append(
            {
                **base,
                **extra,
                "status": status,
                "rescued_cell": rescued_cell,
                "assigned_cell": rescued_cell,
                "rescued_segment": rescued_segment,
                "cells_with_joint_evidence": len(passing_by_cell),
                "best_cell": best_cell,
                "best_ngs_read": best["ngs_read_id"],
                "best_containment": round(best["containment"], 6),
                "second_cell_containment": round(second_cont, 6),
                "cell_margin": round(margin, 6),
                "best_umi_ed": best["umi_ed"],
                "best_barcode_ed_total": best["barcode_ed_total"],
                "best_ngs_ur": best["ur"],
                "best_ngs_cr": best["cr"],
            }
        )
        counts[status] += 1
        if idx % 500 == 0:
            print(f"[{log_prefix}] processed {idx}/{len(rows)} reads", flush=True)

    return results, counts, total_passing_records
