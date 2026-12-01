#!/usr/bin/env python3
"""Annotate early-tagged BAM with sparse UB corrections + gene_map (fast UMI).

Input BAM already has CB/CR/CY/UR/UY/XC. This pass:
  - streams in coordinate order (no re-sort)
  - UB = correction[read_id] if present else UR
  - GX/GN/XF from gene_map.sqlite when present
"""
from __future__ import annotations

import argparse
import json
import sqlite3
import subprocess
from collections import Counter
from pathlib import Path

import pysam

from .sqlite_batch import BatchTagLookup


def main() -> None:
    p = argparse.ArgumentParser(description="Fast BAM annotate: UB corrections + GX/GN/XF")
    p.add_argument("--input-bam", required=True)
    p.add_argument("--ub-corrections", required=True, help="sqlite tags(read_id, UB) sparse")
    p.add_argument("--gene-map", required=True, help="sqlite tags(read_id, GX, GN, XF)")
    p.add_argument("--output-bam", required=True)
    p.add_argument("--summary", required=True)
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--lookup-batch-size", type=int, default=8000)
    p.add_argument("--samtools", default="samtools")
    args = p.parse_args()

    out_bam = Path(args.output_bam)
    out_bam.parent.mkdir(parents=True, exist_ok=True)
    counts: Counter[str] = Counter()

    corr_conn = sqlite3.connect(f"file:{args.ub_corrections}?mode=ro", uri=True)
    corr_conn.row_factory = sqlite3.Row
    gene_conn = sqlite3.connect(f"file:{args.gene_map}?mode=ro", uri=True)
    gene_conn.row_factory = sqlite3.Row
    n_corr = int(corr_conn.execute("SELECT COUNT(*) FROM tags").fetchone()[0])
    n_gene = int(gene_conn.execute("SELECT COUNT(*) FROM tags").fetchone()[0])
    counts["correction_rows"] = n_corr
    counts["gene_map_rows"] = n_gene

    corr_lookup = BatchTagLookup(
        corr_conn, columns=("UB",), batch_size=int(args.lookup_batch_size)
    )
    gene_lookup = BatchTagLookup(
        gene_conn, columns=("GX", "GN", "XF"), batch_size=int(args.lookup_batch_size)
    )

    batch_size = max(1, int(args.lookup_batch_size))
    with pysam.AlignmentFile(args.input_bam, "rb") as bam_in, pysam.AlignmentFile(
        str(out_bam), "wb", template=bam_in
    ) as bam_out:
        batch: list = []

        def flush() -> None:
            if not batch:
                return
            rids = [(a.query_name.split()[0] if a.query_name else "") for a in batch]
            uniq = [r for r in dict.fromkeys(rids) if r]
            corr = corr_lookup.lookup_many(uniq)
            genes = gene_lookup.lookup_many(uniq)
            for aln, rid in zip(batch, rids):
                counts["alignments"] += 1
                # default UB = UR already on BAM
                try:
                    ur = (aln.get_tag("UR") or "").strip()
                except KeyError:
                    ur = ""
                if ur:
                    aln.set_tag("UB", ur, value_type="Z")
                    counts["wrote_UB_default"] += 1
                if rid and rid in corr:
                    row = corr[rid]
                    ub = row["UB"] if isinstance(row, sqlite3.Row) else row[1]
                    if ub:
                        aln.set_tag("UB", ub, value_type="Z")
                        counts["wrote_UB_corrected"] += 1
                if rid and rid in genes:
                    grow = genes[rid]
                    if isinstance(grow, sqlite3.Row):
                        gx, gn, xf = grow["GX"], grow["GN"], grow["XF"]
                    else:
                        gx, gn, xf = grow[1], grow[2], grow[3]
                    if gx:
                        aln.set_tag("GX", gx, value_type="Z")
                        counts["wrote_GX"] += 1
                    if gn:
                        aln.set_tag("GN", gn, value_type="Z")
                        counts["wrote_GN"] += 1
                    if xf:
                        aln.set_tag("XF", xf, value_type="Z")
                        counts["wrote_XF"] += 1
                bam_out.write(aln)
            batch.clear()

        for aln in bam_in:
            batch.append(aln)
            if len(batch) >= batch_size:
                flush()
        flush()

    corr_conn.close()
    gene_conn.close()
    print(f"[annotate-fast] indexing {out_bam}", flush=True)
    subprocess.run(
        [args.samtools, "index", "-@", str(args.threads), str(out_bam)], check=True
    )

    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "scope": "bam_annotate_fast_ub_gene",
        "inputs": {
            "input_bam": args.input_bam,
            "ub_corrections": args.ub_corrections,
            "gene_map": args.gene_map,
        },
        "output_bam": str(out_bam),
        "counts": dict(counts),
    }
    Path(args.summary).parent.mkdir(parents=True, exist_ok=True)
    Path(args.summary).write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
