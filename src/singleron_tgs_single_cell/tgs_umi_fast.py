#!/usr/bin/env python3
"""Fast UMI mode for already early-tagged, coordinate-sorted BAM.

Designed for large ONT BAMs where disk amplification dominates runtime:

  1) Parallel genomic-region BAM fetch → compact CB+gene buckets + gene_map shards
  2) Parallel sort + directional UMI cluster (CB+gene)
  3) Sparse corrections SQLite: only read_id→UB where UB != UR
  4) Compact gene_map SQLite: read_id→GX/GN/XF
  5) Optional all_tags.tsv (off by default)

No stage1 / barcode_tags re-index, no seen_ids table, no full read_id→UB index.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sqlite3
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import pysam

from .tgs_umi_cluster import (
    _aln_barcode_tags,
    _cb_bucket,
    _sort_bucket,
    assign_gene,
    build_bin_index,
    cluster_umis,
    load_exons_by_chrom,
)

# Compact bucket line: read_id, CB, gene, gene_name, UR
BUCKET_FIELDS = ("read_id", "CB", "gene", "gene_name", "UR")

# Worker-process caches (filled by initializer)
_WORKER_EXONS: dict | None = None
_WORKER_EXON_INDEX: dict[str, dict] = {}


def _write_json(path: Path, obj: dict) -> None:
    tmp = path.with_suffix(path.suffix + ".partial")
    tmp.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")
    os.replace(tmp, path)


def _init_worker(gtf_path: str) -> None:
    """Load GTF once per worker process (avoids pickling huge exon lists per task)."""
    global _WORKER_EXONS, _WORKER_EXON_INDEX
    _WORKER_EXONS = load_exons_by_chrom(gtf_path)
    _WORKER_EXON_INDEX = {}


def _exon_index_for(chrom: str) -> dict:
    assert _WORKER_EXONS is not None
    idx = _WORKER_EXON_INDEX.get(chrom)
    if idx is None:
        idx = build_bin_index(_WORKER_EXONS.get(chrom, []))
        _WORKER_EXON_INDEX[chrom] = idx
    return idx


def _iter_regions(bam_path: str, region_bp: int) -> list[tuple[str, int, int]]:
    """Tile each reference into [start, end) windows (0-based, half-open)."""
    region_bp = max(1_000_000, int(region_bp))
    regions: list[tuple[str, int, int]] = []
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for i in range(bam.nreferences):
            chrom = bam.get_reference_name(i)
            length = int(bam.lengths[i])
            if length <= 0:
                continue
            start = 0
            while start < length:
                end = min(length, start + region_bp)
                regions.append((chrom, start, end))
                start = end
    return regions


def _region_key(chrom: str, start: int, end: int) -> str:
    return f"{chrom}_{start}_{end}"


def _process_region(args: tuple) -> dict:
    """Worker: fetch one genomic window → bucket shards + gene_map shard."""
    bam_path, chrom, start, end, n_buckets, out_dir, resume_ok = args
    out_dir = Path(out_dir)
    key = _region_key(chrom, start, end)
    done_mark = out_dir / "prep_done" / f"{key}.ok"
    if resume_ok and done_mark.is_file():
        try:
            return json.loads(done_mark.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            pass

    bucket_dir = out_dir / "region_buckets" / key
    if bucket_dir.exists():
        shutil.rmtree(bucket_dir)
    bucket_dir.mkdir(parents=True, exist_ok=True)
    gene_map_path = out_dir / "gene_map_shards" / f"{key}.tsv"
    gene_map_path.parent.mkdir(parents=True, exist_ok=True)

    exon_index = _exon_index_for(chrom)
    handles = [
        open(bucket_dir / f"{i:03d}.tsv", "w", encoding="utf-8", buffering=1024 * 1024)
        for i in range(n_buckets)
    ]
    stats = Counter()
    try:
        with (
            pysam.AlignmentFile(bam_path, "rb") as bam,
            gene_map_path.open("w", encoding="utf-8", buffering=1024 * 1024) as gmap,
        ):
            # fetch overlapping interval; keep only reads whose start is in [start, end)
            for aln in bam.fetch(chrom, start, end):
                if aln.is_secondary or aln.is_supplementary or aln.is_unmapped:
                    continue
                if aln.reference_start < start or aln.reference_start >= end:
                    continue
                stats["primary"] += 1
                tags = _aln_barcode_tags(aln)
                if tags is None:
                    stats["no_ur"] += 1
                    continue
                rid = aln.query_name.split()[0]
                assignment = assign_gene(
                    {
                        "chrom": chrom,
                        "start": aln.reference_start,
                        "end": aln.reference_end,
                        "blocks": aln.get_blocks(),
                        "strand": "-" if aln.is_reverse else "+",
                    },
                    exon_index,
                )
                gene = assignment["gene"] or ""
                gene_name = assignment["gene_name"] or ""
                status = assignment["status"]
                stats[f"gene_{status}"] += 1
                gmap.write(f"{rid}\t{gene}\t{gene_name}\t{status}\n")
                stats["gene_map_rows"] += 1
                cb = tags["CB"]
                ur = tags["UR"]
                if cb and gene:
                    b = _cb_bucket(cb, n_buckets)
                    handles[b].write(f"{rid}\t{cb}\t{gene}\t{gene_name}\t{ur}\n")
                    stats["bucketed"] += 1
                else:
                    stats["not_bucketed"] += 1
    finally:
        for h in handles:
            h.close()

    result = {"region": key, "chrom": chrom, "start": start, "end": end, **dict(stats)}
    done_mark.parent.mkdir(parents=True, exist_ok=True)
    _write_json(done_mark, result)
    return result


def _merge_region_buckets(scratch: Path, n_buckets: int) -> Path:
    """Concatenate per-region bucket shards → final buckets/*.tsv."""
    final = scratch / "buckets"
    if final.exists():
        shutil.rmtree(final)
    final.mkdir(parents=True)
    region_root = scratch / "region_buckets"
    regions = sorted(p.name for p in region_root.iterdir() if p.is_dir()) if region_root.exists() else []
    for i in range(n_buckets):
        out = final / f"{i:03d}.tsv"
        with out.open("w", encoding="utf-8", buffering=1024 * 1024) as w:
            for reg in regions:
                src = region_root / reg / f"{i:03d}.tsv"
                if not src.is_file() or src.stat().st_size == 0:
                    continue
                with src.open("r", encoding="utf-8") as r:
                    shutil.copyfileobj(r, w)
    return final


def _build_gene_map_sqlite(scratch: Path, db_path: Path) -> int:
    if db_path.exists():
        db_path.unlink()
    conn = sqlite3.connect(str(db_path))
    conn.execute("PRAGMA journal_mode=OFF")
    conn.execute("PRAGMA synchronous=OFF")
    conn.execute("CREATE TABLE tags (read_id TEXT PRIMARY KEY, GX TEXT, GN TEXT, XF TEXT)")
    insert_sql = "INSERT OR REPLACE INTO tags VALUES (?, ?, ?, ?)"
    n = 0
    batch: list[tuple[str, str, str, str]] = []
    shard_dir = scratch / "gene_map_shards"
    for shard in sorted(shard_dir.glob("*.tsv")) if shard_dir.exists() else []:
        with shard.open(encoding="utf-8") as handle:
            for line in handle:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 4:
                    continue
                batch.append((parts[0], parts[1], parts[2], parts[3]))
                if len(batch) >= 50_000:
                    conn.executemany(insert_sql, batch)
                    n += len(batch)
                    batch.clear()
    if batch:
        conn.executemany(insert_sql, batch)
        n += len(batch)
    conn.commit()
    conn.close()
    return n


def _cluster_one_bucket(args: tuple) -> dict:
    """Worker: sort one bucket + directional UMI; emit sparse corrections."""
    bucket_path, threshold, corr_out, resume_ok = args
    bucket_path = Path(bucket_path)
    corr_out = Path(corr_out)
    done_mark = corr_out.with_suffix(".ok")
    if resume_ok and done_mark.is_file() and corr_out.is_file():
        try:
            return json.loads(done_mark.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            pass

    stats = Counter()
    if not bucket_path.is_file() or bucket_path.stat().st_size == 0:
        corr_out.write_text("", encoding="utf-8")
        result = {"bucket": bucket_path.name, "clustered": 0, "corrections": 0, "groups": 0}
        _write_json(done_mark, result)
        return result

    sorted_path = _sort_bucket(bucket_path)
    corr_tmp = corr_out.with_suffix(".partial")
    group: list[tuple[str, str, str]] = []
    group_key = None
    n_corr = 0
    n_clust = 0

    def flush(rows: list[tuple[str, str, str]], out) -> None:
        nonlocal n_corr, n_clust
        if not rows:
            return
        urs = [ur for _, ur, _ in rows]
        mapping = cluster_umis(urs, threshold)
        stats["groups"] += 1
        for rid, ur, _gene in rows:
            ub = mapping.get(ur, ur)
            n_clust += 1
            if ub != ur:
                out.write(f"{rid}\t{ub}\n")
                n_corr += 1

    with sorted_path.open(encoding="utf-8") as handle, corr_tmp.open(
        "w", encoding="utf-8"
    ) as out:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            rid, cb, gene, _gn, ur = parts[0], parts[1], parts[2], parts[3], parts[4]
            key = (cb, gene)
            if group_key is None:
                group_key = key
            if key != group_key:
                flush(group, out)
                group = []
                group_key = key
            group.append((rid, ur, gene))
        flush(group, out)
    os.replace(corr_tmp, corr_out)
    result = {
        "bucket": bucket_path.name,
        "clustered": n_clust,
        "corrections": n_corr,
        "groups": int(stats["groups"]),
    }
    _write_json(done_mark, result)
    return result


def _build_corrections_sqlite(corr_dir: Path, db_path: Path) -> int:
    if db_path.exists():
        db_path.unlink()
    conn = sqlite3.connect(str(db_path))
    conn.execute("PRAGMA journal_mode=OFF")
    conn.execute("PRAGMA synchronous=OFF")
    conn.execute("CREATE TABLE tags (read_id TEXT PRIMARY KEY, UB TEXT)")
    insert_sql = "INSERT OR REPLACE INTO tags VALUES (?, ?)"
    n = 0
    batch: list[tuple[str, str]] = []
    for path in sorted(corr_dir.glob("*.tsv")):
        with path.open(encoding="utf-8") as handle:
            for line in handle:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                batch.append((parts[0], parts[1]))
                if len(batch) >= 50_000:
                    conn.executemany(insert_sql, batch)
                    n += len(batch)
                    batch.clear()
    if batch:
        conn.executemany(insert_sql, batch)
        n += len(batch)
    conn.commit()
    conn.close()
    return n


def run_fast(args: argparse.Namespace) -> dict:
    bam_path = str(Path(args.align_bam).resolve())
    scratch = Path(args.tmpdir).resolve()
    scratch.mkdir(parents=True, exist_ok=True)
    out_dir = Path(args.output_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    n_buckets = max(1, int(args.buckets))
    region_workers = max(1, int(args.chrom_workers))
    umi_workers = max(1, int(args.umi_workers))
    region_bp = max(1_000_000, int(args.region_bp))
    resume = bool(args.resume)

    state_path = scratch / "fast_resume.json"
    print(f"[umi-fast] bam={bam_path}", flush=True)
    print(f"[umi-fast] scratch={scratch}", flush=True)
    print(
        f"[umi-fast] region_workers={region_workers} region_bp={region_bp:,} "
        f"umi_workers={umi_workers} buckets={n_buckets}",
        flush=True,
    )

    # ---- Phase 1: prep buckets + gene_map shards ----
    prep_done = scratch / "PREP.DONE"
    if not (resume and prep_done.is_file()):
        regions = _iter_regions(bam_path, region_bp)
        print(f"[umi-fast] prep over {len(regions)} genomic regions", flush=True)
        work = [
            (bam_path, chrom, start, end, n_buckets, str(scratch), resume)
            for chrom, start, end in regions
        ]
        prep_stats = Counter()
        with ProcessPoolExecutor(
            max_workers=region_workers,
            initializer=_init_worker,
            initargs=(args.gtf,),
        ) as pool:
            futs = {pool.submit(_process_region, w): w[1:4] for w in work}
            done = 0
            for fut in as_completed(futs):
                chrom, start, end = futs[fut]
                try:
                    res = fut.result()
                except Exception as exc:  # noqa: BLE001
                    raise SystemExit(
                        f"[umi-fast] region worker failed on {chrom}:{start}-{end}: {exc}"
                    ) from exc
                for k, v in res.items():
                    if k in ("region", "chrom", "start", "end"):
                        continue
                    prep_stats[k] += int(v)
                done += 1
                if done % 20 == 0 or done == len(regions):
                    print(
                        f"[umi-fast] prep regions {done}/{len(regions)} "
                        f"bucketed={prep_stats['bucketed']:,} "
                        f"gene_map={prep_stats['gene_map_rows']:,}",
                        flush=True,
                    )
        print("[umi-fast] merging region buckets ...", flush=True)
        _merge_region_buckets(scratch, n_buckets)
        print("[umi-fast] building gene_map.sqlite ...", flush=True)
        gene_db = out_dir / "gene_map.sqlite"
        n_gene = _build_gene_map_sqlite(scratch, gene_db)
        print(f"[umi-fast] gene_map rows={n_gene:,} -> {gene_db}", flush=True)
        _write_json(
            prep_done,
            {
                "prep_stats": dict(prep_stats),
                "gene_map_rows": n_gene,
                "regions": len(regions),
                "region_bp": region_bp,
            },
        )
        _write_json(state_path, {"phase": "cluster", "prep_stats": dict(prep_stats)})
    else:
        print("[umi-fast] resume: PREP.DONE present, skip region prep", flush=True)
        gene_db = out_dir / "gene_map.sqlite"
        if not gene_db.is_file():
            print("[umi-fast] rebuilding gene_map.sqlite from shards ...", flush=True)
            _build_gene_map_sqlite(scratch, gene_db)

    # ---- Phase 2: parallel bucket cluster ----
    bucket_dir = scratch / "buckets"
    corr_dir = scratch / "corrections"
    corr_dir.mkdir(parents=True, exist_ok=True)
    cluster_jobs = [
        (
            str(bucket_dir / f"{i:03d}.tsv"),
            int(args.umi_threshold),
            str(corr_dir / f"{i:03d}.tsv"),
            resume,
        )
        for i in range(n_buckets)
    ]
    print(f"[umi-fast] clustering {n_buckets} buckets with {umi_workers} workers ...", flush=True)
    cluster_stats = Counter()
    with ProcessPoolExecutor(max_workers=umi_workers) as pool:
        futs = [pool.submit(_cluster_one_bucket, j) for j in cluster_jobs]
        done = 0
        for fut in as_completed(futs):
            res = fut.result()
            cluster_stats["clustered"] += int(res.get("clustered", 0))
            cluster_stats["corrections"] += int(res.get("corrections", 0))
            cluster_stats["groups"] += int(res.get("groups", 0))
            done += 1
            if done % 32 == 0 or done == n_buckets:
                print(
                    f"[umi-fast] cluster buckets {done}/{n_buckets} "
                    f"clustered={cluster_stats['clustered']:,} "
                    f"corrections={cluster_stats['corrections']:,}",
                    flush=True,
                )

    corr_db = out_dir / "ub_corrections.sqlite"
    print("[umi-fast] building ub_corrections.sqlite (UB!=UR only) ...", flush=True)
    n_corr = _build_corrections_sqlite(corr_dir, corr_db)
    print(f"[umi-fast] correction rows={n_corr:,} -> {corr_db}", flush=True)

    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "scope": "umi_fast_directional",
        "inputs": {"align_bam": bam_path, "gtf": args.gtf},
        "outputs": {
            "gene_map": str(out_dir / "gene_map.sqlite"),
            "ub_corrections": str(corr_db),
            "tmpdir": str(scratch),
        },
        "parameters": {
            "umi_threshold": int(args.umi_threshold),
            "buckets": n_buckets,
            "region_workers": region_workers,
            "region_bp": region_bp,
            "umi_workers": umi_workers,
            "grouping": "CB+gene_id",
        },
        "counts": {
            "clustered_reads": int(cluster_stats["clustered"]),
            "ub_corrections": n_corr,
            "umi_groups": int(cluster_stats["groups"]),
        },
    }
    if prep_done.is_file():
        try:
            summary["prep"] = json.loads(prep_done.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            pass
    summary_path = out_dir / "umi_fast.summary.json"
    _write_json(summary_path, summary)
    print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)

    if args.write_all_tags:
        print("[umi-fast] --write-all-tags not implemented in fast path; skip", flush=True)

    _write_json(scratch / "CLUSTER.DONE", summary["counts"])
    return summary


def main() -> None:
    p = argparse.ArgumentParser(description="Fast UMI for early-tagged coordinate-sorted BAM")
    p.add_argument("--align-bam", required=True)
    p.add_argument("--gtf", required=True)
    p.add_argument("--output-dir", required=True, help="Final sqlite/summary on fast disk")
    p.add_argument("--tmpdir", required=True, help="Bucket/sort scratch on fast disk")
    p.add_argument("--umi-threshold", type=int, default=2)
    p.add_argument("--buckets", type=int, default=256)
    p.add_argument(
        "--chrom-workers",
        type=int,
        default=8,
        help="Parallel genomic-region workers for BAM prep (default 8)",
    )
    p.add_argument(
        "--region-bp",
        type=int,
        default=25_000_000,
        help="Genomic tile size for parallel BAM fetch (default 25Mb)",
    )
    p.add_argument("--umi-workers", type=int, default=8)
    p.add_argument("--resume", action="store_true")
    p.add_argument(
        "--write-all-tags",
        action="store_true",
        help="Optional full all_tags.tsv (not written by default in fast mode)",
    )
    args = p.parse_args()
    run_fast(args)


if __name__ == "__main__":
    main()
