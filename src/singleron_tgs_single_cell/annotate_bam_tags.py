#!/usr/bin/env python3
"""Annotate BAM with CB/CR/CY/UR/UB/UY from a merged tags table.

Memory-conscious: stream tags into SQLite (PRIMARY KEY read_id), then stream BAM
via pysam and look up tags in batches (TEMP-table join) — not one SELECT per read.
"""
from __future__ import annotations

import argparse
import csv
import json
import sqlite3
import subprocess
from collections import Counter
from pathlib import Path

import pysam

from .gzip_io import open_text_auto
from .sqlite_batch import BatchTagLookup

TAG_NAMES = ("CR", "CY", "CB", "UR", "UY", "UB")
OPTIONAL_TAG_COLUMNS = {"XC": "CB_confidence"}
ALL_TAG_KEYS = (*TAG_NAMES, *OPTIONAL_TAG_COLUMNS)
# Compact ub-index path: UB + gene assignment (10x-style GX/GN)
UB_INDEX_TAG_KEYS = ("UB", "GX", "GN", "XF")


def open_text(path: str):
    return open_text_auto(path, "rt")


def load_tags(path: str) -> dict[str, dict[str, str]]:
    """Legacy in-memory loader (OOM on large tag tables). Prefer SQLite path."""
    with open_text(path) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    required = {"read_id", *TAG_NAMES}
    if not rows or not required.issubset(rows[0]):
        raise ValueError(f"tags table must contain columns {sorted(required)}")
    return {
        row["read_id"]: {
            **{key: (row.get(key) or "") for key in TAG_NAMES},
            **{tag: (row.get(column) or "") for tag, column in OPTIONAL_TAG_COLUMNS.items()},
        }
        for row in rows
    }


def build_tags_sqlite(path: str, db_path: Path) -> int:
    """Stream TSV into SQLite; return number of tag rows."""
    if db_path.exists():
        db_path.unlink()
    conn = sqlite3.connect(str(db_path))
    cols = ", ".join(["read_id TEXT PRIMARY KEY"] + [f"{k} TEXT" for k in ALL_TAG_KEYS])
    conn.execute(f"CREATE TABLE tags ({cols})")
    placeholders = ",".join("?" for _ in range(1 + len(ALL_TAG_KEYS)))
    insert_sql = f"INSERT OR REPLACE INTO tags VALUES ({placeholders})"
    n = 0
    batch: list[tuple] = []
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            conn.close()
            raise ValueError(f"empty tags table: {path}")
        required = {"read_id", *TAG_NAMES}
        if not required.issubset(reader.fieldnames):
            conn.close()
            raise ValueError(f"tags table must contain columns {sorted(required)}")
        for row in reader:
            batch.append(
                (
                    row["read_id"],
                    *(row.get(k) or "" for k in TAG_NAMES),
                    *(row.get(OPTIONAL_TAG_COLUMNS[k]) or "" for k in OPTIONAL_TAG_COLUMNS),
                )
            )
            if len(batch) >= 50_000:
                conn.executemany(insert_sql, batch)
                n += len(batch)
                batch.clear()
        if batch:
            conn.executemany(insert_sql, batch)
            n += len(batch)
    conn.commit()
    conn.execute("PRAGMA journal_mode=OFF")
    conn.execute("PRAGMA synchronous=OFF")
    conn.execute("PRAGMA cache_size=-262144")
    conn.close()
    return n


def main() -> None:
    parser = argparse.ArgumentParser(description="Annotate BAM with wf-single-cell style tags")
    parser.add_argument("--input-bam", required=True)
    parser.add_argument(
        "--tags",
        default="",
        help="Full all_tags TSV (CR/CY/CB/UR/UY/UB). Not required with --ub-index.",
    )
    parser.add_argument(
        "--ub-index",
        default="",
        help="Compact SQLite from umi-cluster (UB + GX/GN/XF gene assignment); "
        "input BAM should already carry CB/CR/CY/UR/UY from early tagging.",
    )
    parser.add_argument("--output-bam", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--tmpdir", default="")
    parser.add_argument("--keep-tmpdir", action="store_true")
    parser.add_argument(
        "--lookup-batch-size",
        type=int,
        default=5_000,
        help="SQLite TEMP-table batch size for read_id lookups (default 5000)",
    )
    parser.add_argument(
        "--ram-tags",
        action="store_true",
        help="LEGACY: load all tags into a Python dict (OOM risk on large tables)",
    )
    parser.add_argument(
        "--via-sam",
        action="store_true",
        help="LEGACY: BAM→SAM text→BAM via samtools (slower)",
    )
    args = parser.parse_args()

    ub_only = bool(args.ub_index)
    if ub_only and args.ram_tags:
        raise SystemExit("--ub-index is incompatible with --ram-tags")
    if not ub_only and not args.tags:
        raise SystemExit("provide --tags (full table) or --ub-index (UB-only)")

    out_bam = Path(args.output_bam)
    out_bam.parent.mkdir(parents=True, exist_ok=True)
    scratch = Path(args.tmpdir) if args.tmpdir else out_bam.parent / f".annotate_tmp_{out_bam.stem}"
    scratch.mkdir(parents=True, exist_ok=True)
    db_path = scratch / "tags.sqlite"
    own_scratch_db = False

    counts: Counter[str] = Counter()
    conn: sqlite3.Connection | None = None
    tags: dict[str, dict[str, str]] | None = None
    batch_lookup: BatchTagLookup | None = None
    tag_keys: tuple[str, ...] = ALL_TAG_KEYS

    if ub_only:
        ub_path = Path(args.ub_index)
        if not ub_path.is_file():
            raise SystemExit(f"ub-index not found: {ub_path}")
        counts["tag_lookup"] = "ub_index_sqlite"
        counts["lookup_batch_size"] = int(args.lookup_batch_size)
        conn = sqlite3.connect(f"file:{ub_path}?mode=ro", uri=True)
        conn.row_factory = sqlite3.Row
        # New indexes have UB,GX,GN,XF; older UB-only indexes still work.
        col_rows = conn.execute("PRAGMA table_info(tags)").fetchall()
        present = {r[1] for r in col_rows}
        tag_keys = tuple(k for k in UB_INDEX_TAG_KEYS if k in present)
        if "UB" not in present:
            raise SystemExit(f"ub-index missing UB column: {ub_path}")
        n = int(conn.execute("SELECT COUNT(*) FROM tags").fetchone()[0])
        counts["tag_rows"] = n
        counts["ub_index_tag_keys"] = list(tag_keys)
        batch_lookup = BatchTagLookup(
            conn,
            columns=tag_keys,
            batch_size=int(args.lookup_batch_size),
        )
    elif args.ram_tags:
        tags = load_tags(args.tags)
        counts["tag_rows"] = len(tags)
        counts["tag_lookup"] = "ram_dict"
    else:
        own_scratch_db = True
        n = build_tags_sqlite(args.tags, db_path)
        counts["tag_rows"] = n
        counts["tag_lookup"] = "sqlite_batch"
        counts["lookup_batch_size"] = int(args.lookup_batch_size)
        conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
        conn.row_factory = sqlite3.Row
        batch_lookup = BatchTagLookup(
            conn,
            columns=ALL_TAG_KEYS,
            batch_size=int(args.lookup_batch_size),
        )

    def lookup_one(read_id: str) -> dict[str, str] | None:
        if tags is not None:
            return tags.get(read_id)
        assert batch_lookup is not None
        row = batch_lookup.lookup_one(read_id)
        if row is None:
            return None
        return {k: (row[k] if isinstance(row, sqlite3.Row) else row[1 + i]) for i, k in enumerate(tag_keys)}

    def lookup_many(read_ids: list[str]) -> dict[str, dict[str, str]]:
        if tags is not None:
            return {rid: tags[rid] for rid in read_ids if rid in tags}
        assert batch_lookup is not None
        found = batch_lookup.lookup_many(read_ids)
        out: dict[str, dict[str, str]] = {}
        for rid, row in found.items():
            out[rid] = {
                k: (row[k] if isinstance(row, sqlite3.Row) else row[1 + i])
                for i, k in enumerate(tag_keys)
            }
        return out

    args._tag_keys = tag_keys  # noqa: SLF001 — pass through to apply helpers
    if args.via_sam:
        _annotate_via_sam(args, lookup_one, counts)
    else:
        _annotate_via_pysam(args, lookup_many, counts)

    if conn is not None:
        conn.close()

    if own_scratch_db and not args.keep_tmpdir:
        try:
            if db_path.exists():
                db_path.unlink()
            if scratch.exists() and not any(scratch.iterdir()):
                scratch.rmdir()
        except OSError:
            pass

    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "scope": (
            "bam_annotate_ub_gene"
            if ub_only
            else "bam_annotate_cb_cr_cy_ur_ub_uy"
        ),
        "inputs": {
            "input_bam": args.input_bam,
            "tags": args.tags or None,
            "ub_index": args.ub_index or None,
        },
        "output_bam": str(out_bam),
        "counts": dict(counts),
        "engine": "sam_text" if args.via_sam else "pysam",
        "mode": "ub_gene" if ub_only else "full_tags",
    }
    Path(args.summary).parent.mkdir(parents=True, exist_ok=True)
    with open(args.summary, "w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


def _apply_tags(aln, payload: dict[str, str], counts: Counter[str], tag_keys=ALL_TAG_KEYS) -> None:
    wrote_any = False
    for tag_name in tag_keys:
        value = payload.get(tag_name) or ""
        if not value:
            continue
        aln.set_tag(tag_name, value, value_type="Z")
        counts[f"wrote_{tag_name}"] += 1
        wrote_any = True
    if wrote_any:
        counts["alignments_with_any_tag"] += 1


def _annotate_via_pysam(args, lookup_many, counts: Counter[str]) -> None:
    batch_size = max(1, int(getattr(args, "lookup_batch_size", 5_000) or 5_000))
    tag_keys = getattr(args, "_tag_keys", ALL_TAG_KEYS)
    with pysam.AlignmentFile(args.input_bam, "rb") as bam_in, pysam.AlignmentFile(
        args.output_bam, "wb", template=bam_in
    ) as bam_out:
        batch: list = []

        def flush() -> None:
            if not batch:
                return
            rids = [
                (aln.query_name.split()[0] if aln.query_name else "") for aln in batch
            ]
            found = lookup_many([rid for rid in rids if rid])
            for aln, rid in zip(batch, rids):
                counts["alignments"] += 1
                payload = found.get(rid) if rid else None
                if payload is None:
                    counts["no_tag_row"] += 1
                    bam_out.write(aln)
                    continue
                counts["matched_read_id"] += 1
                _apply_tags(aln, payload, counts, tag_keys=tag_keys)
                bam_out.write(aln)
            batch.clear()

        for aln in bam_in:
            batch.append(aln)
            if len(batch) >= batch_size:
                flush()
        flush()
    subprocess.run(
        [args.samtools, "index", "-@", str(args.threads), args.output_bam], check=True
    )


def _annotate_via_sam(args, lookup, counts: Counter[str]) -> None:
    """Legacy SAM-text path kept for comparison (still one lookup per alignment)."""
    tag_keys = getattr(args, "_tag_keys", ALL_TAG_KEYS)

    def set_or_replace_tag(fields: list[str], tag: str, value: str) -> None:
        prefix = f"{tag}:Z:"
        for index in range(11, len(fields)):
            if fields[index].startswith(f"{tag}:"):
                fields[index] = f"{prefix}{value}"
                return
        fields.append(f"{prefix}{value}")

    reader = subprocess.Popen(
        [args.samtools, "view", "-h", "-@", str(args.threads), args.input_bam],
        stdout=subprocess.PIPE,
        text=True,
    )
    writer = subprocess.Popen(
        [args.samtools, "view", "-b", "-@", str(args.threads), "-o", args.output_bam, "-"],
        stdin=subprocess.PIPE,
        text=True,
    )
    assert reader.stdout is not None and writer.stdin is not None
    try:
        for line in reader.stdout:
            if line.startswith("@"):
                writer.stdin.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            counts["alignments"] += 1
            payload = lookup(fields[0])
            if payload is None:
                counts["no_tag_row"] += 1
                writer.stdin.write(line)
                continue
            counts["matched_read_id"] += 1
            wrote_any = False
            for tag_name in tag_keys:
                value = payload.get(tag_name) or ""
                if not value:
                    continue
                set_or_replace_tag(fields, tag_name, value)
                counts[f"wrote_{tag_name}"] += 1
                wrote_any = True
            if wrote_any:
                counts["alignments_with_any_tag"] += 1
            writer.stdin.write("\t".join(fields) + "\n")
    finally:
        writer.stdin.close()
        reader_rc = reader.wait()
        writer_rc = writer.wait()
    if reader_rc or writer_rc:
        raise RuntimeError(f"samtools failed: view={reader_rc} write={writer_rc}")
    subprocess.run(
        [args.samtools, "index", "-@", str(args.threads), args.output_bam], check=True
    )


if __name__ == "__main__":
    main()
