"""Early CB/CR/CY/UR/UY(/XC) tagging before coordinate sort.

Builds a compact read_id→tags SQLite from stage1 + barcode_tags, then streams
SAM (stdin→stdout) injecting those tags so ``samtools sort`` produces a BAM
that already carries barcode fields. Final annotate only needs to add UB.
"""
from __future__ import annotations

import argparse
import csv
import sqlite3
import sys
from pathlib import Path

from .gzip_io import open_text_auto
from .sqlite_batch import BatchTagLookup

EARLY_TAG_KEYS = ("CR", "CY", "CB", "UR", "UY", "XC")


def build_early_tags_sqlite(
    stage1: str,
    barcode_tags: str,
    db_path: Path,
    *,
    require_ur: bool = True,
) -> int:
    """Lockstep stage1 + barcode_tags → early-tag SQLite. Returns row count."""
    db_path = Path(db_path)
    db_path.parent.mkdir(parents=True, exist_ok=True)
    if db_path.exists():
        db_path.unlink()
    conn = sqlite3.connect(str(db_path))
    conn.execute("PRAGMA journal_mode=OFF")
    conn.execute("PRAGMA synchronous=OFF")
    cols = ", ".join(["read_id TEXT PRIMARY KEY"] + [f"{k} TEXT" for k in EARLY_TAG_KEYS])
    conn.execute(f"CREATE TABLE tags ({cols})")
    insert_sql = f"INSERT OR REPLACE INTO tags VALUES ({','.join('?' for _ in range(1 + len(EARLY_TAG_KEYS)))})"

    n = 0
    batch: list[tuple] = []
    with open_text_auto(stage1, "rt") as stage_handle, open(
        barcode_tags, encoding="utf-8"
    ) as tag_handle:
        stage_reader = csv.DictReader(stage_handle, delimiter="\t")
        tag_reader = csv.DictReader(tag_handle, delimiter="\t")
        for srow, brow in zip(stage_reader, tag_reader):
            if srow["read_id"] != brow["read_id"]:
                raise SystemExit(
                    f"stage1/barcode_tags order mismatch: {srow['read_id']} vs {brow['read_id']}"
                )
            ur = (srow.get("umi") or "").strip()
            if require_ur and not ur:
                continue
            batch.append(
                (
                    srow["read_id"],
                    (brow.get("CR") or "").strip(),
                    (brow.get("CY") or "").strip(),
                    (brow.get("CB") or "").strip(),
                    ur,
                    (brow.get("UY") or "").strip(),
                    (brow.get("CB_confidence") or "").strip(),  # XC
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
    conn.close()
    return n


def _set_or_replace_tag(fields: list[str], tag: str, value: str) -> None:
    prefix = f"{tag}:Z:"
    for index in range(11, len(fields)):
        if fields[index].startswith(f"{tag}:"):
            fields[index] = f"{prefix}{value}"
            return
    fields.append(f"{prefix}{value}")


def stream_tag_sam(
    db_path: str | Path,
    *,
    batch_size: int = 5_000,
    infile=None,
    outfile=None,
) -> dict[str, int]:
    """Read SAM from infile (default stdin), write tagged SAM to outfile (stdout)."""
    infile = infile if infile is not None else sys.stdin
    outfile = outfile if outfile is not None else sys.stdout
    conn = sqlite3.connect(f"file:{Path(db_path)}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    lookup = BatchTagLookup(
        conn,
        columns=EARLY_TAG_KEYS,
        batch_size=batch_size,
    )
    counts = {"header": 0, "alignments": 0, "tagged": 0, "no_tag_row": 0}
    batch_lines: list[list[str]] = []

    def flush() -> None:
        if not batch_lines:
            return
        rids = [fields[0] for fields in batch_lines]
        found = lookup.lookup_many(rids)
        for fields in batch_lines:
            counts["alignments"] += 1
            rid = fields[0]
            row = found.get(rid)
            if row is None:
                counts["no_tag_row"] += 1
                outfile.write("\t".join(fields) + "\n")
                continue
            payload = {
                key: (row[key] if isinstance(row, sqlite3.Row) else row[1 + i])
                for i, key in enumerate(EARLY_TAG_KEYS)
            }
            wrote = False
            for tag in EARLY_TAG_KEYS:
                value = (payload.get(tag) or "").strip()
                if not value:
                    continue
                _set_or_replace_tag(fields, tag, value)
                wrote = True
            if wrote:
                counts["tagged"] += 1
            outfile.write("\t".join(fields) + "\n")
        batch_lines.clear()

    for line in infile:
        if line.startswith("@"):
            counts["header"] += 1
            outfile.write(line)
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 11:
            outfile.write(line)
            continue
        batch_lines.append(fields)
        if len(batch_lines) >= batch_size:
            flush()
    flush()
    conn.close()
    return counts


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Early barcode tags for SAM/BAM pipeline")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_build = sub.add_parser("build", help="Build early-tags SQLite from stage1 + barcode_tags")
    p_build.add_argument("--stage1", required=True)
    p_build.add_argument("--barcode-tags", required=True)
    p_build.add_argument("--output-db", required=True)
    p_build.add_argument(
        "--keep-empty-ur",
        action="store_true",
        help="Also index reads without stage1 umi (default: require UR)",
    )

    p_stream = sub.add_parser("stream", help="Tag SAM on stdin→stdout using early-tags SQLite")
    p_stream.add_argument("--db", required=True)
    p_stream.add_argument("--batch-size", type=int, default=5_000)

    args = parser.parse_args(argv)
    if args.cmd == "build":
        n = build_early_tags_sqlite(
            args.stage1,
            args.barcode_tags,
            Path(args.output_db),
            require_ur=not args.keep_empty_ur,
        )
        print(f"[early-tags] wrote {n} rows -> {args.output_db}", flush=True)
        return
    if args.cmd == "stream":
        counts = stream_tag_sam(args.db, batch_size=int(args.batch_size))
        sys.stderr.write(
            f"[early-tags] stream done alignments={counts['alignments']} "
            f"tagged={counts['tagged']} no_tag={counts['no_tag_row']}\n"
        )
        sys.stderr.flush()
        return
    raise SystemExit(f"unknown command: {args.cmd}")


if __name__ == "__main__":
    main()
