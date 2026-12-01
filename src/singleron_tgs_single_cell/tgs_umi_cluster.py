#!/usr/bin/env python3
"""Directional UMI clustering per corrected cell + gene (wf-single-cell style).

Memory-conscious pipeline:
  1) lockstep stage1 + barcode_tags → SQLite index (disk)
  2) stream coord-sorted BAM + per-chrom exon index → hash(CB) buckets
  3) external-sort each bucket by CB,gene,UR
  4) stream CB+gene groups through existing directional ``cluster_umis``
  5) stream-write corrected tags; peak RAM ≈ largest bucket / largest group
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import os
import re
import shutil
import sqlite3
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import pysam

from .gzip_io import open_text_auto
from .progress import progress
from .sqlite_batch import BatchTagLookup

RC = str.maketrans("ACGTN", "TGCAN")
GTF_ATTR_RE = re.compile(r'(\S+)\s+"([^"]+)"')
EXON_INDEX_BIN = 100_000

OUT_FIELDS = [
    "read_id",
    "CB",
    "CB_confidence",
    "CR",
    "CY",
    "UR",
    "UY",
    "UB",
    "gene",
    "gene_name",
    "gene_assignment_status",
    "gene_overlap_bp",
    "gene_candidate_count",
    "chr",
    "start",
    "end",
]

# Bucket line: CB, gene, UR, then remaining OUT_FIELDS except UB (filled later)
BUCKET_FIELDS = [
    "CB",
    "gene",
    "UR",
    "read_id",
    "CB_confidence",
    "CR",
    "CY",
    "UY",
    "gene_name",
    "gene_assignment_status",
    "gene_overlap_bp",
    "gene_candidate_count",
    "chr",
    "start",
    "end",
]


def revcomp(seq: str) -> str:
    return seq.translate(RC)[::-1]


def open_text(path: str):
    return open_text_auto(path, "rt")


def lev(a: str, b: str, cutoff: int = 2) -> int:
    if abs(len(a) - len(b)) > cutoff:
        return cutoff + 1
    prev = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        cur = [i]
        for j, y in enumerate(b, 1):
            cur.append(min(cur[-1] + 1, prev[j] + 1, prev[j - 1] + (x != y)))
        if min(cur) > cutoff:
            return cutoff + 1
        prev = cur
    return prev[-1]


_DNA = "ACGTN"
_BRUTE_PAIR_LIMIT = 80


def _deletion_keys(seq: str, n_del: int) -> set[str]:
    """All strings from deleting exactly ``n_del`` bases (order-preserving)."""
    if n_del <= 0:
        return {seq}
    out: set[str] = set()

    def rec(s: str, left: int, start: int) -> None:
        if left == 0:
            out.add(s)
            return
        # need at least `left` bases remaining to delete
        for i in range(start, len(s) - left + 1):
            rec(s[:i] + s[i + 1 :], left - 1, i)

    rec(seq, n_del, 0)
    return out


def _directional_edge(c1: int, c2: int) -> bool:
    return c1 >= (c2 * 2) - 1


def directional_adjacency(umi_counts: dict[str, int], threshold: int = 2) -> dict[str, list[str]]:
    """Build directional graph; deletion-key index when k is large."""
    umis = list(umi_counts)
    adj: dict[str, list[str]] = {umi: [] for umi in umis}
    if len(umis) <= 1:
        return adj

    def add_pair(u1: str, u2: str) -> None:
        c1, c2 = umi_counts[u1], umi_counts[u2]
        if _directional_edge(c1, c2):
            adj[u1].append(u2)
        if _directional_edge(c2, c1):
            adj[u2].append(u1)

    if len(umis) <= _BRUTE_PAIR_LIMIT:
        for umi1, umi2 in itertools.combinations(umis, 2):
            if lev(umi1, umi2, threshold) > threshold:
                continue
            add_pair(umi1, umi2)
        return adj

    # Fingerprint: UMIs within edit distance <=threshold often share a
    # length-(L-threshold) subsequence obtained by deleting `threshold` bases.
    index: dict[str, list[str]] = defaultdict(list)
    for umi in umis:
        for key in _deletion_keys(umi, threshold):
            index[key].append(umi)

    seen_pairs: set[tuple[str, str]] = set()
    for bucket in index.values():
        if len(bucket) < 2:
            continue
        uniq = list(dict.fromkeys(bucket))
        if len(uniq) > _BRUTE_PAIR_LIMIT:
            # Pathological key collision: fall back to length-partitioned brute.
            by_len: dict[int, list[str]] = defaultdict(list)
            for u in uniq:
                by_len[len(u)].append(u)
            for group in by_len.values():
                if len(group) <= 1:
                    continue
                if len(group) > _BRUTE_PAIR_LIMIT:
                    # still huge — compare each to all (rare); cap via sorted pairs sample
                    for umi1, umi2 in itertools.combinations(group, 2):
                        pair = (umi1, umi2) if umi1 < umi2 else (umi2, umi1)
                        if pair in seen_pairs:
                            continue
                        seen_pairs.add(pair)
                        if lev(umi1, umi2, threshold) <= threshold:
                            add_pair(umi1, umi2)
                else:
                    for umi1, umi2 in itertools.combinations(group, 2):
                        pair = (umi1, umi2) if umi1 < umi2 else (umi2, umi1)
                        if pair in seen_pairs:
                            continue
                        seen_pairs.add(pair)
                        if lev(umi1, umi2, threshold) <= threshold:
                            add_pair(umi1, umi2)
            continue
        for umi1, umi2 in itertools.combinations(uniq, 2):
            pair = (umi1, umi2) if umi1 < umi2 else (umi2, umi1)
            if pair in seen_pairs:
                continue
            seen_pairs.add(pair)
            if lev(umi1, umi2, threshold) > threshold:
                continue
            add_pair(umi1, umi2)
    return adj


def connected_components(
    umis: list[str], adj: dict[str, list[str]], umi_counts: dict[str, int]
) -> list[list[str]]:
    """Traverse directional components from deterministic high-count roots."""
    seen: set[str] = set()
    clusters: list[list[str]] = []
    order = sorted(umis, key=lambda umi: (-umi_counts[umi], umi))
    for start in order:
        if start in seen:
            continue
        stack = [start]
        component: list[str] = []
        while stack:
            node = stack.pop()
            if node in seen:
                continue
            seen.add(node)
            component.append(node)
            stack.extend(
                sorted(adj[node], key=lambda umi: (umi_counts[umi], umi), reverse=True)
            )
        clusters.append(component)
    return clusters


def cluster_umis(umis: list[str], threshold: int = 2) -> dict[str, str]:
    if not umis:
        return {}
    counts = Counter(umis)
    if len(counts) == 1:
        only = next(iter(counts))
        return {only: only}
    adj = directional_adjacency(dict(counts), threshold)
    clusters = connected_components(list(counts), adj, dict(counts))
    mapping: dict[str, str] = {}
    for component in clusters:
        representative = min(component, key=lambda u: (-counts[u], u))
        for umi in component:
            mapping[umi] = representative
    return mapping


class _UmiUniqueBuffer:
    """Batch INSERT OR IGNORE for raw/corrected unique UMI tallies."""

    def __init__(self, conn: sqlite3.Connection, batch_size: int = 50_000):
        self.conn = conn
        self.batch_size = batch_size
        self._raw: list[tuple[str]] = []
        self._corr: list[tuple[str]] = []

    def add(self, ur: str, ub: str) -> None:
        if ur:
            self._raw.append((ur,))
            self._corr.append((ub or ur,))
        if len(self._raw) >= self.batch_size:
            self.flush()

    def flush(self) -> None:
        if self._raw:
            self.conn.executemany("INSERT OR IGNORE INTO raw_umi(ur) VALUES (?)", self._raw)
            self.conn.executemany("INSERT OR IGNORE INTO corr_umi(ub) VALUES (?)", self._corr)
            self._raw.clear()
            self._corr.clear()


class _SeenIdBuffer:
    """Batch INSERT OR IGNORE for aligned read_ids (replaces per-row UPDATE)."""

    def __init__(self, conn: sqlite3.Connection, batch_size: int = 50_000):
        self.conn = conn
        self.batch_size = batch_size
        self._rows: list[tuple[str]] = []

    def add(self, read_id: str) -> None:
        self._rows.append((read_id,))
        if len(self._rows) >= self.batch_size:
            self.flush()

    def flush(self) -> None:
        if self._rows:
            self.conn.executemany(
                "INSERT OR IGNORE INTO seen_ids(read_id) VALUES (?)", self._rows
            )
            self._rows.clear()


def _bins_for_interval(start: int, end: int, size: int = EXON_INDEX_BIN):
    if end <= start:
        return ()
    return range(start // size, (end - 1) // size + 1)


def load_exons_by_chrom(gtf_path: str) -> dict[str, list[tuple[int, int, str, str, str]]]:
    """One-pass GTF → exons grouped by chrom (compact tuples, not per-read)."""
    by_chrom: dict[str, list[tuple[int, int, str, str, str]]] = defaultdict(list)
    with open_text(gtf_path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "exon":
                continue
            attrs = dict(GTF_ATTR_RE.findall(fields[8]))
            gene_id = attrs.get("gene_id", "")
            if not gene_id:
                continue
            by_chrom[fields[0]].append(
                (
                    int(fields[3]) - 1,
                    int(fields[4]),
                    gene_id,
                    attrs.get("gene_name", ""),
                    fields[6],
                )
            )
    return by_chrom


def build_bin_index(
    exons: list[tuple[int, int, str, str, str]],
) -> dict[int, set[tuple[int, int, str, str, str]]]:
    index: dict[int, set[tuple[int, int, str, str, str]]] = defaultdict(set)
    for exon in exons:
        start, end = exon[0], exon[1]
        for bin_id in _bins_for_interval(start, end):
            index[bin_id].add(exon)
    return index


def load_exon_index(gtf_path: str, alignments: dict) -> dict:
    """Legacy helper for tests: bin index over chromosomes touched by ``alignments``."""
    by_chrom = load_exons_by_chrom(gtf_path)
    needed_chroms = {aln["chrom"] for aln in alignments.values() if aln.get("chrom")}
    index: dict[tuple[str, int], set[tuple[int, int, str, str, str]]] = {}
    for chrom in needed_chroms:
        for bin_id, exons in build_bin_index(by_chrom.get(chrom, [])).items():
            index[(chrom, bin_id)] = exons
    return index


def assign_gene(aln: dict, exon_index: dict) -> dict:
    """Assign a read to the unique gene with the most strand-matched exonic bases.

    ``exon_index`` may be either:
    - legacy ``{(chrom, bin): exons}`` or
    - per-chrom ``{bin: exons}`` when ``aln`` already selects the chrom.
    """
    read_strand = aln.get("strand") or ""
    candidates = set()
    chrom = aln["chrom"]
    for start, end in aln["blocks"]:
        for bin_id in _bins_for_interval(start, end):
            keyed = exon_index.get((chrom, bin_id))
            if keyed is None:
                keyed = exon_index.get(bin_id, ())
            candidates.update(keyed)

    overlap_intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    gene_names: dict[str, str] = {}
    for exon_start, exon_end, gene_id, gene_name, exon_strand in candidates:
        if read_strand and exon_strand in ("+", "-") and exon_strand != read_strand:
            continue
        for block_start, block_end in aln["blocks"]:
            left, right = max(exon_start, block_start), min(exon_end, block_end)
            if left < right:
                overlap_intervals[gene_id].append((left, right))
                gene_names[gene_id] = gene_name

    scores = {}
    for gene_id, intervals in overlap_intervals.items():
        merged = []
        for start, end in sorted(set(intervals)):
            if merged and start <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], end))
            else:
                merged.append((start, end))
        scores[gene_id] = sum(end - start for start, end in merged)

    if not scores:
        return {
            "gene": "",
            "gene_name": "",
            "status": "no_exon_overlap",
            "overlap_bp": 0,
            "candidate_count": 0,
        }
    best_score = max(scores.values())
    best = sorted(gene for gene, score in scores.items() if score == best_score)
    if len(best) != 1:
        return {
            "gene": "",
            "gene_name": "",
            "status": "ambiguous_gene",
            "overlap_bp": best_score,
            "candidate_count": len(best),
        }
    gene_id = best[0]
    return {
        "gene": gene_id,
        "gene_name": gene_names.get(gene_id, ""),
        "status": "assigned",
        "overlap_bp": best_score,
        "candidate_count": len(scores),
    }


def slice_uy(quality: str, row: dict) -> str | None:
    from .structure_coords import slice_umi_quality

    return slice_umi_quality(quality, row)


def load_alignments(bam_path: str, *, disable_progress: bool = False) -> dict[str, dict]:
    """Legacy full BAM load (tests / small runs). Prefer streaming main path."""
    out: dict[str, dict] = {}
    with pysam.AlignmentFile(bam_path) as bam:
        pbar = progress(desc="umi:load-bam", unit="aln", disable=disable_progress)
        for aln in bam:
            pbar.update(1)
            if aln.is_secondary or aln.is_supplementary or aln.is_unmapped:
                continue
            rid = aln.query_name.split()[0]
            if rid in out:
                continue
            chrom = bam.get_reference_name(aln.reference_id)
            out[rid] = {
                "chrom": chrom or "",
                "start": aln.reference_start,
                "end": aln.reference_end,
                "blocks": aln.get_blocks(),
                "strand": "-" if aln.is_reverse else "+",
            }
        pbar.set_postfix_str(f"primary={len(out)}")
        pbar.close()
    return out


def _cb_bucket(cb: str, n_buckets: int) -> int:
    digest = hashlib.blake2b(cb.encode("utf-8"), digest_size=8).digest()
    return int.from_bytes(digest, "little") % n_buckets


def _build_tags_db(
    stage1: str,
    barcode_tags: str,
    db_path: Path,
    *,
    fastq: str,
    no_progress: bool,
) -> tuple[int, str]:
    """Lockstep stage1 + tags → SQLite. Returns (n_with_ur, uy_source)."""
    if db_path.exists():
        db_path.unlink()
    conn = sqlite3.connect(str(db_path))
    conn.execute("PRAGMA journal_mode=OFF")
    conn.execute("PRAGMA synchronous=OFF")
    conn.execute(
        """
        CREATE TABLE tags (
            read_id TEXT PRIMARY KEY,
            CB TEXT,
            CB_confidence TEXT,
            CR TEXT,
            CY TEXT,
            UY TEXT,
            UR TEXT,
            seen INTEGER DEFAULT 0
        )
        """
    )

    # Peek whether tags already carry UY
    with open(barcode_tags, encoding="utf-8") as handle:
        tag_reader = csv.DictReader(handle, delimiter="\t")
        tag_fields = tag_reader.fieldnames or []
        uy_from_tags = "UY" in tag_fields
        # restart
    qualities: dict[str, str] = {}
    uy_source = "barcode_tags"
    if not uy_from_tags:
        uy_source = "fastq_scan"
        # Only used as fallback; prefer not loading all quals — stream later if needed
        # For rare legacy runs without UY column, scan FASTQ into a side sqlite.
        qdb = db_path.with_suffix(".qual.sqlite")
        if qdb.exists():
            qdb.unlink()
        qconn = sqlite3.connect(str(qdb))
        qconn.execute("CREATE TABLE q (read_id TEXT PRIMARY KEY, quality TEXT)")
        pbar_fq = progress(desc="umi:scan-fastq", unit="read", disable=no_progress)
        batch = []
        with open_text(fastq) as handle:
            while True:
                header = handle.readline()
                if not header:
                    break
                handle.readline()
                handle.readline()
                quality = handle.readline().rstrip("\n\r")
                if not quality:
                    break
                rid = header[1:].split()[0]
                batch.append((rid, quality))
                if len(batch) >= 50_000:
                    qconn.executemany("INSERT OR REPLACE INTO q VALUES (?,?)", batch)
                    batch.clear()
                pbar_fq.update(1)
        if batch:
            qconn.executemany("INSERT OR REPLACE INTO q VALUES (?,?)", batch)
        qconn.commit()
        pbar_fq.close()
    else:
        qconn = None

    n_with_ur = 0
    batch: list[tuple] = []
    pending_uy: list[tuple] = []  # (srow, brow) needing quality lookup
    q_lookup: BatchTagLookup | None = None
    if qconn is not None:
        qconn.row_factory = sqlite3.Row
        q_lookup = BatchTagLookup(
            qconn, table="q", columns=("quality",), batch_size=5_000
        )

    def flush_pending_uy() -> None:
        nonlocal n_with_ur
        if not pending_uy:
            return
        quals: dict[str, str] = {}
        if q_lookup is not None:
            found = q_lookup.lookup_many(s["read_id"] for s, _ in pending_uy)
            for rid, row in found.items():
                quals[rid] = row["quality"] if isinstance(row, sqlite3.Row) else row[1]
        for srow, brow in pending_uy:
            ur = srow.get("umi", "") or ""
            uy = ""
            oriented_q = quals.get(srow["read_id"])
            if oriented_q:
                oriented = (
                    oriented_q[::-1]
                    if srow.get("orientation") == "reverse_complement"
                    else oriented_q
                )
                uy = slice_uy(oriented, srow) or ""
            batch.append(
                (
                    srow["read_id"],
                    brow.get("CB", "") or "",
                    brow.get("CB_confidence", "") or "",
                    brow.get("CR", "") or "",
                    brow.get("CY", "") or "",
                    uy,
                    ur,
                    0,
                )
            )
            n_with_ur += 1
        pending_uy.clear()

    pbar = progress(desc="umi:index-tags", unit="read", disable=no_progress)
    with open_text(stage1) as stage_handle, open(barcode_tags, encoding="utf-8") as tag_handle:
        stage_reader = csv.DictReader(stage_handle, delimiter="\t")
        tag_reader = csv.DictReader(tag_handle, delimiter="\t")
        for srow, brow in zip(stage_reader, tag_reader):
            if srow["read_id"] != brow["read_id"]:
                raise SystemExit(
                    f"stage1/barcode_tags order mismatch: {srow['read_id']} vs {brow['read_id']}"
                )
            ur = srow.get("umi", "") or ""
            if not ur:
                pbar.update(1)
                continue
            uy = (brow.get("UY") or "").strip()
            if not uy and q_lookup is not None:
                pending_uy.append((srow, brow))
                if len(pending_uy) >= 5_000:
                    flush_pending_uy()
                    if len(batch) >= 50_000:
                        conn.executemany(
                            "INSERT INTO tags VALUES (?,?,?,?,?,?,?,?)", batch
                        )
                        batch.clear()
                pbar.update(1)
                continue
            batch.append(
                (
                    srow["read_id"],
                    brow.get("CB", "") or "",
                    brow.get("CB_confidence", "") or "",
                    brow.get("CR", "") or "",
                    brow.get("CY", "") or "",
                    uy,
                    ur,
                    0,
                )
            )
            n_with_ur += 1
            if len(batch) >= 50_000:
                conn.executemany(
                    "INSERT INTO tags VALUES (?,?,?,?,?,?,?,?)", batch
                )
                batch.clear()
            pbar.update(1)
    flush_pending_uy()
    if batch:
        conn.executemany("INSERT INTO tags VALUES (?,?,?,?,?,?,?,?)", batch)
    conn.commit()
    pbar.close()
    if qconn is not None:
        qconn.close()
        qdb = db_path.with_suffix(".qual.sqlite")
        if qdb.exists():
            qdb.unlink()
    conn.close()
    return n_with_ur, uy_source


def _sort_bucket(path: Path) -> Path:
    """Sort bucket by CB,gene,UR (cols 1-3). Prefer system sort."""
    sorted_path = path.with_suffix(path.suffix + ".sorted")
    if shutil.which("sort"):
        env = os.environ.copy()
        env["LC_ALL"] = "C"
        with open(sorted_path, "w", encoding="utf-8") as out:
            subprocess.run(
                ["sort", "-t", "\t", "-k1,1", "-k2,2", "-k3,3", str(path)],
                check=True,
                stdout=out,
                env=env,
            )
    else:
        with open(path, encoding="utf-8") as handle:
            lines = handle.readlines()
        lines.sort()
        sorted_path.write_text("".join(lines), encoding="utf-8")
    return sorted_path


def _flush_group(
    group_rows: list[dict[str, str]],
    writer: csv.DictWriter,
    threshold: int,
    counts: Counter[str],
    umi_group_size_hist: Counter[int],
    *,
    umi_unique: _UmiUniqueBuffer,
    genes_seen: set[str],
    gene_status: Counter[str],
    gene_status_with_cb: Counter[str],
    cb_confidence: Counter[str],
    tallies: Counter[str],
) -> None:
    if not group_rows:
        return
    ur_list = [r["UR"] for r in group_rows]
    n_unique = len(set(ur_list))
    umi_group_size_hist[n_unique] += 1
    mapping = cluster_umis(ur_list, threshold)
    for row in group_rows:
        row["UB"] = mapping.get(row["UR"], row["UR"])
        writer.writerow(row)
        counts["clustered_reads"] += 1
        tallies["n_written"] += 1
        if row.get("UR"):
            umi_unique.add(row["UR"], row["UB"])
        if row.get("CB"):
            tallies["n_with_cb"] += 1
            cb_confidence[row.get("CB_confidence", "")] += 1
            gene_status_with_cb[row.get("gene_assignment_status", "")] += 1
        if row.get("CB") and row.get("gene"):
            tallies["n_with_cb_gene"] += 1
        if row.get("gene"):
            genes_seen.add(row["gene"])
        gene_status[row.get("gene_assignment_status", "")] += 1


def _pct_from_hist(hist: Counter[int], p: float) -> int | None:
    """Percentile over group sizes; matches sorted-list index ``int(p*(n-1))``."""
    n = sum(hist.values())
    if n == 0:
        return None
    target = min(n - 1, int(p * (n - 1)))
    cum = 0
    for size in sorted(hist):
        next_cum = cum + hist[size]
        if target < next_cum:
            return size
        cum = next_cum
    return None


def _file_identity(path: str) -> dict[str, int | str]:
    p = Path(path)
    stat = p.stat()
    return {"path": str(p.resolve()), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def _resume_signature(args: argparse.Namespace, n_buckets: int) -> str:
    payload = {
        "resume_schema": 2,
        "code": _file_identity(__file__),
        "inputs": {
            name: _file_identity(getattr(args, name))
            for name in ("stage1", "fastq", "barcode_tags", "align_bam", "gtf")
        },
        "parameters": {
            "umi_threshold": args.umi_threshold,
            "buckets": n_buckets,
            "tags_from_bam": bool(getattr(args, "tags_from_bam", False)),
        },
    }
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True).encode("utf-8")
    ).hexdigest()


def _write_resume_state(path: Path, state: dict) -> None:
    partial = path.with_suffix(path.suffix + ".partial")
    partial.write_text(json.dumps(state, ensure_ascii=False, indent=2), encoding="utf-8")
    os.replace(partial, path)


def _aln_barcode_tags(aln) -> dict[str, str] | None:
    """Pull CB/CR/CY/UR/UY/XC from early-tagged BAM; None if UR missing."""
    try:
        ur = aln.get_tag("UR")
    except KeyError:
        return None
    ur = (ur or "").strip()
    if not ur:
        return None

    def _get(tag: str) -> str:
        try:
            return (aln.get_tag(tag) or "").strip()
        except KeyError:
            return ""

    xc = _get("XC")
    return {
        "CB": _get("CB"),
        "CB_confidence": xc,
        "CR": _get("CR"),
        "CY": _get("CY"),
        "UR": ur,
        "UY": _get("UY"),
    }


def build_ub_index_sqlite(tags_tsv: str | Path, db_path: Path) -> int:
    """Compact read_id→UB/GX/GN(/XF) index for BAM annotate.

    Columns:
      UB = corrected UMI
      GX = gene_id, GN = gene_name (10x-style)
      XF = gene_assignment_status (assigned / ambiguous_gene / ...)
    """
    db_path = Path(db_path)
    db_path.parent.mkdir(parents=True, exist_ok=True)
    if db_path.exists():
        db_path.unlink()
    conn = sqlite3.connect(str(db_path))
    conn.execute("PRAGMA journal_mode=OFF")
    conn.execute("PRAGMA synchronous=OFF")
    conn.execute(
        "CREATE TABLE tags ("
        "read_id TEXT PRIMARY KEY, UB TEXT, GX TEXT, GN TEXT, XF TEXT)"
    )
    insert_sql = "INSERT OR REPLACE INTO tags VALUES (?, ?, ?, ?, ?)"
    n = 0
    batch: list[tuple[str, str, str, str, str]] = []
    with open_text(str(tags_tsv)) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            ub = (row.get("UB") or "").strip()
            gx = (row.get("gene") or "").strip()
            gn = (row.get("gene_name") or "").strip()
            xf = (row.get("gene_assignment_status") or "").strip()
            if not ub and not gx:
                continue
            batch.append((row["read_id"], ub, gx, gn, xf))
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


def main() -> None:
    parser = argparse.ArgumentParser(description="Cluster UMIs per CB+gene (disk-backed)")
    parser.add_argument("--stage1", required=True)
    parser.add_argument("--fastq", required=True)
    parser.add_argument("--barcode-tags", required=True)
    parser.add_argument("--align-bam", required=True)
    parser.add_argument("--gtf", required=True, help="Gene annotation used for exon-overlap assignment")
    parser.add_argument("--output-tsv", required=True)
    parser.add_argument("--output-json", required=True)
    parser.add_argument("--umi-threshold", type=int, default=2)
    parser.add_argument("--buckets", type=int, default=256, help="CB hash buckets for external sort")
    parser.add_argument("--tmpdir", default="", help="Scratch dir (default: beside output)")
    parser.add_argument("--keep-tmpdir", action="store_true")
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Reuse a validated prepared scratch database and completed UMI buckets",
    )
    parser.add_argument(
        "--lookup-batch-size",
        type=int,
        default=5_000,
        help="SQLite TEMP-table batch size for BAM→tags lookups (default 5000)",
    )
    parser.add_argument(
        "--tags-from-bam",
        action="store_true",
        help="Read CB/CR/CY/UR/UY/XC from early-tagged BAM instead of SQLite "
        "during the alignment stream (SQLite still used for unaligned emits).",
    )
    parser.add_argument(
        "--output-ub-index",
        default="",
        help="Write compact read_id→UB/GX/GN/XF SQLite for BAM annotate",
    )
    parser.add_argument("--no-progress", action="store_true")
    args = parser.parse_args()

    out_path = Path(args.output_tsv)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_partial = Path(str(out_path) + ".partial")
    n_buckets = max(1, int(args.buckets))
    scratch_root = Path(args.tmpdir) if args.tmpdir else out_path.parent / f".umi_tmp_{out_path.stem}"
    state_path = scratch_root / "resume_state.json"
    signature = _resume_signature(args, n_buckets)
    resume_state: dict | None = None
    if args.resume and state_path.exists() and out_partial.exists():
        try:
            candidate = json.loads(state_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            candidate = {}
        if candidate.get("signature") == signature and candidate.get("phase") == "cluster":
            resume_state = candidate
            print(
                f"[umi] resume prepared scratch at bucket {candidate.get('next_bucket', 0)}/{n_buckets}",
                flush=True,
            )
        else:
            raise SystemExit(
                "--resume scratch exists but is incomplete or does not match current inputs/parameters; "
                "use a different --tmpdir or rerun without --resume"
            )
    elif args.resume and (state_path.exists() or out_partial.exists()):
        print(
            "[umi] incomplete pre-bucket scratch has no safe checkpoint; restart UMI preparation",
            flush=True,
        )
    if resume_state is None:
        if scratch_root.exists():
            shutil.rmtree(scratch_root)
        scratch_root.mkdir(parents=True, exist_ok=True)
    db_path = scratch_root / "tags.sqlite"
    bucket_dir = scratch_root / "buckets"
    if resume_state is None:
        bucket_dir.mkdir()

    counts: Counter[str] = Counter()
    gene_status = Counter()
    gene_status_with_cb = Counter()
    cb_confidence = Counter()
    umi_group_size_hist: Counter[int] = Counter()
    genes_seen: set[str] = set()
    tallies: Counter[str] = Counter()

    if resume_state is None:
        n_indexed, uy_source = _build_tags_db(
            args.stage1,
            args.barcode_tags,
            db_path,
            fastq=args.fastq,
            no_progress=args.no_progress,
        )
        counts["indexed_reads_with_ur"] = n_indexed
    else:
        n_indexed = int(resume_state["n_indexed"])
        uy_source = str(resume_state["uy_source"])
        counts.update(resume_state.get("counts", {}))
        gene_status.update(resume_state.get("gene_status", {}))
        gene_status_with_cb.update(resume_state.get("gene_status_with_cb", {}))
        cb_confidence.update(resume_state.get("cb_confidence", {}))
        umi_group_size_hist.update(
            {int(k): int(v) for k, v in resume_state.get("umi_group_size_hist", {}).items()}
        )
        genes_seen.update(resume_state.get("genes_seen", []))
        tallies.update(resume_state.get("tallies", {}))

    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row
    # This database is the durable bucket checkpoint. Keep transactions
    # recoverable even when the initial invocation did not pass --resume,
    # so a later --resume is safe after an unexpected interruption.
    conn.execute("PRAGMA journal_mode=DELETE")
    conn.execute("PRAGMA synchronous=FULL")
    conn.execute("PRAGMA cache_size=-262144")  # ~256MB page cache
    conn.execute("CREATE TABLE IF NOT EXISTS raw_umi (ur TEXT PRIMARY KEY)")
    conn.execute("CREATE TABLE IF NOT EXISTS corr_umi (ub TEXT PRIMARY KEY)")
    conn.execute("CREATE TABLE IF NOT EXISTS seen_ids (read_id TEXT PRIMARY KEY)")
    umi_unique = _UmiUniqueBuffer(conn)
    seen_ids = _SeenIdBuffer(conn)
    lookup_batch_size = max(1, int(args.lookup_batch_size))
    tags_from_bam = bool(args.tags_from_bam)
    tag_batch: BatchTagLookup | None = None
    if not tags_from_bam:
        tag_batch = BatchTagLookup(
            conn,
            columns=("CB", "CB_confidence", "CR", "CY", "UR", "UY"),
            batch_size=lookup_batch_size,
        )
    else:
        print("[umi] tags-from-bam: using CB/UR tags already on alignments", flush=True)

    print(f"[umi] loading GTF exons from {args.gtf}", flush=True)
    exons_by_chrom = load_exons_by_chrom(args.gtf)
    chrom_bin_cache: dict[str, dict] = {}

    bucket_handles = (
        [open(bucket_dir / f"{i:03d}.tsv", "w", encoding="utf-8") for i in range(n_buckets)]
        if resume_state is None
        else []
    )
    if resume_state is None:
        writer_out = open(out_partial, "w", newline="", encoding="utf-8")
    else:
        expected_offset = int(resume_state["output_offset"])
        with open(out_partial, "r+b") as handle:
            if handle.seek(0, os.SEEK_END) < expected_offset:
                raise SystemExit("UMI partial output is shorter than its resume checkpoint")
            handle.truncate(expected_offset)
        writer_out = open(out_partial, "a", newline="", encoding="utf-8")
    writer = csv.DictWriter(writer_out, fieldnames=OUT_FIELDS, delimiter="\t")
    if resume_state is None:
        writer.writeheader()

    def emit_unclustered(rec: dict[str, str]) -> None:
        rec = dict(rec)
        if not rec.get("UB"):
            rec["UB"] = rec.get("UR", "")
            counts["not_clustered_missing_cb_or_gene"] += 1
        writer.writerow(rec)
        tallies["n_written"] += 1
        if rec.get("UR"):
            umi_unique.add(rec["UR"], rec["UB"])
        if rec.get("CB"):
            tallies["n_with_cb"] += 1
            cb_confidence[rec.get("CB_confidence", "")] += 1
            gene_status_with_cb[rec.get("gene_assignment_status", "")] += 1
        if rec.get("CB") and rec.get("gene"):
            tallies["n_with_cb_gene"] += 1
        if rec.get("gene"):
            genes_seen.add(rec["gene"])
        gene_status[rec.get("gene_assignment_status", "")] += 1

    flush_kwargs = dict(
        umi_unique=umi_unique,
        genes_seen=genes_seen,
        gene_status=gene_status,
        gene_status_with_cb=gene_status_with_cb,
        cb_confidence=cb_confidence,
        tallies=tallies,
    )
    def save_state(next_bucket: int) -> None:
        writer_out.flush()
        umi_unique.flush()
        seen_ids.flush()
        conn.commit()
        state = {
            "signature": signature,
            "phase": "cluster",
            "next_bucket": next_bucket,
            "output_offset": out_partial.stat().st_size,
            "n_indexed": n_indexed,
            "uy_source": uy_source,
            "counts": dict(counts),
            "gene_status": dict(gene_status),
            "gene_status_with_cb": dict(gene_status_with_cb),
            "cb_confidence": dict(cb_confidence),
            "umi_group_size_hist": dict(umi_group_size_hist),
            "genes_seen": sorted(genes_seen),
            "tallies": dict(tallies),
        }
        _write_resume_state(state_path, state)

    if resume_state is None:
        try:
            current_chrom = None
            exon_index: dict = {}
            pbar = progress(desc="umi:stream-bam", unit="aln", disable=args.no_progress)
            aln_batch: list = []
            with pysam.AlignmentFile(args.align_bam) as bam:

                def flush_aln_batch() -> None:
                    nonlocal current_chrom, exon_index
                    if not aln_batch:
                        return
                    if tags_from_bam:
                        found_rows: dict[str, dict[str, str]] = {}
                        for a in aln_batch:
                            rid = a.query_name.split()[0]
                            payload = _aln_barcode_tags(a)
                            if payload is not None:
                                found_rows[rid] = payload
                    else:
                        assert tag_batch is not None
                        rids = [a.query_name.split()[0] for a in aln_batch]
                        found_rows = {
                            rid: {
                                "CB": row["CB"],
                                "CB_confidence": row["CB_confidence"],
                                "CR": row["CR"],
                                "CY": row["CY"],
                                "UR": row["UR"],
                                "UY": row["UY"],
                            }
                            for rid, row in tag_batch.lookup_many(rids).items()
                        }
                    for aln in aln_batch:
                        rid = aln.query_name.split()[0]
                        row = found_rows.get(rid)
                        if row is None:
                            continue
                        chrom = bam.get_reference_name(aln.reference_id) or ""
                        if chrom != current_chrom:
                            current_chrom = chrom
                            chrom_bin_cache.clear()
                            chrom_bin_cache[chrom] = build_bin_index(
                                exons_by_chrom.get(chrom, [])
                            )
                            exon_index = chrom_bin_cache[chrom]
                        aln_dict = {
                            "chrom": chrom,
                            "start": aln.reference_start,
                            "end": aln.reference_end,
                            "blocks": aln.get_blocks(),
                            "strand": "-" if aln.is_reverse else "+",
                        }
                        assignment = assign_gene(aln_dict, exon_index)
                        seen_ids.add(rid)
                        rec = {
                            "read_id": rid,
                            "CB": row["CB"],
                            "CB_confidence": row["CB_confidence"],
                            "CR": row["CR"],
                            "CY": row["CY"],
                            "UR": row["UR"],
                            "UY": row["UY"],
                            "UB": "",
                            "gene": assignment["gene"],
                            "gene_name": assignment["gene_name"],
                            "gene_assignment_status": assignment["status"],
                            "gene_overlap_bp": str(assignment["overlap_bp"]),
                            "gene_candidate_count": str(assignment["candidate_count"]),
                            "chr": chrom,
                            "start": str(aln.reference_start),
                            "end": str(aln.reference_end),
                        }
                        if rec["CB"] and rec["gene"]:
                            b = _cb_bucket(rec["CB"], n_buckets)
                            bucket_handles[b].write(
                                "\t".join(str(rec[f]) for f in BUCKET_FIELDS) + "\n"
                            )
                            counts["bucketed_reads"] += 1
                        else:
                            emit_unclustered(rec)
                    aln_batch.clear()

                for aln in bam:
                    pbar.update(1)
                    if aln.is_secondary or aln.is_supplementary or aln.is_unmapped:
                        continue
                    aln_batch.append(aln)
                    if len(aln_batch) >= lookup_batch_size:
                        flush_aln_batch()
                flush_aln_batch()
            pbar.close()
            seen_ids.flush()
            conn.commit()

            # Reads with UR but no primary alignment (or missing from BAM)
            pbar2 = progress(desc="umi:emit-unaligned", unit="read", disable=args.no_progress)
            for row in conn.execute(
                """
                SELECT t.read_id, t.CB, t.CB_confidence, t.CR, t.CY, t.UR, t.UY
                FROM tags t
                LEFT JOIN seen_ids s ON t.read_id = s.read_id
                WHERE s.read_id IS NULL
                """
            ):
                rec = {
                    "read_id": row["read_id"],
                    "CB": row["CB"],
                    "CB_confidence": row["CB_confidence"],
                    "CR": row["CR"],
                    "CY": row["CY"],
                    "UR": row["UR"],
                    "UY": row["UY"],
                    "UB": "",
                    "gene": "",
                    "gene_name": "",
                    "gene_assignment_status": "no_primary_alignment",
                    "gene_overlap_bp": "0",
                    "gene_candidate_count": "0",
                    "chr": "",
                    "start": "-1",
                    "end": "-1",
                }
                emit_unclustered(rec)
                pbar2.update(1)
            pbar2.close()
        finally:
            for handle in bucket_handles:
                handle.close()
        save_state(0)

    # Sort + cluster each bucket
    start_bucket = int(resume_state.get("next_bucket", 0)) if resume_state else 0
    for i in progress(range(start_bucket, n_buckets), desc="umi:cluster-buckets", unit="bucket", disable=args.no_progress):
        path = bucket_dir / f"{i:03d}.tsv"
        if path.exists() and path.stat().st_size > 0:
            sorted_path = _sort_bucket(path)
            group: list[dict[str, str]] = []
            group_key = None
            with open(sorted_path, encoding="utf-8") as handle:
                for line in handle:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < len(BUCKET_FIELDS):
                        continue
                    rec = {f: parts[j] for j, f in enumerate(BUCKET_FIELDS)}
                    rec["UB"] = ""
                    key = (rec["CB"], rec["gene"])
                    if group_key is None:
                        group_key = key
                    if key != group_key:
                        _flush_group(
                            group, writer, args.umi_threshold, counts, umi_group_size_hist, **flush_kwargs
                        )
                        group = []
                        group_key = key
                    group.append(rec)
                _flush_group(
                    group, writer, args.umi_threshold, counts, umi_group_size_hist, **flush_kwargs
                )
        save_state(i + 1)
    writer_out.close()
    umi_unique.flush()
    conn.commit()
    raw_unique = int(conn.execute("SELECT COUNT(*) FROM raw_umi").fetchone()[0])
    corr_unique = int(conn.execute("SELECT COUNT(*) FROM corr_umi").fetchone()[0])
    conn.close()

    n_groups = sum(umi_group_size_hist.values())
    summary = {
        "status": "ANALYZED_EXPLORATORY",
        "scope": "umi_directional_clustering",
        "inputs": {
            "stage1": args.stage1,
            "barcode_tags": args.barcode_tags,
            "align_bam": args.align_bam,
            "gtf": args.gtf,
            "fastq": args.fastq if uy_source == "fastq_scan" else None,
            "uy_source": uy_source,
        },
        "output_tsv": str(out_path),
        "parameters": {
            "umi_threshold": args.umi_threshold,
            "grouping": "CB+gene_id",
            "buckets": n_buckets,
            "lookup_batch_size": lookup_batch_size,
            "tags_from_bam": tags_from_bam,
            "output_ub_index": args.output_ub_index or None,
            "tmpdir": str(scratch_root),
            "resume_enabled": args.resume,
            "resume_state": str(state_path),
            "gene_assignment": (
                "unique maximum strand-matched exonic aligned-base overlap "
                "(BAM strand must match GTF exon strand); per-chrom exon index"
            ),
            "memory_strategy": (
                "sqlite_tags + CB-hash buckets + external sort; "
                + (
                    "BAM-embedded barcode tags + seen_ids + unique UMI INSERT; "
                    if tags_from_bam
                    else "batch TEMP-table tag lookup + seen_ids + unique UMI INSERT; "
                )
                + "edit-neighborhood UMI graph when group unique>80"
            ),
        },
        "counts": {
            "reads": tallies["n_written"],
            "reads_with_cb": tallies["n_with_cb"],
            "cb_confidence": dict(sorted(cb_confidence.items())),
            "reads_with_cb_and_gene": tallies["n_with_cb_gene"],
            "reads_with_ub": tallies["n_written"],
            "raw_unique_umis": raw_unique,
            "corrected_unique_umis": corr_unique,
            "unique_assigned_genes": len(genes_seen),
            "gene_assignment_status": dict(sorted(gene_status.items())),
            "gene_assignment_status_with_cb": dict(sorted(gene_status_with_cb.items())),
            "umi_groups": n_groups,
            "umi_unique_per_group": {
                "min": min(umi_group_size_hist) if umi_group_size_hist else None,
                "p50": _pct_from_hist(umi_group_size_hist, 0.50),
                "p95": _pct_from_hist(umi_group_size_hist, 0.95),
                "p99": _pct_from_hist(umi_group_size_hist, 0.99),
                "max": max(umi_group_size_hist) if umi_group_size_hist else None,
            },
            **dict(counts),
        },
    }
    with open(args.output_json, "w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)
    os.replace(out_partial, out_path)
    if args.output_ub_index:
        ub_path = Path(args.output_ub_index)
        n_ub = build_ub_index_sqlite(out_path, ub_path)
        summary["output_ub_index"] = str(ub_path)
        summary["counts"]["ub_index_rows"] = n_ub
        with open(args.output_json, "w", encoding="utf-8") as handle:
            json.dump(summary, handle, ensure_ascii=False, indent=2)
        print(f"[umi] ub-index rows={n_ub} -> {ub_path}", flush=True)
    print(json.dumps(summary, ensure_ascii=False, indent=2))

    if not args.keep_tmpdir:
        shutil.rmtree(scratch_root, ignore_errors=True)


if __name__ == "__main__":
    main()
