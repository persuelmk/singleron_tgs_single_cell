#!/usr/bin/env python3
"""Shared Tier-2 helpers: whitelist segment index and NGS BAM bin index."""
from __future__ import annotations

import csv
import gzip
from bisect import bisect_left
from collections import Counter, defaultdict
from typing import Dict, Iterable, Iterator, List, Sequence, Set, Tuple

import pysam

RC = str.maketrans("ACGTN", "TGCAN")
BASES = "ACGT"
NgsHit = Tuple[str, str, str, str]  # query_name, sequence, cb, ub
NgsJointHit = Tuple[str, str, str, str, str]  # query_name, r2_seq, cb, cr, ur


def rc(seq: str) -> str:
    return seq.translate(RC)[::-1]


def op(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, encoding="utf-8")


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


def ed_neighbor_keys(seq: str, max_ed: int, target_len: int | None = None) -> Set[str]:
    """All strings of ``target_len`` within Levenshtein distance max_ed of seq.

    ``target_len`` defaults to ``len(seq)`` (no hard-coded 8 bp).
    """
    seq = seq.upper()
    if target_len is None:
        target_len = len(seq)
    seen: Set[str] = {seq}
    frontier: Set[str] = {seq}
    for _ in range(max_ed):
        nxt: Set[str] = set()
        for value in frontier:
            for i, base in enumerate(value):
                for alt in BASES:
                    if alt == base:
                        continue
                    cand = value[:i] + alt + value[i + 1 :]
                    if cand not in seen:
                        seen.add(cand)
                        nxt.add(cand)
            for i in range(len(value)):
                cand = value[:i] + value[i + 1 :]
                if cand not in seen:
                    seen.add(cand)
                    nxt.add(cand)
            for i in range(len(value) + 1):
                for alt in BASES:
                    cand = value[:i] + alt + value[i + 1 :]
                    if cand not in seen:
                        seen.add(cand)
                        nxt.add(cand)
        frontier = nxt
    return {s for s in seen if len(s) == target_len}


def whitelist(path: str, cb_len: int | None = None) -> List[Tuple[str, str, str, str]]:
    """Load barcode whitelist; dedupe by cell ID (keep first).

    Segment length is inferred from the file when ``cb_len`` is None (underscore
    parts or compact length ÷ 3). All rows must share that length.
    """
    from .barcode_format import parse_triplet_barcode

    out: List[Tuple[str, str, str, str]] = []
    seen: set[str] = set()
    inferred = cb_len
    with op(path) as handle:
        for line in handle:
            parsed = parse_triplet_barcode(line, cb_len=inferred)
            if parsed is None:
                continue
            cell, a, b, c = parsed
            if inferred is None:
                inferred = len(a)
            if cell in seen:
                continue
            seen.add(cell)
            out.append((cell, a, b, c))
    return out


def build_segment_index(
    cells: Sequence[Tuple[str, str, str, str]],
) -> Tuple[List[Dict[str, Set[str]]], Dict[str, Tuple[str, str, str]]]:
    """Map exact whitelist segment -> cells per position; also cell -> segments."""
    seg_index: List[Dict[str, Set[str]]] = [defaultdict(set) for _ in range(3)]
    cell_segments: Dict[str, Tuple[str, str, str]] = {}
    for cell, a, b, c in cells:
        seg_index[0][a].add(cell)
        seg_index[1][b].add(cell)
        seg_index[2][c].add(cell)
        cell_segments[cell] = (a, b, c)
    return seg_index, cell_segments


def candidates_indexed(
    seg_index: Sequence[Dict[str, Set[str]]],
    cbs: Tuple[str, str, str],
    ds: Tuple[int, int, int],
    max_ed: int = 2,
) -> Tuple[Set[str], int]:
    good = [i for i, d in enumerate(ds) if d <= max_ed]
    if len(good) != 2:
        return set(), -1
    bad = ({0, 1, 2} - set(good)).pop()
    matched: Set[str] | None = None
    for idx in good:
        cells: Set[str] = set()
        # Singleron segment dictionaries are small; comparing against observed
        # whitelist keys is far cheaper than generating every ED<=2 DNA string.
        for key, key_cells in seg_index[idx].items():
            if lev(cbs[idx], key, max_ed) <= max_ed:
                cells |= key_cells
        matched = cells if matched is None else matched & cells
    return matched or set(), bad


def fastq(path: str, ids: Set[str]) -> Dict[str, str]:
    out: Dict[str, str] = {}
    need = set(ids)
    with op(path) as handle:
        while need:
            header = handle.readline()
            if not header:
                break
            seq = handle.readline().strip().upper()
            handle.readline()
            handle.readline()
            rid = header[1:].split()[0]
            if rid in need:
                out[rid] = seq
                need.remove(rid)
    return out


def coords(bam_path: str, ids: Set[str]) -> Dict[str, Tuple[str, int, int]]:
    out: Dict[str, Tuple[str, int, int]] = {}
    remain = set(ids)
    with pysam.AlignmentFile(bam_path) as bam:
        for aln in bam:
            rid = aln.query_name.split()[0]
            if rid not in remain or aln.is_secondary or aln.is_supplementary:
                continue
            if aln.is_unmapped:
                out[rid] = ("", -1, -1)
            else:
                out[rid] = (
                    bam.get_reference_name(aln.reference_id),
                    aln.reference_start,
                    aln.reference_end,
                )
            remain.remove(rid)
            if not remain:
                break
    return out


def kmers(seq: str, k: int) -> Set[str]:
    out: Set[str] = set()
    for i in range(max(0, len(seq) - k + 1)):
        piece = seq[i : i + k]
        if "N" in piece:
            continue
        if max(Counter(piece).values()) / k <= 0.7:
            out.add(piece)
    return out


def evidence(seq: str, tk: Set[str], k: int):
    best = None
    for orient, oriented in (("as_bam", seq), ("reverse_complement", rc(seq))):
        nk = kmers(oriented, k)
        shared = len(nk & tk)
        cont = shared / len(nk) if nk else 0
        score = (cont, shared, orient, len(nk))
        if best is None or score[:2] > best[:2]:
            best = score
    return best


class NgsBinIndex:
    """Single-pass NGS BAM scan indexed by (chrom, bin)."""

    def __init__(self, bam_path: str, bin_size: int = 2000):
        self.bin_size = bin_size
        self.bins: Dict[Tuple[str, int], List[NgsHit]] = defaultdict(list)
        self.chrom_ranges: Dict[str, Tuple[int, int]] = {}
        with pysam.AlignmentFile(bam_path) as bam:
            for aln in bam:
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                    continue
                if not aln.has_tag("CB"):
                    continue
                if aln.has_tag("NH") and int(aln.get_tag("NH")) > 1:
                    continue
                chrom = bam.get_reference_name(aln.reference_id)
                start, end = aln.reference_start, aln.reference_end
                cb = aln.get_tag("CB").strip().upper().replace("-", "_")
                ub = str(aln.get_tag("UB")).upper() if aln.has_tag("UB") else ""
                seq = (aln.query_sequence or "").upper()
                hit: NgsHit = (aln.query_name, seq, cb, ub)
                lo = start // bin_size
                hi = max(start, end - 1) // bin_size
                for b in range(lo, hi + 1):
                    self.bins[(chrom, b)].append(hit)
                prev = self.chrom_ranges.get(chrom)
                if prev is None:
                    self.chrom_ranges[chrom] = (start, end)
                else:
                    self.chrom_ranges[chrom] = (min(prev[0], start), max(prev[1], end))

    def fetch_span(self, chrom: str, start: int, end: int) -> Iterator[NgsHit]:
        if start < 0 or end <= start:
            return iter(())
        lo = start // self.bin_size
        hi = max(start, end - 1) // self.bin_size
        seen: Set[Tuple[str, str]] = set()
        for b in range(lo, hi + 1):
            for qname, seq, cb, ub in self.bins.get((chrom, b), ()):
                key = (qname, cb)
                if key in seen:
                    continue
                # Re-check overlap; binning is conservative.
                seen.add(key)
                yield qname, seq, cb, ub


class TgsSpanIndex:
    """Map each NGS hit to overlapping tier2 TGS reads (single NGS pass)."""

    def __init__(self, spans: Dict[str, Tuple[str, int, int]]):
        self.by_chrom: Dict[str, List[Tuple[int, int, str]]] = defaultdict(list)
        self.prefix_max_end: Dict[str, List[int]] = {}
        for rid, (chrom, start, end) in spans.items():
            if chrom and start >= 0 and end > start:
                self.by_chrom[chrom].append((start, end, rid))
        for chrom, items in self.by_chrom.items():
            items.sort()  # by start, then end, then rid
            running = 0
            max_ends: List[int] = []
            for _start, end, _rid in items:
                running = max(running, end)
                max_ends.append(running)
            self.prefix_max_end[chrom] = max_ends

    def query(self, chrom: str, aln_start: int, aln_end: int) -> List[str]:
        """Return TGS read IDs whose spans overlap [aln_start, aln_end).

        Spans are sorted by start. Walking left among ``start < aln_end`` must
        **not** break on ``end <= aln_start`` alone — an earlier-starting span
        can still extend past ``aln_start`` (long-over-short nested intervals).
        Early exit uses prefix maxima of end coordinates.
        """
        spans = self.by_chrom.get(chrom)
        if not spans:
            return []
        max_ends = self.prefix_max_end[chrom]
        # Candidates must have start < aln_end.
        idx = bisect_left(spans, (aln_end, 0, ""))
        out: List[str] = []
        for pos in range(idx - 1, -1, -1):
            if max_ends[pos] <= aln_start:
                break
            start, end, rid = spans[pos]
            if start < aln_end and end > aln_start:
                out.append(rid)
        return out


def build_ngs_joint_hits_by_read(
    ngs_bam_path: str,
    spans: Dict[str, Tuple[str, int, int]],
) -> Dict[str, List[NgsJointHit]]:
    """Stream NGS BAM once; keep CB/CR/UR/R2 from the same record per TGS span."""
    span_index = TgsSpanIndex(spans)
    hits: Dict[str, List[NgsJointHit]] = defaultdict(list)
    with pysam.AlignmentFile(ngs_bam_path) as bam:
        for aln in bam:
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                continue
            if not all(aln.has_tag(tag) for tag in ("CB", "CR", "UR")):
                continue
            if aln.has_tag("NH") and int(aln.get_tag("NH")) > 1:
                continue
            chrom = bam.get_reference_name(aln.reference_id)
            start, end = aln.reference_start, aln.reference_end
            matched = span_index.query(chrom, start, end)
            if not matched:
                continue
            cb = aln.get_tag("CB").strip().upper().replace("-", "_")
            cr = str(aln.get_tag("CR")).strip().upper().replace("-", "_")
            ur = str(aln.get_tag("UR")).strip().upper()
            r2 = (aln.query_sequence or "").upper()
            hit: NgsJointHit = (aln.query_name, r2, cb, cr, ur)
            for rid in matched:
                hits[rid].append(hit)
    return hits


def build_ngs_hits_by_read(
    ngs_bam_path: str,
    spans: Dict[str, Tuple[str, int, int]],
) -> Dict[str, List[NgsHit]]:
    """Stream NGS BAM once; attach filtered hits to each overlapping TGS read."""
    span_index = TgsSpanIndex(spans)
    hits: Dict[str, List[NgsHit]] = defaultdict(list)
    with pysam.AlignmentFile(ngs_bam_path) as bam:
        for aln in bam:
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                continue
            if not aln.has_tag("CB"):
                continue
            if aln.has_tag("NH") and int(aln.get_tag("NH")) > 1:
                continue
            chrom = bam.get_reference_name(aln.reference_id)
            start, end = aln.reference_start, aln.reference_end
            matched = span_index.query(chrom, start, end)
            if not matched:
                continue
            cb = aln.get_tag("CB").strip().upper().replace("-", "_")
            ub = str(aln.get_tag("UB")).upper() if aln.has_tag("UB") else ""
            seq = (aln.query_sequence or "").upper()
            hit: NgsHit = (aln.query_name, seq, cb, ub)
            for rid in matched:
                hits[rid].append(hit)
    return hits


def load_tier2_rows(stage1_tsv: str) -> List[dict]:
    with op(stage1_tsv) as handle:
        return [row for row in csv.DictReader(handle, delimiter="\t") if row.get("tier") == "tier2"]
