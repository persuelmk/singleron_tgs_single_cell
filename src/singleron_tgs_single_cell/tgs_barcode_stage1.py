#!/usr/bin/env python3
"""TGS first-stage fuzzy barcode matching (structure + filtered whitelist only).

Updated method:
- Smith-Waterman local alignment for full linker A/B on entire read (both orientations)
- Anchor-based CB/UMI extraction (no fixed absolute coordinates)
- Segmented filtered-cell barcode tiers (3/3, 2/3, 1/3)
- No NGS read scan
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import time
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
import multiprocessing as mp

from .progress import progress
from .cdna_orient import orient_read_to_cdna, load_orientation_from_config
from .gzip_io import gzip_backend, open_gzip_text, open_text_auto

RC = str.maketrans("ACGTN", "TGCAN")

DEFAULT_LINKER_EDITS = 3
DEFAULT_LINKER_TOTAL_EDITS = 6
DEFAULT_LINKER_INDELS = 3


def revcomp(seq: str) -> str:
    return seq.translate(RC)[::-1]


def open_text(path: str):
    return open_text_auto(path, "rt")


def fastq(path: str, limit: int):
    from .fastq_io import TruncatedFastqError, iter_fastq_records

    with open_text(path) as handle:
        try:
            yield from iter_fastq_records(handle, limit=limit)
        except TruncatedFastqError as exc:
            raise SystemExit(f"truncated FASTQ {path}: {exc}") from exc


def traceback_hit(query: str, target: str, h: list[list[int]], p: list[list[int]], end_i: int, end_j: int):
  i, j = end_i, end_j
  mm = ins = dele = matches = 0
  start_j = end_j
  while i and j and h[i][j] > 0:
    move = p[i][j]
    if move == 1:
      if query[i - 1] == target[j - 1]:
        matches += 1
      else:
        mm += 1
      i -= 1
      j -= 1
      start_j = j
    elif move == 2:
      dele += 1
      i -= 1
    elif move == 3:
      ins += 1
      j -= 1
    else:
      break
  if i != 0:
    return None
  return {
    "score": h[end_i][end_j],
    "start": start_j,
    "end": end_j,
    "matches": matches,
    "mismatches": mm,
    "insertions": ins,
    "deletions": dele,
    "edits": mm + ins + dele,
  }


def sw_all_full_query_hits_python(
  query: str, target: str, match: int = 2, mismatch: int = -2, gap: int = -3
):
  """Return all SW hits where the entire query participates (linear gap)."""
  m, n = len(query), len(target)
  if not query or not target:
    return []
  h = [[0] * (n + 1) for _ in range(m + 1)]
  p = [[0] * (n + 1) for _ in range(m + 1)]
  for i in range(1, m + 1):
    qbase = query[i - 1]
    for j in range(1, n + 1):
      tbase = target[j - 1]
      diag = h[i - 1][j - 1] + (match if qbase == tbase else mismatch)
      up = h[i - 1][j] + gap
      left = h[i][j - 1] + gap
      best = max(0, diag, up, left)
      h[i][j] = best
      if best == 0:
        p[i][j] = 0
      elif best == diag:
        p[i][j] = 1
      elif best == up:
        p[i][j] = 2
      else:
        p[i][j] = 3

  seen: dict[tuple[int, int], dict] = {}
  for j in range(1, n + 1):
    score = h[m][j]
    if score <= 0:
      continue
    hit = traceback_hit(query, target, h, p, m, j)
    if not hit:
      continue
    key = (hit["start"], hit["end"])
    prev = seen.get(key)
    if prev is None or hit["score"] > prev["score"]:
      seen[key] = hit
  return list(seen.values())


def sw_all_full_query_hits(
  query: str,
  target: str,
  match: int = 2,
  mismatch: int = -2,
  gap: int = -3,
  *,
  impl: str = "python",
):
  """Dispatch local SW. ``impl``: python | c | parasail (see sw_backend)."""
  if impl == "c":
    from .sw_backend import sw_all_full_query_hits_c

    return sw_all_full_query_hits_c(query, target, match=match, mismatch=mismatch, gap=gap)
  if impl == "parasail":
    from .sw_backend import sw_all_full_query_hits_parasail

    # parasail uses affine open/extend; map linear |gap| → open=extend.
    open_ext = abs(gap)
    return sw_all_full_query_hits_parasail(
      query, target, match=match, mismatch=mismatch, open_=open_ext, extend=open_ext
    )
  return sw_all_full_query_hits_python(query, target, match=match, mismatch=mismatch, gap=gap)

try:
  from rapidfuzz.distance import Levenshtein as _RFLev

  def _fast_distance(a: str, b: str, cutoff: int) -> int:
    d = _RFLev.distance(a, b, score_cutoff=cutoff)
    return cutoff + 1 if d is None or d > cutoff else int(d)

  _HAS_FAST_LEV = True
except ImportError:
  try:
    import Levenshtein as _Lev  # type: ignore

    def _fast_distance(a: str, b: str, cutoff: int) -> int:
      d = int(_Lev.distance(a, b))
      return d if d <= cutoff else cutoff + 1

    _HAS_FAST_LEV = True
  except ImportError:
    _HAS_FAST_LEV = False
    _fast_distance = None  # type: ignore


def lev(a: str, b: str, cutoff: int = 2) -> int:
  if a == b:
    return 0
  if abs(len(a) - len(b)) > cutoff:
    return cutoff + 1
  if _HAS_FAST_LEV and _fast_distance is not None:
    return _fast_distance(a, b, cutoff)
  prev = list(range(len(b) + 1))
  for i, x in enumerate(a, 1):
    cur = [i]
    for j, y in enumerate(b, 1):
      cur.append(min(cur[-1] + 1, prev[j] + 1, prev[j - 1] + (x != y)))
    if min(cur) > cutoff:
      return cutoff + 1
    prev = cur
  return prev[-1]


def load_whitelist(path: str, cb_len: int | None = None):
  """Load filtered barcode whitelist; keep first occurrence of each cell.

  Duplicate cell IDs in the input file would otherwise appear as multiple
  equal-scoring candidates and inflate ``best_barcode_tie``.

  ``cb_len`` may be omitted — segment length is then inferred from each line
  (underscore parts or compact length ÷ 3). Once inferred, all rows must match.
  """
  from .barcode_format import parse_triplet_barcode

  rows = []
  seen: set[str] = set()
  n_parsed = 0
  n_dup = 0
  inferred = cb_len
  with open_text(path) as handle:
    for line in handle:
      parsed = parse_triplet_barcode(line, cb_len=inferred)
      if parsed is None:
        continue
      cell, a, b, c = parsed
      if inferred is None:
        inferred = len(a)
      n_parsed += 1
      if cell in seen:
        n_dup += 1
        continue
      seen.add(cell)
      rows.append((cell, a, b, c))
  load_whitelist.last_stats = {
    "n_parsed": n_parsed,
    "n_unique": len(rows),
    "n_duplicates_removed": n_dup,
    "cb_len": inferred,
  }
  return rows


@dataclass(frozen=True)
class WhitelistIndex:
  """Array + inverted segment index for candidate cell lookup."""

  cells: tuple[str, ...]
  segments: tuple[tuple[str, ...], tuple[str, ...], tuple[str, ...]]
  unique_segments: tuple[tuple[str, ...], tuple[str, ...], tuple[str, ...]]
  inverted: tuple[
    dict[str, tuple[int, ...]],
    dict[str, tuple[int, ...]],
    dict[str, tuple[int, ...]],
  ]

  def __len__(self) -> int:
    return len(self.cells)


def build_whitelist_index(whitelist: list[tuple[str, str, str, str]]) -> WhitelistIndex:
  cells: list[str] = []
  segs: list[list[str]] = [[], [], []]
  inv_lists: list[dict[str, list[int]]] = [{}, {}, {}]
  for rid, (cell, a, b, c) in enumerate(whitelist):
    cells.append(cell)
    for i, part in enumerate((a, b, c)):
      segs[i].append(part)
      inv_lists[i].setdefault(part, []).append(rid)
  unique = tuple(tuple(sorted(set(col))) for col in segs)
  inverted = tuple({k: tuple(v) for k, v in d.items()} for d in inv_lists)
  return WhitelistIndex(
    cells=tuple(cells),
    segments=(tuple(segs[0]), tuple(segs[1]), tuple(segs[2])),
    unique_segments=unique,
    inverted=inverted,
  )


class IncrementalUtf8Sha256:
  """Hash UTF-8 bytes as they are written (same digest as gzip.open(path, 'rb'))."""

  def __init__(self, handle):
    self._handle = handle
    self._digest = hashlib.sha256()

  def write(self, text: str) -> int:
    encoded = text.encode("utf-8")
    self._digest.update(encoded)
    return self._handle.write(text)

  def flush(self):
    return self._handle.flush()

  def hexdigest(self) -> str:
    return self._digest.hexdigest()


def sha256_gzip_text_chunks(path: str, chunk_size: int = 8 * 1024 * 1024) -> str:
  """Offline SHA256 of decompressed gzip content (chunked). Prefer IncrementalUtf8Sha256 when writing."""
  digest = hashlib.sha256()
  with gzip.open(path, "rb") as handle:
    while True:
      block = handle.read(chunk_size)
      if not block:
        break
      digest.update(block)
  return digest.hexdigest()


PRIMER_EXTRA_COLS = [
  "has_illumina",
  "has_ispcr",
  "primer5_start",
  "primer5_end",
  "primer3_start",
  "primer3_end",
  "orient_status",
]


def _primer_field_values(ori) -> list[str]:
  """Extra stage1 columns so FL-QC can reuse primer results without re-search."""
  if ori is None:
    return ["0", "0", "", "", "", "", ""]
  p5s = p5e = p3s = p3e = ""
  if ori.status in ("plus", "minus"):
    if ori.left_start >= 0:
      p5s, p5e = str(ori.left_start), str(ori.left_end)
    if ori.right_start >= 0:
      p3s, p3e = str(ori.right_start), str(ori.right_end)
  return [
    "1" if ori.has_illumina else "0",
    "1" if ori.has_ispcr else "0",
    p5s,
    p5e,
    p3s,
    p3e,
    ori.status or "",
  ]


def _fail_row(read_id: str, reason: str, ncols: int, ori=None) -> list:
  primer = _primer_field_values(ori)
  mid = ncols - 2 - len(primer)
  if mid < 0:
    raise ValueError(f"ncols={ncols} too small for primer extras")
  return [read_id] + [""] * mid + [reason] + primer


@dataclass
class Args:
  search_mode: str  # full_read | window | window_then_full
  window: int
  linker_edits: int
  linker_total: int
  linker_indels: int
  middle_slop: int
  min_polyt: int
  orientation_margin: int
  cb_len: int = 8
  spacer_len: int = 1
  umi_len: int = 12
  polyt_window: int = 18
  linker_method: str = "sw"  # sw | seed | seed_then_local
  # seed_then_local: seed candidates → local-window SW (pad bp around each seed)
  seed_local_pad: int = 24
  # Seed candidate backend: edlib (Myers bit-parallel) | sliding (legacy)
  seed_impl: str = "edlib"
  # Local SW backend: c (exact linear, production) | python | parasail
  sw_impl: str = "c"
  # pychopper-style end-primer orientation (unify full-length cDNA direction)
  orient_method: str = "primer_pair"  # primer_pair | linker
  orient_primer_5: str = "TCCCTACACGACGCTCTTCCGATCT"
  orient_primer_3: str = "AAGCAGTGGTATCAACGCAGAGT"
  orient_primer_5_name: str = "Illumina"
  orient_primer_3_name: str = "ISPCR"
  orient_config: str = "+:Illumina,-ISPCR|-:ISPCR,-Illumina"
  orient_max_edits: int = 3
  orient_end_window: int = 150
  orient_fallback_linker: bool = True


@dataclass(frozen=True)
class SideEmitConfig:
  """Optional single-pass downstream products from stage1."""

  enabled: bool = False
  cdna_orientation: str = "polya_sense"
  min_trimmed_length: int = 50
  primer_3: str = "AAGCAGTGGTATCAACGCAGAGT"
  primer_5: str = "TCCCTACACGACGCTCTTCCGATCT"
  primer_max_edits: int = 3
  primer_end_window: int = 150


def linker_ok(hit: dict, args: Args) -> bool:
  if hit["edits"] > args.linker_edits:
    return False
  if hit["insertions"] + hit["deletions"] > args.linker_indels:
    return False
  return True


try:
  import edlib as _edlib

  _HAS_EDLIB = True
except ImportError:
  _edlib = None  # type: ignore
  _HAS_EDLIB = False


def seed_linker_candidates_edlib(
  pattern: str,
  seq: str,
  max_edits: int,
  max_indel: int,
  start_min: int = 0,
  start_max: int | None = None,
) -> list[dict]:
  """Bit-parallel (edlib Myers) infix search for all ED≤k linker hits.

  Finds successive HW optima with ``k=max_edits``, masks each hit, repeats.
  After ``_cluster_seed_starts`` this matches sliding-window seed loci; much faster.
  """
  if not _HAS_EDLIB:
    raise RuntimeError("edlib is not installed; pip install edlib or use --seed-impl sliding")
  if not pattern or not seq:
    return []
  n = len(seq)
  m = len(pattern)
  eff_min = max(0, start_min)
  eff_max_end = n if start_max is None else min(n, start_max + m + max_indel)
  if eff_max_end <= eff_min:
    return []
  # Work on the allowed span; map coordinates back.
  region = seq[eff_min:eff_max_end]
  text = list(region)
  hits: list[dict] = []
  for _ in range(64):
    r = _edlib.align(pattern, "".join(text), mode="HW", task="locations", k=max_edits)
    dist = r["editDistance"]
    if dist is None or dist > max_edits or not r["locations"]:
      break
    for start_rel, end_incl in r["locations"]:
      end_rel = end_incl + 1
      win = end_rel - start_rel
      indel = abs(win - m)
      if indel <= max_indel:
        start = start_rel + eff_min
        end = end_rel + eff_min
        # Drop seeds whose start is outside [start_min, start_max]
        if start < eff_min:
          pass
        elif start_max is not None and start > start_max:
          pass
        else:
          hits.append(
            {
              "score": max_edits - dist + 1,
              "start": start,
              "end": end,
              "matches": m - dist,
              "edits": int(dist),
              "insertions": max(0, win - m),
              "deletions": max(0, m - win),
            }
          )
      for i in range(start_rel, end_rel):
        text[i] = "X"
  best_by_start: dict[int, dict] = {}
  for hit in hits:
    prev = best_by_start.get(hit["start"])
    if prev is None or hit["edits"] < prev["edits"]:
      best_by_start[hit["start"]] = hit
  return list(best_by_start.values())


def seed_linker_candidates_sliding(
  pattern: str,
  seq: str,
  max_edits: int,
  max_indel: int,
  start_min: int = 0,
  start_max: int | None = None,
) -> list[dict]:
  """Sliding-window edit-distance linker search (legacy barcode_yyy style)."""
  m = len(pattern)
  n = len(seq)
  if m == 0 or n == 0:
    return []
  min_win = max(1, m - max_indel)
  max_win = m + max_indel
  if n < min_win:
    return []
  eff_min = max(0, start_min)
  max_start = n - min_win
  if max_start < eff_min:
    return []
  eff_max = max_start if start_max is None else min(max_start, start_max)
  if eff_max < eff_min:
    return []

  best_by_start: dict[int, dict] = {}
  for start in range(eff_min, eff_max + 1):
    local_best = None
    for win_len in range(min_win, max_win + 1):
      end = start + win_len
      if end > n:
        break
      window = seq[start:end]
      dist = lev(pattern, window, cutoff=max_edits)
      if dist > max_edits:
        continue
      indel = abs(win_len - m)
      if indel > max_indel:
        continue
      key = (dist, indel, win_len)
      if local_best is None or key < local_best[0]:
        ins = max(0, win_len - m)
        dele = max(0, m - win_len)
        local_best = (
          key,
          {
            "score": max_edits - dist + 1,
            "start": start,
            "end": end,
            "matches": m - dist,
            "edits": dist,
            "insertions": ins,
            "deletions": dele,
          },
        )
    if local_best is not None:
      hit = local_best[1]
      prev = best_by_start.get(start)
      if prev is None or hit["edits"] < prev["edits"]:
        best_by_start[start] = hit
  return list(best_by_start.values())


def resolve_seed_impl(requested: str | None = None) -> str:
  name = (requested or "auto").strip().lower()
  if name in ("", "auto"):
    return "edlib" if _HAS_EDLIB else "sliding"
  if name == "edlib":
    if not _HAS_EDLIB:
      raise RuntimeError("seed_impl=edlib requested but edlib is not installed")
    return "edlib"
  if name in ("sliding", "legacy"):
    return "sliding"
  raise ValueError(f"unknown seed_impl={requested!r}; use auto|edlib|sliding")


def seed_linker_candidates(
  pattern: str,
  seq: str,
  max_edits: int,
  max_indel: int,
  start_min: int = 0,
  start_max: int | None = None,
  *,
  impl: str = "auto",
) -> list[dict]:
  """Linker candidate search; ``impl``: auto|edlib|sliding."""
  resolved = resolve_seed_impl(impl)
  if resolved == "edlib":
    return seed_linker_candidates_edlib(
      pattern, seq, max_edits, max_indel, start_min=start_min, start_max=start_max
    )
  return seed_linker_candidates_sliding(
    pattern, seq, max_edits, max_indel, start_min=start_min, start_max=start_max
  )

def _cluster_seed_starts(seeds: list[dict], merge_bp: int = 8) -> list[dict]:
  """Keep best seed per nearby-start cluster to limit local SW calls."""
  if not seeds:
    return []
  ordered = sorted(seeds, key=lambda h: (h["start"], h["edits"], -h.get("score", 0)))
  clusters: list[dict] = []
  for hit in ordered:
    if clusters and hit["start"] - clusters[-1]["start"] <= merge_bp:
      prev = clusters[-1]
      if hit["edits"] < prev["edits"] or (
        hit["edits"] == prev["edits"] and hit.get("score", 0) > prev.get("score", 0)
      ):
        clusters[-1] = hit
    else:
      clusters.append(hit)
  return clusters


def seed_then_local_hits(
  pattern: str,
  seq: str,
  args: Args,
  *,
  start_min: int = 0,
  start_max: int | None = None,
  pad: int | None = None,
) -> list[dict]:
  """Seed with sliding-window ED, then refine each candidate with local SW.

  Avoids unbounded full-read Smith–Waterman while keeping SW scoring on the
  local window (results should closely match ``sw`` when the true hit is seeded).
  """
  seeds = seed_linker_candidates(
    pattern,
    seq,
    args.linker_edits,
    args.linker_indels,
    start_min=start_min,
    start_max=start_max,
    impl=args.seed_impl,
  )
  if not seeds:
    return []
  pad = args.seed_local_pad if pad is None else pad
  m = len(pattern)
  seen: dict[tuple[int, int], dict] = {}
  for seed in _cluster_seed_starts(seeds):
    lo = max(0, seed["start"] - pad)
    hi = min(len(seq), max(seed["end"], seed["start"] + m) + pad)
    if hi - lo < m:
      continue
    local = seq[lo:hi]
    for hit in sw_all_full_query_hits(pattern, local, impl=args.sw_impl):
      mapped = {
        **hit,
        "start": hit["start"] + lo,
        "end": hit["end"] + lo,
      }
      key = (mapped["start"], mapped["end"])
      prev = seen.get(key)
      if prev is None or mapped["score"] > prev["score"]:
        seen[key] = mapped
  return list(seen.values())


def _query_hits(pattern: str, seq: str, args: Args, *, start_min: int = 0, start_max: int | None = None) -> list[dict]:
  method = args.linker_method
  if method == "sw":
    # Legacy: SW over the provided ``seq`` slice (window or full).
    hits = sw_all_full_query_hits(pattern, seq, impl=args.sw_impl)
  elif method == "seed_then_local":
    hits = seed_then_local_hits(
      pattern, seq, args, start_min=start_min, start_max=start_max
    )
  else:
    hits = seed_linker_candidates(
      pattern,
      seq,
      args.linker_edits,
      args.linker_indels,
      start_min=start_min,
      start_max=start_max,
      impl=args.seed_impl,
    )
  return [h for h in hits if linker_ok(h, args)]


def structural_hits(
  seq: str,
  pairs: list[tuple[str, str, str]],
  args: Args,
  *,
  mode: str | None = None,
):
  """Find cassette hits.

  mode overrides args.search_mode for a single call:
  full_read | window (window_then_full is handled by callers).
  """
  cb = args.cb_len
  umi_len = args.umi_len
  polyt_window = args.polyt_window
  search_mode = mode or args.search_mode
  if search_mode == "window_then_full":
    search_mode = "window"
  search_seq = seq if search_mode == "full_read" else seq[: args.window]
  hits = []
  for name, linker_a, linker_b in pairs:
    a_hits = _query_hits(linker_a, search_seq, args, start_min=0, start_max=len(search_seq))
    for ah in a_hits:
      if ah["start"] < cb:
        continue
      if search_mode == "window" and ah["end"] > args.window:
        continue
      b_start = ah["end"]
      b_end = min(len(search_seq), b_start + cb + args.middle_slop + len(linker_b) + 4)
      b_region = search_seq[b_start:b_end]
      for bh_local in _query_hits(linker_b, b_region, args):
        bh = {
          **bh_local,
          "start": bh_local["start"] + b_start,
          "end": bh_local["end"] + b_start,
        }
        if search_mode == "window" and bh["end"] > args.window:
          continue
        if ah["edits"] + bh["edits"] > args.linker_total:
          continue
        mid = bh["start"] - ah["end"]
        if not (cb - args.middle_slop <= mid <= cb + args.middle_slop):
          continue
        cb1 = seq[ah["start"] - cb : ah["start"]]
        cb2 = seq[ah["end"] : bh["start"]]
        cb3 = seq[bh["end"] : bh["end"] + cb]
        sp = args.spacer_len
        spacer = seq[bh["end"] + cb : bh["end"] + cb + sp]
        umi = seq[bh["end"] + cb + sp : bh["end"] + cb + sp + umi_len]
        polyt = seq[bh["end"] + cb + sp + umi_len : bh["end"] + cb + sp + umi_len + polyt_window]
        if len(cb1) != cb or len(cb2) != cb or len(cb3) != cb or len(umi) != umi_len:
          continue
        polyt_t = polyt.count("T")
        cassette_start = ah["start"] - cb
        hits.append(
          {
            "pair": name,
            "a": ah,
            "b": bh,
            "cb1": cb1,
            "cb2": cb2,
            "cb3": cb3,
            "spacer": spacer,
            "umi": umi,
            "polyt": polyt,
            "polyt_t": polyt_t,
            "cassette_start": cassette_start,
            "structure_pass": polyt_t >= args.min_polyt,
            "search_scope": search_mode,
            "key": (
              polyt_t >= args.min_polyt,
              -(ah["edits"] + bh["edits"]),
              -abs(mid - cb),
              polyt_t,
              ah["score"] + bh["score"],
              -cassette_start,
            ),
          }
        )
  return hits


def match_cells(
  cbs: tuple[str, str, str],
  wl: WhitelistIndex,
  max_segment_ed: int = 2,
  max_total_ed: int = 5,
):
  """Match observed CB triplet to whitelist via near-segment inverted index (union).

  Same scoring/sort as full whitelist scan: (-support, total, -exact, maxd, cell_id).
  Union (not intersection) so tier2/tier3 one-/two-segment hits are retained.
  """
  near: list[dict[str, int]] = []
  for i, cb in enumerate(cbs):
    dmap: dict[str, int] = {}
    for x in wl.unique_segments[i]:
      distance = lev(cb, x, max_segment_ed)
      if distance <= max_segment_ed:
        dmap[x] = distance
    near.append(dmap)

  candidate_ids: set[int] = set()
  for i in range(3):
    inv = wl.inverted[i]
    for seg in near[i]:
      candidate_ids.update(inv.get(seg, ()))

  out = []
  sentinel = max_segment_ed + 1
  seg0, seg1, seg2 = wl.segments
  for rid in candidate_ids:
    x, y, z = seg0[rid], seg1[rid], seg2[rid]
    cell = wl.cells[rid]
    ds = (near[0].get(x, sentinel), near[1].get(y, sentinel), near[2].get(z, sentinel))
    support = sum(d <= max_segment_ed for d in ds)
    total = sum(d for d in ds if d <= max_segment_ed)
    if support and total <= max_total_ed:
      exact = sum(d == 0 for d in ds)
      maxd = max(d for d in ds if d <= max_segment_ed)
      out.append(((-support, total, -exact, maxd), cell, ds, support, total, exact, maxd))
  out.sort(key=lambda item: (item[0], item[1]))
  return out


def compare_orientation_hits(forward_hits: list[dict], rc_hits: list[dict], margin: int):
  if not forward_hits and not rc_hits:
    return None, "no_valid_linker_pair"
  best_forward = max(forward_hits, key=lambda h: h["key"]) if forward_hits else None
  best_rc = max(rc_hits, key=lambda h: h["key"]) if rc_hits else None
  if best_forward and best_rc:
    if best_forward["key"] == best_rc["key"]:
      forward_ties = sum(h["key"] == best_forward["key"] for h in forward_hits)
      rc_ties = sum(h["key"] == best_rc["key"] for h in rc_hits)
      if forward_ties > 1 or rc_ties > 1:
        return best_forward, "orientation_or_structure_ambiguous"
      return best_forward, "ambiguous_equal_orientation"
    if best_forward["key"] > best_rc["key"]:
      chosen, pool = best_forward, forward_hits
      label = "forward"
    else:
      chosen, pool = best_rc, rc_hits
      label = "reverse_complement"
    ties = sum(h["key"] == chosen["key"] for h in pool)
    if ties > 1:
      return chosen, "orientation_or_structure_ambiguous"
    chosen = {**chosen, "orientation": label}
    return chosen, "pass" if chosen["structure_pass"] else "polyt_fail"
  chosen_pool = forward_hits if best_forward else rc_hits
  chosen = max(chosen_pool, key=lambda h: h["key"])
  label = "forward" if best_forward else "reverse_complement"
  ties = sum(h["key"] == chosen["key"] for h in chosen_pool)
  if ties > 1:
    return {**chosen, "orientation": label}, "orientation_or_structure_ambiguous"
  chosen = {**chosen, "orientation": label}
  return chosen, "pass" if chosen["structure_pass"] else "polyt_fail"


def _structural_hits_both_ways(seq: str, pairs: list[tuple[str, str, str]], args: Args):
  """Linker search on seq and its RC (legacy dual-orientation path)."""
  if args.search_mode == "window_then_full":
    forward_hits = structural_hits(seq, pairs, args, mode="window")
    rc_hits = structural_hits(revcomp(seq), pairs, args, mode="window")
    fallback = False
    if not forward_hits and not rc_hits:
      fallback = True
      forward_hits = structural_hits(seq, pairs, args, mode="full_read")
      rc_hits = structural_hits(revcomp(seq), pairs, args, mode="full_read")
    return forward_hits, rc_hits, fallback
  return structural_hits(seq, pairs, args), structural_hits(revcomp(seq), pairs, args), False


def _structural_hits_oriented(seq: str, pairs: list[tuple[str, str, str]], args: Args):
  """Linker search only on already-oriented sequence: window, else full read."""
  if args.search_mode == "window_then_full":
    hits = structural_hits(seq, pairs, args, mode="window")
    fallback = False
    if not hits:
      fallback = True
      hits = structural_hits(seq, pairs, args, mode="full_read")
    return hits, fallback
  return structural_hits(seq, pairs, args), False


def process_one_read(
  read_id: str,
  seq: str,
  pairs: list[tuple[str, str, str]],
  args: Args,
  wl: WhitelistIndex,
  max_segment_ed: int,
  max_total_ed: int,
  ncols: int,
  quality: str = "",
  side_emit: SideEmitConfig | None = None,
):
  """Return (row, count_keys, unique_best_tuple_or_None, side_or_None)."""
  from .downstream_from_stage1 import (
    barcode_tag_from_stage_row,
    primer_presence_flags,
    trim_one_read,
    update_primer_counts,
  )

  counts_delta: Counter[str] = Counter()
  counts_delta["reads"] = 1
  side_emit = side_emit if side_emit and side_emit.enabled else None
  primer_counts: Counter[str] = Counter()
  has_illumina = has_ispcr = False
  ispcr_start_on_oriented: int | None = None
  ispcr_edits_hint: int | None = None

  # --- Orientation first: reuse primer hits for presence stats + trim ISPCR ---
  orient_flipped = False
  work_seq = seq
  ori = None
  if args.orient_method == "primer_pair":
    ori = orient_read_to_cdna(
      seq,
      primer_5=args.orient_primer_5,
      primer_3=args.orient_primer_3,
      primer_5_name=args.orient_primer_5_name,
      primer_3_name=args.orient_primer_3_name,
      config_string=args.orient_config,
      max_edits=args.orient_max_edits,
      end_window=args.orient_end_window,
    )
    has_illumina = bool(ori.has_illumina)
    has_ispcr = bool(ori.has_ispcr)
    if ori.status in ("plus", "minus") and "ISPCR" in (ori.right_primer or ""):
      if ori.right_start >= 0:
        ispcr_start_on_oriented = ori.right_start
        ispcr_edits_hint = ori.right_edits
    if ori.status == "plus":
      counts_delta["primer_orient_plus"] = 1
      work_seq = ori.seq
      orient_flipped = False
    elif ori.status == "minus":
      counts_delta["primer_orient_minus"] = 1
      work_seq = ori.seq
      orient_flipped = True
    else:
      counts_delta["primer_orient_fail"] = 1

  if side_emit is not None and ori is None:
    # Legacy orientation path: still need a one-shot end-window primer scan.
    has_illumina, has_ispcr = primer_presence_flags(
      seq,
      primer_5=side_emit.primer_5,
      primer_3=side_emit.primer_3,
      max_edits=side_emit.primer_max_edits,
      end_window=side_emit.primer_end_window,
    )

  def _side(structure_status: str = "", row_dict: dict | None = None):
    if side_emit is None:
      return None
    update_primer_counts(
      primer_counts,
      has_illumina=has_illumina,
      has_ispcr=has_ispcr,
      structure_status=structure_status,
    )
    tag = {
      "read_id": read_id,
      "CR": "",
      "CY": "",
      "UY": "",
      "CB": "",
      "CB_confidence": "",
      "tier": "",
      "correction_source": "unresolved",
      "raw_candidate_cell": "",
      "raw_candidate_status": "",
    }
    trim_row: dict = {"read_id": read_id, "status": "skipped_not_structure_pass"}
    trimmed = None
    if row_dict is not None and quality:
      tag, tag_delta = barcode_tag_from_stage_row(row_dict, quality)
      counts_delta.update(Counter({k: v for k, v in tag_delta.items() if k != "reads"}))
      if structure_status == "pass":
        trim_row, trimmed, trim_delta = trim_one_read(
          row_dict,
          seq,
          quality,
          cdna_orientation=side_emit.cdna_orientation,
          min_trimmed_length=side_emit.min_trimmed_length,
          primer_3=side_emit.primer_3,
          primer_3_max_edits=side_emit.primer_max_edits,
          primer_3_end_window=side_emit.primer_end_window,
          ispcr_start_on_oriented=ispcr_start_on_oriented,
          ispcr_edits_hint=ispcr_edits_hint,
        )
        counts_delta.update(Counter({k: v for k, v in trim_delta.items() if k != "reads"}))
    return {
      "primer_counts": primer_counts,
      "tag": tag,
      "trim_row": trim_row,
      "trimmed": trimmed,
    }

  if args.orient_method == "primer_pair" and counts_delta.get("primer_orient_fail", 0):
    if not args.orient_fallback_linker:
      return (
        _fail_row(read_id, "primer_orient_fail", ncols, ori),
        counts_delta,
        None,
        _side(""),
      )

  if args.orient_method == "primer_pair" and counts_delta.get("primer_orient_fail", 0) == 0:
    # Already unified to Illumina→ISPCR; only search this strand for cassette.
    forward_hits, win_fb = _structural_hits_oriented(work_seq, pairs, args)
    if win_fb:
      counts_delta["window_miss_full_fallback"] = 1
    rc_hits = []
    for hit in forward_hits:
      hit["orientation"] = "reverse_complement" if orient_flipped else "forward"
    chosen, status = compare_orientation_hits(forward_hits, rc_hits, args.orientation_margin)
    # compare_orientation_hits labels sole pool as "forward"; restore raw-FASTQ relative orient.
    if chosen is not None:
      chosen = {
        **chosen,
        "orientation": "reverse_complement" if orient_flipped else "forward",
      }
  else:
    # Legacy: decide orientation by linker hits on both strands of the raw read.
    forward_hits, rc_hits, win_fb = _structural_hits_both_ways(seq, pairs, args)
    if win_fb:
      counts_delta["window_miss_full_fallback"] = 1
    for hit in forward_hits:
      hit["orientation"] = "forward"
    for hit in rc_hits:
      hit["orientation"] = "reverse_complement"
    chosen, status = compare_orientation_hits(forward_hits, rc_hits, args.orientation_margin)

  if chosen is None:
    counts_delta["no_linker_pair"] = 1
    return (
      _fail_row(read_id, "no_valid_linker_pair", ncols, ori),
      counts_delta,
      None,
      _side(""),
    )

  if status == "orientation_or_structure_ambiguous":
    counts_delta["orientation_or_structure_ambiguous"] = 1
    structure_status = "ambiguous"
  elif status == "ambiguous_equal_orientation":
    counts_delta["orientation_or_structure_ambiguous"] = 1
    structure_status = "ambiguous"
  elif status == "polyt_fail":
    counts_delta["polyt_fail"] = 1
    structure_status = "fail"
  else:
    counts_delta["structure_pass"] = 1
    structure_status = "pass"

  cand = (
    match_cells(
      (chosen["cb1"], chosen["cb2"], chosen["cb3"]),
      wl,
      max_segment_ed,
      max_total_ed,
    )
    if structure_status == "pass"
    else []
  )
  unique_best = None
  if cand:
    signature = cand[0][0]
    tie_count = sum(item[0] == signature for item in cand)
    best = cand[0]
    tier = {3: "tier1", 2: "tier2", 1: "tier3"}[best[3]]
    counts_delta[tier] = 1
    counts_delta["any_barcode_candidate"] = 1
    reason = "unique_best" if tie_count == 1 else "best_barcode_tie"
    counts_delta[reason] = 1
    best_cell = best[1]
    ds = best[2]
    support, total, exact = best[3], best[4], best[5]
    if reason == "unique_best" and tier == "tier1":
      # Same 3-segment form as ref_barcode / CR: cb1_cb2_cb3
      unique_best = (
        read_id,
        f"{chosen['cb1']}_{chosen['cb2']}_{chosen['cb3']}",
        str(best_cell),
        str(chosen["umi"]),
        str(total),
      )
  else:
    tier = "none"
    best_cell = ""
    ds = ("", "", "")
    support = total = exact = tie_count = 0
    reason = "no_filtered_barcode_candidate"
    counts_delta[reason] = 1

  row = [
    read_id,
    chosen.get("orientation", ""),
    chosen["pair"],
    chosen["cassette_start"],
    chosen["a"]["start"],
    chosen["a"]["end"],
    chosen["b"]["start"],
    chosen["b"]["end"],
    chosen["a"]["edits"],
    chosen["b"]["edits"],
    chosen["cb1"],
    chosen["cb2"],
    chosen["cb3"],
    chosen["umi"],
    chosen["polyt_t"],
    structure_status,
    tier,
    best_cell,
    *ds,
    support,
    total,
    exact,
    tie_count,
    len(cand),
    reason,
  ] + _primer_field_values(ori)
  row_dict = {
    "read_id": read_id,
    "orientation": chosen.get("orientation", ""),
    "a_start": chosen["a"]["start"],
    "a_end": chosen["a"]["end"],
    "b_start": chosen["b"]["start"],
    "b_end": chosen["b"]["end"],
    "cb1": chosen["cb1"],
    "cb2": chosen["cb2"],
    "cb3": chosen["cb3"],
    "umi": chosen["umi"],
    "structure_status": structure_status,
    "tier": tier,
    "best_cell": best_cell,
    "reason": reason,
  }
  return row, counts_delta, unique_best, _side(structure_status, row_dict)


# Multiprocessing worker globals (set in pool initializer)
_W_PAIRS = None
_W_ARGS = None
_W_WL = None
_W_MAX_SEG = 2
_W_MAX_TOT = 5
_W_NCOLS = 34
_W_SIDE = None


def _init_worker(pairs, args, wl, max_segment_ed, max_total_ed, ncols, side_emit=None):
  global _W_PAIRS, _W_ARGS, _W_WL, _W_MAX_SEG, _W_MAX_TOT, _W_NCOLS, _W_SIDE
  _W_PAIRS = pairs
  _W_ARGS = args
  _W_WL = wl
  _W_MAX_SEG = max_segment_ed
  _W_MAX_TOT = max_total_ed
  _W_NCOLS = ncols
  _W_SIDE = side_emit


def _worker_task(item):
  read_id, seq, quality = item
  return process_one_read(
    read_id,
    seq,
    _W_PAIRS,
    _W_ARGS,
    _W_WL,
    _W_MAX_SEG,
    _W_MAX_TOT,
    _W_NCOLS,
    quality=quality,
    side_emit=_W_SIDE,
  )


def main():
  parser = argparse.ArgumentParser(description="TGS stage-1 fuzzy barcode matching")
  parser.add_argument("--tgs", required=True)
  parser.add_argument("--barcodes", required=True)
  parser.add_argument("--config", required=True)
  parser.add_argument("--output-prefix", required=True)
  parser.add_argument("--sample-name", default="unknown")
  parser.add_argument("--limit", type=int, default=1000)
  parser.add_argument(
    "--search-mode",
    choices=("full_read", "window", "window_then_full"),
    default="window_then_full",
    help="window=first N bp; full_read=entire read; window_then_full=window first, full_read only if no hit (default)",
  )
  parser.add_argument(
    "--window",
    type=int,
    default=120,
    help="Search window (bp) for window / window_then_full",
  )
  parser.add_argument(
    "--linker-method",
    choices=("seed", "sw", "seed_then_local"),
    default="seed_then_local",
    help=(
      "seed_then_local=seed candidates then local-window SW (default/production); "
      "sw=full-slice Smith-Waterman; "
      "seed=sliding-window edit distance only"
    ),
  )
  parser.add_argument(
    "--seed-local-pad",
    type=int,
    default=24,
    help="With seed_then_local: bp pad around each seed for local SW (default 24)",
  )
  parser.add_argument(
    "--sw-impl",
    choices=("auto", "python", "c", "parasail"),
    default="c",
    help=(
      "Local SW backend (default c=exact linear-gap C); "
      "auto=c if buildable else python; "
      "parasail=SIMD affine (not bit-identical)"
    ),
  )
  parser.add_argument(
    "--seed-impl",
    choices=("auto", "edlib", "sliding"),
    default="edlib",
    help=(
      "Linker seed search (default edlib=Myers bit-parallel); "
      "auto=edlib if installed else sliding; sliding=legacy window ED"
    ),
  )
  parser.add_argument("--processes", type=int, default=1, help="Parallel workers (>1 enables multiprocessing)")
  parser.add_argument(
    "--chunksize",
    type=int,
    default=200,
    help="multiprocessing imap chunksize (small tests: 10–20; full runs: 100–500)",
  )
  parser.add_argument(
    "--gzip-level",
    type=int,
    default=1,
    choices=range(1, 10),
    help="Detail TSV gzip compresslevel (1=fast; 6=default zlib)",
  )
  parser.add_argument("--linker-edits", type=int, default=DEFAULT_LINKER_EDITS)
  parser.add_argument("--linker-total", type=int, default=DEFAULT_LINKER_TOTAL_EDITS)
  parser.add_argument("--linker-indels", type=int, default=DEFAULT_LINKER_INDELS)
  parser.add_argument("--middle-slop", type=int, default=3)
  parser.add_argument("--min-polyt", type=int, default=6)
  parser.add_argument("--orientation-margin", type=int, default=0)
  parser.add_argument("--max-segment-ed", type=int, default=2, help="Per-segment edit distance cap")
  parser.add_argument("--max-total-ed", type=int, default=5, help="Total edit distance cap across supported segments")
  parser.add_argument(
    "--unique-best-tsv",
    default="",
    help="Immediate unique_best table (default: {output-prefix}.unique_best.tsv).",
  )
  parser.add_argument(
    "--emit-downstream",
    action="store_true",
    help="Single-pass: also write barcode_tags, trimmed FASTQ, trim TSV, primer summary",
  )
  parser.add_argument("--barcode-tags-tsv", default="", help="With --emit-downstream")
  parser.add_argument("--trimmed-fastq", default="", help="With --emit-downstream")
  parser.add_argument("--trim-tsv", default="", help="With --emit-downstream")
  parser.add_argument("--primer-json", default="", help="With --emit-downstream")
  parser.add_argument(
    "--cdna-orientation",
    choices=("polya_sense", "polyt_5prime"),
    default="polya_sense",
  )
  parser.add_argument("--min-trimmed-length", type=int, default=50)
  parser.add_argument("--no-progress", action="store_true", help="Disable stderr progress bar")
  cli = parser.parse_args()

  cfg = json.load(open(cli.config))
  pattern = cfg.get("pattern") or {}
  cb_lengths = pattern.get("cb_lengths") or [8, 8, 8]
  if len(cb_lengths) != 3 or len(set(cb_lengths)) != 1:
    raise SystemExit(f"unsupported cb_lengths={cb_lengths}; require three equal lengths")
  cb_len = int(cb_lengths[0])
  spacer_len = int(pattern.get("spacer_length", 1))
  umi_len = int(pattern.get("umi_length", 12))
  polyt_window = int(pattern.get("polyt_window", 18))
  orient = load_orientation_from_config(cfg)
  from .sw_backend import resolve_sw_impl

  sw_impl = resolve_sw_impl(cli.sw_impl)
  seed_impl = resolve_seed_impl(cli.seed_impl)
  args = Args(
    search_mode=cli.search_mode,
    window=cli.window,
    linker_edits=cli.linker_edits,
    linker_total=cli.linker_total,
    linker_indels=cli.linker_indels,
    middle_slop=cli.middle_slop,
    min_polyt=cli.min_polyt,
    orientation_margin=cli.orientation_margin,
    cb_len=cb_len,
    spacer_len=spacer_len,
    umi_len=umi_len,
    polyt_window=polyt_window,
    linker_method=cli.linker_method,
    seed_local_pad=cli.seed_local_pad,
    seed_impl=seed_impl,
    sw_impl=sw_impl,
    orient_method=orient["method"],
    orient_primer_5=orient["primer_5"],
    orient_primer_3=orient["primer_3"],
    orient_primer_5_name=orient["primer_5_name"],
    orient_primer_3_name=orient["primer_3_name"],
    orient_config=orient["config"],
    orient_max_edits=orient["max_edits"],
    orient_end_window=orient["end_window"],
    orient_fallback_linker=orient["fallback_linker"],
  )
  pairs = [(x["name"], x["a"], x["b"]) for x in cfg["linker_pairs"]]
  whitelist = load_whitelist(cli.barcodes, cb_len=cb_len)
  wl_stats = getattr(load_whitelist, "last_stats", {})
  wl = build_whitelist_index(whitelist)

  cols = [
    "read_id", "orientation", "linker_pair", "cassette_start",
    "a_start", "a_end", "b_start", "b_end", "a_edits", "b_edits",
    "cb1", "cb2", "cb3", "umi", "polyt_t", "structure_status", "tier", "best_cell",
    "d1", "d2", "d3", "support_segments", "total_supported_distance",
    "exact_segments", "best_tie_count", "candidate_count", "reason",
    *PRIMER_EXTRA_COLS,
  ]
  counts: Counter[str] = Counter()
  t0 = time.time()

  unique_best_path = cli.unique_best_tsv or (cli.output_prefix + ".unique_best.tsv")
  Path(unique_best_path).parent.mkdir(parents=True, exist_ok=True)
  unique_best_cols = ["read_id", "barcode", "ref_barcode", "raw_UMI", "edit_distance"]
  unique_best_partial = unique_best_path + ".partial"
  out_tsv = cli.output_prefix + ".tsv.gz"
  out_tsv_partial = out_tsv + ".partial"
  unique_flush_every = 10_000
  unique_written = 0

  side_emit = None
  tags_path = tags_partial = trim_fq_path = trim_fq_partial = trim_tsv_path = trim_tsv_partial = ""
  primer_json_path = ""
  primer_counts: Counter[str] = Counter()
  if cli.emit_downstream:
    from .downstream_from_stage1 import BARCODE_TAG_FIELDS, TRIM_TSV_FIELDS

    trim_cfg = cfg.get("trim") or {}
    cdna_orientation = str(trim_cfg.get("cdna_orientation") or cli.cdna_orientation)
    side_emit = SideEmitConfig(
      enabled=True,
      cdna_orientation=cdna_orientation,
      min_trimmed_length=int(cli.min_trimmed_length),
      primer_3=args.orient_primer_3,
      primer_5=args.orient_primer_5,
      primer_max_edits=args.orient_max_edits,
      primer_end_window=args.orient_end_window,
    )
    tags_path = cli.barcode_tags_tsv or (cli.output_prefix + ".barcode_tags.tsv")
    trim_fq_path = cli.trimmed_fastq or (cli.output_prefix + ".trimmed.fq.gz")
    trim_tsv_path = cli.trim_tsv or (cli.output_prefix + ".trim.tsv")
    primer_json_path = cli.primer_json or (cli.output_prefix + ".primer_presence.summary.json")
    tags_partial = tags_path + ".partial"
    trim_fq_partial = trim_fq_path + ".partial"
    trim_tsv_partial = trim_tsv_path + ".partial"
    for p in (tags_path, trim_fq_path, trim_tsv_path, primer_json_path):
      Path(p).parent.mkdir(parents=True, exist_ok=True)

  total_hint = cli.limit if cli.limit and cli.limit > 0 else None
  n_proc = max(1, int(cli.processes))
  chunksize = max(1, int(cli.chunksize))
  pbar = progress(
    total=total_hint,
    desc=f"stage1[{cli.linker_method}/{cli.search_mode}/p={n_proc}]",
    unit="read",
    disable=cli.no_progress,
    mininterval=1.0,
  )

  unique_best_handle = open(unique_best_partial, "w", encoding="utf-8")
  unique_best_handle.write("\t".join(unique_best_cols) + "\n")
  tags_handle = trim_fq_handle = trim_tsv_writer = None
  detail_sha256 = None
  finished_ok = False

  try:
    if side_emit is not None:
      from .downstream_from_stage1 import BARCODE_TAG_FIELDS, TRIM_TSV_FIELDS

      tags_handle = open(tags_partial, "w", newline="", encoding="utf-8")
      tags_writer = csv.DictWriter(tags_handle, fieldnames=BARCODE_TAG_FIELDS, delimiter="\t")
      tags_writer.writeheader()
      if trim_fq_path.endswith(".gz"):
        trim_fq_handle = open_gzip_text(
          trim_fq_partial, "wt", compresslevel=int(cli.gzip_level)
        )
      else:
        trim_fq_handle = open(trim_fq_partial, "w", encoding="utf-8")
      trim_tsv_handle = open(trim_tsv_partial, "w", newline="", encoding="utf-8")
      trim_tsv_writer = csv.DictWriter(
        trim_tsv_handle, fieldnames=TRIM_TSV_FIELDS, delimiter="\t", extrasaction="ignore"
      )
      trim_tsv_writer.writeheader()
    else:
      tags_writer = None
      trim_tsv_handle = None

    with open_gzip_text(
      out_tsv_partial, "wt", encoding="utf-8", compresslevel=int(cli.gzip_level)
    ) as raw_detail:
      detail_handle = IncrementalUtf8Sha256(raw_detail)
      detail_handle.write("\t".join(cols) + "\n")

      def _consume(result):
        nonlocal unique_written
        row, delta, ub, side = result
        detail_handle.write("\t".join(map(str, row)) + "\n")
        counts.update(delta)
        if ub is not None:
          unique_best_handle.write("\t".join(ub) + "\n")
          unique_written += 1
          if unique_written % unique_flush_every == 0:
            unique_best_handle.flush()
        if side is not None:
          primer_counts.update(side.get("primer_counts") or {})
          if tags_writer is not None and side.get("tag") is not None:
            tags_writer.writerow(side["tag"])
          if trim_tsv_writer is not None and side.get("trim_row") is not None:
            trim_tsv_writer.writerow(side["trim_row"])
          if trim_fq_handle is not None and side.get("trimmed") is not None:
            tseq, tqual = side["trimmed"]
            rid = row[0]
            trim_fq_handle.write(f"@{rid}\n{tseq}\n+\n{tqual}\n")
        pbar.set_postfix_str(
          f"pass={counts.get('structure_pass', 0)} unique={counts.get('unique_best', 0)} "
          f"tier1={counts.get('tier1', 0)}",
          refresh=False,
        )
        pbar.update(1)

      if n_proc == 1:
        for read_id, seq, quality in fastq(cli.tgs, cli.limit):
          _consume(
            process_one_read(
              read_id, seq, pairs, args, wl,
              cli.max_segment_ed, cli.max_total_ed, len(cols),
              quality=quality,
              side_emit=side_emit,
            )
          )
      else:
        tasks = ((read_id, seq, quality) for read_id, seq, quality in fastq(cli.tgs, cli.limit))
        with mp.Pool(
          processes=n_proc,
          initializer=_init_worker,
          initargs=(pairs, args, wl, cli.max_segment_ed, cli.max_total_ed, len(cols), side_emit),
        ) as pool:
          for result in pool.imap(_worker_task, tasks, chunksize=chunksize):
            _consume(result)
      detail_sha256 = detail_handle.hexdigest()
    finished_ok = True
  finally:
    pbar.close()
    unique_best_handle.close()
    if tags_handle is not None:
      tags_handle.close()
    if trim_fq_handle is not None:
      trim_fq_handle.close()
    if trim_tsv_handle is not None:
      trim_tsv_handle.close()

  if not finished_ok:
    raise SystemExit(
      f"stage1 aborted; partial outputs left at {out_tsv_partial} and {unique_best_partial}"
    )

  os.replace(out_tsv_partial, out_tsv)
  os.replace(unique_best_partial, unique_best_path)
  if side_emit is not None:
    os.replace(tags_partial, tags_path)
    os.replace(trim_fq_partial, trim_fq_path)
    os.replace(trim_tsv_partial, trim_tsv_path)
    n = primer_counts.get("input_reads") or 1
    sp = primer_counts.get("structure_pass") or 1
    primer_summary = {
      "status": "ANALYZED_EXPLORATORY",
      "scope": "primer_presence_from_stage1_single_pass",
      "counts": dict(primer_counts),
      "rates_denominator_all_reads": {
        "frac_has_ispcr": primer_counts.get("has_ispcr", 0) / n,
        "frac_has_illumina": primer_counts.get("has_illumina", 0) / n,
        "frac_has_both_primers": primer_counts.get("has_both_primers", 0) / n,
        "frac_structure_pass_has_ispcr": primer_counts.get("structure_pass_has_ispcr", 0) / sp,
      },
      "parameters": {
        "primer_5": args.orient_primer_5,
        "primer_3": args.orient_primer_3,
        "max_edits": args.orient_max_edits,
        "end_window": args.orient_end_window,
        "limit": cli.limit or None,
      },
    }
    with open(primer_json_path, "w", encoding="utf-8") as handle:
      json.dump(primer_summary, handle, ensure_ascii=False, indent=2)

  summary = {
    "status": "ANALYZED_EXPLORATORY",
    "scope": "first_stage_only_no_ngs_read_scan",
    "sample": cli.sample_name,
    "sampling": "sequential_first_N_from_fastq",
    "method": f"stage1_{cli.linker_method}_{cli.search_mode}_orient-{args.orient_method}_p{n_proc}",
    "input_reads": counts["reads"],
    "filtered_whitelist_cells": len(wl),
    "filtered_whitelist_parsed": wl_stats.get("n_parsed", len(wl)),
    "filtered_whitelist_duplicates_removed": wl_stats.get("n_duplicates_removed", 0),
    "cb_len": cb_len,
    "umi_len": umi_len,
    "fast_levenshtein": _HAS_FAST_LEV,
    "emit_downstream": bool(side_emit),
    "downstream_outputs": {
      "barcode_tags_tsv": tags_path or None,
      "trimmed_fastq": trim_fq_path or None,
      "trim_tsv": trim_tsv_path or None,
      "primer_json": primer_json_path or None,
    } if side_emit else None,
    "orientation": {
      "method": args.orient_method,
      "primer_5": args.orient_primer_5,
      "primer_3": args.orient_primer_3,
      "config": args.orient_config,
      "max_edits": args.orient_max_edits,
      "end_window": args.orient_end_window,
      "fallback_linker": args.orient_fallback_linker,
    },
    "parameters": vars(cli),
    "unique_best_tsv": unique_best_path,
    "unique_best_columns": unique_best_cols,
    "smith_waterman": {
      "match": 2,
      "mismatch": -2,
      "gap": -3,
      "require_full_query_coverage": True,
      "enumerate_all_hits": True,
      "impl": sw_impl,
      "impl_requested": cli.sw_impl,
      "used": cli.linker_method in ("sw", "seed_then_local"),
      "local_only": cli.linker_method == "seed_then_local",
      "seed_local_pad": cli.seed_local_pad if cli.linker_method == "seed_then_local" else None,
      "seed_impl": seed_impl if cli.linker_method in ("seed", "seed_then_local") else None,
      "seed_impl_requested": cli.seed_impl if cli.linker_method in ("seed", "seed_then_local") else None,
      "edlib_available": _HAS_EDLIB,
    },
    "counts": dict(counts),
    "rates_denominator_all_reads": {
      key: round(value / counts["reads"], 6) for key, value in counts.items() if key != "reads"
    },
    "runtime_seconds": round(time.time() - t0, 3),
  }
  summary["detail_sha256"] = detail_sha256
  summary["detail_sha256_method"] = "incremental_utf8_while_gzip_write"
  summary["gzip_backend"] = gzip_backend()
  summary_path = cli.output_prefix + ".summary.json"
  with open(summary_path, "w", encoding="utf-8") as handle:
    json.dump(summary, handle, ensure_ascii=False, indent=2)
  print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
  main()
