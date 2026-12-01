"""pychopper-style full-length cDNA orientation via end-primer pair configs.

Biological target orientation (CROP / Singleron ONT):
  5' Illumina/R1 → cassette → UMI → polyT → cDNA → 3' ISPCR

Default config (same grammar as pychopper):
  +:Illumina,-ISPCR | -:ISPCR,-Illumina
"""

from __future__ import annotations

from dataclasses import dataclass

RC = str.maketrans("ACGTN", "TGCAN")

DEFAULT_PRIMER_5 = "TCCCTACACGACGCTCTTCCGATCT"  # Illumina / R1
DEFAULT_PRIMER_3 = "AAGCAGTGGTATCAACGCAGAGT"  # ISPCR core
DEFAULT_CONFIG = "+:Illumina,-ISPCR|-:ISPCR,-Illumina"


def revcomp(seq: str) -> str:
  return seq.translate(RC)[::-1]


try:
  from rapidfuzz.distance import Levenshtein as _RFLev

  def _distance(a: str, b: str, cutoff: int) -> int:
    d = _RFLev.distance(a, b, score_cutoff=cutoff)
    return cutoff + 1 if d is None or d > cutoff else int(d)
except ImportError:
  def _distance(a: str, b: str, cutoff: int) -> int:
    if a == b:
      return 0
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


def parse_config_string(s: str) -> dict[tuple[str, str], str]:
  """Parse '+:A,-B|-:B,-A' into {(left,right): strand}."""
  out: dict[tuple[str, str], str] = {}
  for token in s.strip().split("|"):
    token = token.strip()
    if not token:
      continue
    strand, pair = token.split(":", 1)
    strand = strand.strip()
    if strand not in ("+", "-"):
      raise ValueError(f"invalid strand in orientation config: {token}")
    left, right = [x.strip() for x in pair.split(",")]
    out[(left, right)] = strand
  return out


@dataclass(frozen=True)
class PrimerHit:
  name: str
  start: int
  end: int
  edits: int


@dataclass(frozen=True)
class OrientResult:
  seq: str
  """Sequence in unified cDNA orientation (5' Illumina → 3' ISPCR)."""
  flipped: bool
  """True if raw FASTQ was reverse-complemented."""
  status: str
  """plus | minus | fail"""
  left_primer: str = ""
  right_primer: str = ""
  left_edits: int = -1
  right_edits: int = -1
  left_start: int = -1
  left_end: int = -1
  right_start: int = -1
  right_end: int = -1
  """Primer spans on ``seq`` (oriented / working strand), -1 if unknown."""
  has_illumina: bool = False
  has_ispcr: bool = False
  """Presence of either orientation of each motif in end-window search (raw read)."""


def _best_hit_in_region(pattern: str, seq: str, start0: int, end0: int, max_edits: int) -> PrimerHit | None:
  m = len(pattern)
  if m == 0 or end0 - start0 < m:
    return None
  best: PrimerHit | None = None
  # allow small indels via window length sweep ±2
  for start in range(start0, max(start0, end0 - m + 1) + 1):
    for win in range(max(1, m - 2), m + 3):
      end = start + win
      if end > end0:
        break
      d = _distance(pattern, seq[start:end], max_edits)
      if d > max_edits:
        continue
      if best is None or d < best.edits or (d == best.edits and start < best.start):
        best = PrimerHit(name="", start=start, end=end, edits=d)
  return best


def find_primer_hits(
  seq: str,
  primers: dict[str, str],
  *,
  max_edits: int = 3,
  end_window: int = 150,
) -> list[PrimerHit]:
  """Search each primer (and caller-supplied RC names) near both read ends."""
  n = len(seq)
  if n == 0:
    return []
  w = max(end_window, max(len(p) for p in primers.values()) + 8)
  regions = [(0, min(n, w))]
  if n > w:
    regions.append((max(0, n - w), n))
  hits: list[PrimerHit] = []
  for name, pattern in primers.items():
    local_best: PrimerHit | None = None
    for a, b in regions:
      hit = _best_hit_in_region(pattern, seq, a, b, max_edits)
      if hit is None:
        continue
      cand = PrimerHit(name=name, start=hit.start, end=hit.end, edits=hit.edits)
      if local_best is None or cand.edits < local_best.edits:
        local_best = cand
    if local_best is not None:
      hits.append(local_best)
  hits.sort(key=lambda h: (h.start, h.end))
  return hits


def choose_strand_from_hits(
  hits: list[PrimerHit],
  config: dict[tuple[str, str], str],
) -> tuple[str, PrimerHit, PrimerHit] | None:
  """Pick best adjacent primer pair matching config; return strand and the two hits."""
  best = None  # (edits_sum, insert_len, strand, left, right)
  for i, left in enumerate(hits):
    for right in hits[i + 1 :]:
      key = (left.name, right.name)
      if key not in config:
        continue
      if right.start < left.end:
        continue
      edits = left.edits + right.edits
      insert = right.start - left.end
      cand = (edits, -insert, config[key], left, right)
      if best is None or cand[:2] < best[:2]:
        best = cand
  if best is None:
    return None
  return best[2], best[3], best[4]


def _map_span_to_oriented(start: int, end: int, n: int, flipped: bool) -> tuple[int, int]:
  if not flipped:
    return start, end
  return n - end, n - start


def _primer_presence_from_hits(
  hits: list[PrimerHit],
  primer_5_name: str,
  primer_3_name: str,
) -> tuple[bool, bool]:
  illumina_names = {primer_5_name, f"-{primer_5_name}"}
  ispcr_names = {primer_3_name, f"-{primer_3_name}"}
  has_illumina = any(h.name in illumina_names for h in hits)
  has_ispcr = any(h.name in ispcr_names for h in hits)
  return has_illumina, has_ispcr


def orient_read_to_cdna(
  seq: str,
  *,
  primer_5: str = DEFAULT_PRIMER_5,
  primer_3: str = DEFAULT_PRIMER_3,
  primer_5_name: str = "Illumina",
  primer_3_name: str = "ISPCR",
  config_string: str = DEFAULT_CONFIG,
  max_edits: int = 3,
  end_window: int = 150,
) -> OrientResult:
  """Orient raw read to unified full-length cDNA direction.

  Returns OrientResult.seq already in + orientation when status is plus/minus.
  status=fail means primers could not decide; caller should fall back.

  Primer presence flags and oriented coordinates are filled so downstream
  (primer-stats / trim ISPCR clip) can skip a second end-window search.
  """
  seq = seq.upper()
  n = len(seq)
  primers = {
    primer_5_name: primer_5,
    f"-{primer_3_name}": revcomp(primer_3),
    primer_3_name: primer_3,
    f"-{primer_5_name}": revcomp(primer_5),
  }
  config = parse_config_string(config_string)
  hits = find_primer_hits(seq, primers, max_edits=max_edits, end_window=end_window)
  has_illumina, has_ispcr = _primer_presence_from_hits(hits, primer_5_name, primer_3_name)
  chosen = choose_strand_from_hits(hits, config)
  if chosen is None:
    return OrientResult(
      seq=seq,
      flipped=False,
      status="fail",
      has_illumina=has_illumina,
      has_ispcr=has_ispcr,
    )
  strand, left, right = chosen
  flipped = strand == "-"
  out_seq = revcomp(seq) if flipped else seq
  ls, le = _map_span_to_oriented(left.start, left.end, n, flipped)
  rs, re_ = _map_span_to_oriented(right.start, right.end, n, flipped)
  return OrientResult(
    seq=out_seq,
    flipped=flipped,
    status="minus" if flipped else "plus",
    left_primer=left.name,
    right_primer=right.name,
    left_edits=left.edits,
    right_edits=right.edits,
    left_start=ls,
    left_end=le,
    right_start=rs,
    right_end=re_,
    has_illumina=has_illumina,
    has_ispcr=has_ispcr,
  )


def load_orientation_from_config(cfg: dict) -> dict:
  """Read optional top-level 'orientation' block from sample JSON."""
  block = cfg.get("orientation") or {}
  if not isinstance(block, dict):
    block = {}
  method = str(block.get("method", "primer_pair"))
  return {
    "method": method,
    "primer_5": str(block.get("primer_5") or block.get("pcr_front") or DEFAULT_PRIMER_5),
    "primer_3": str(block.get("primer_3") or block.get("pcr_rear_ispcr_core") or DEFAULT_PRIMER_3),
    "primer_5_name": str(block.get("primer_5_name") or "Illumina"),
    "primer_3_name": str(block.get("primer_3_name") or "ISPCR"),
    "config": str(block.get("config") or DEFAULT_CONFIG),
    "max_edits": int(block.get("max_edits", 3)),
    "end_window": int(block.get("end_window", 150)),
    "fallback_linker": bool(block.get("fallback_linker", True)),
  }
