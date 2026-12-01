"""Accelerated Smith–Waterman backends for stage-1 linker refine.

Python reference (linear gap, full-query hits) lives in ``tgs_barcode_stage1``.
This module provides:

- ``c``: exact same linear-gap DP via a small C shared library (auto-vectorized
  with ``-O3``). Preferred when identity with Python is required.
- ``parasail``: parasail SIMD local SW (affine gaps). Fast, but **not** identical
  to the linear-gap full-query enumerator — use only for experiments.

Stock parasail cannot reproduce the Python algorithm: it uses affine gaps and
returns a single best local alignment that often does not consume the full query.
"""
from __future__ import annotations

import ctypes
import os
import subprocess
import sys
from functools import lru_cache
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_SRC = _HERE / "_sw_linear.c"
_SO = _HERE / f"_sw_linear{sys.version_info.major}{sys.version_info.minor}.so"

_MAX_HITS = 256


class _SwHit(ctypes.Structure):
  _fields_ = [
    ("score", ctypes.c_int),
    ("start", ctypes.c_int),
    ("end", ctypes.c_int),
    ("matches", ctypes.c_int),
    ("mismatches", ctypes.c_int),
    ("insertions", ctypes.c_int),
    ("deletions", ctypes.c_int),
  ]


def _compile_c_backend() -> Path | None:
  if not _SRC.is_file():
    return None
  if _SO.is_file() and _SO.stat().st_mtime >= _SRC.stat().st_mtime and _SO.stat().st_size > 0:
    return _SO
  # Atomic compile: write tmp then rename to avoid multi-process "file too short".
  tmp = _SO.with_suffix(_SO.suffix + f".tmp.{os.getpid()}")
  cmd = [
    "gcc",
    "-O3",
    "-fPIC",
    "-shared",
    "-march=native",
    "-o",
    str(tmp),
    str(_SRC),
  ]
  try:
    subprocess.run(cmd, check=True, capture_output=True, text=True)
    os.replace(str(tmp), str(_SO))
  except (OSError, subprocess.CalledProcessError):
    try:
      if tmp.is_file():
        tmp.unlink()
    except OSError:
      pass
    # Another worker may have finished compiling meanwhile.
    if _SO.is_file() and _SO.stat().st_size > 0:
      return _SO
    return None
  return _SO if _SO.is_file() and _SO.stat().st_size > 0 else None


@lru_cache(maxsize=1)
def _load_c_lib():
  so = _compile_c_backend()
  if so is None:
    return None
  lib = ctypes.CDLL(str(so))
  lib.sw_all_full_query_hits_c.argtypes = [
    ctypes.c_char_p,
    ctypes.c_int,
    ctypes.c_char_p,
    ctypes.c_int,
    ctypes.c_int,
    ctypes.c_int,
    ctypes.c_int,
    ctypes.POINTER(_SwHit),
    ctypes.c_int,
  ]
  lib.sw_all_full_query_hits_c.restype = ctypes.c_int
  return lib


def c_backend_available() -> bool:
  return _load_c_lib() is not None


def sw_all_full_query_hits_c(
  query: str,
  target: str,
  match: int = 2,
  mismatch: int = -2,
  gap: int = -3,
) -> list[dict]:
  lib = _load_c_lib()
  if lib is None:
    raise RuntimeError("C SW backend unavailable (compile failed)")
  if not query or not target:
    return []
  buf = (_SwHit * _MAX_HITS)()
  n = lib.sw_all_full_query_hits_c(
    query.encode("ascii"),
    len(query),
    target.encode("ascii"),
    len(target),
    match,
    mismatch,
    gap,
    buf,
    _MAX_HITS,
  )
  out = []
  for i in range(n):
    h = buf[i]
    out.append(
      {
        "score": int(h.score),
        "start": int(h.start),
        "end": int(h.end),
        "matches": int(h.matches),
        "mismatches": int(h.mismatches),
        "insertions": int(h.insertions),
        "deletions": int(h.deletions),
        "edits": int(h.mismatches) + int(h.insertions) + int(h.deletions),
      }
    )
  return out


def parasail_available() -> bool:
  try:
    import parasail  # noqa: F401

    return True
  except ImportError:
    return False


def sw_all_full_query_hits_parasail(
  query: str,
  target: str,
  match: int = 2,
  mismatch: int = -2,
  open_: int = 3,
  extend: int = 3,
) -> list[dict]:
  """Affine-gap parasail local SW; keep only alignments that use the full query.

  Not identical to linear-gap Python SW (scores, coords, and hit sets can differ).
  """
  import parasail

  if not query or not target:
    return []
  matrix = parasail.matrix_create("ACGTN", match, mismatch)
  aln = parasail.sw_trace(query, target, open_, extend, matrix)
  if aln is None or aln.score <= 0 or aln.traceback is None:
    return []
  qaln = aln.traceback.query
  raln = aln.traceback.ref
  if sum(c != "-" for c in qaln) != len(query):
    return []
  r_used = sum(c != "-" for c in raln)
  end_ref = int(aln.end_ref)
  start_ref = end_ref + 1 - r_used
  mm = ins = dele = matches = 0
  for a, b in zip(qaln, raln):
    if a == "-":
      ins += 1
    elif b == "-":
      dele += 1
    elif a == b:
      matches += 1
    else:
      mm += 1
  return [
    {
      "score": int(aln.score),
      "start": start_ref,
      "end": end_ref + 1,
      "matches": matches,
      "mismatches": mm,
      "insertions": ins,
      "deletions": dele,
      "edits": mm + ins + dele,
    }
  ]


_ACTIVE = os.environ.get("SINGLERON_SW_IMPL", "").strip().lower()


def resolve_sw_impl(requested: str | None = None) -> str:
  """Return concrete backend name: python | c | parasail."""
  name = (requested or _ACTIVE or "auto").strip().lower()
  if name in ("", "auto"):
    return "c" if c_backend_available() else "python"
  if name == "c":
    if not c_backend_available():
      raise RuntimeError("sw_impl=c requested but C backend failed to build")
    return "c"
  if name == "parasail":
    if not parasail_available():
      raise RuntimeError("sw_impl=parasail requested but parasail is not installed")
    return "parasail"
  if name == "python":
    return "python"
  raise ValueError(f"unknown sw_impl={requested!r}; use python|c|parasail|auto")
