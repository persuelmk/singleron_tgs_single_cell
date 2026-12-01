"""Fast gzip I/O: prefer ISA-L (isal.igzip), then pigz, then stdlib gzip.

Write path is the stage1 bottleneck (single-thread zlib). Reading large
``.fq.gz`` / ``.tsv.gz`` also benefits from igzip SIMD.
"""
from __future__ import annotations

import gzip
import io
import os
import shutil
import subprocess
from typing import BinaryIO, TextIO

_BACKEND = os.environ.get("SINGLERON_GZIP", "auto").strip().lower()

try:
  from isal import igzip as _igzip

  _HAS_ISAL = True
except ImportError:
  _igzip = None  # type: ignore
  _HAS_ISAL = False

_HAS_PIGZ = shutil.which("pigz") is not None


def gzip_backend() -> str:
  """Resolved backend name for logging: isal | pigz | gzip."""
  if _BACKEND in ("isal", "igzip"):
    if not _HAS_ISAL:
      raise RuntimeError("SINGLERON_GZIP=isal but python-isal is not installed")
    return "isal"
  if _BACKEND == "pigz":
    if not _HAS_PIGZ:
      raise RuntimeError("SINGLERON_GZIP=pigz but pigz is not on PATH")
    return "pigz"
  if _BACKEND == "gzip":
    return "gzip"
  # auto
  if _HAS_ISAL:
    return "isal"
  if _HAS_PIGZ:
    return "pigz"
  return "gzip"


class _PigzTextWriter:
  """Text wrapper around ``pigz -c`` writing compressed bytes to ``path``."""

  def __init__(self, path: str, compresslevel: int = 1, threads: int = 0, encoding: str = "utf-8"):
    self._path = path
    self._out_bin: BinaryIO = open(path, "wb")
    level = max(0, min(9, int(compresslevel)))
    cmd = ["pigz", "-c", f"-{level}"]
    if threads and threads > 0:
      cmd.extend(["-p", str(int(threads))])
    self._proc = subprocess.Popen(
      cmd,
      stdin=subprocess.PIPE,
      stdout=self._out_bin,
      stderr=subprocess.PIPE,
    )
    assert self._proc.stdin is not None
    self._text: TextIO = io.TextIOWrapper(self._proc.stdin, encoding=encoding, write_through=True)

  def write(self, s: str) -> int:
    return self._text.write(s)

  def flush(self) -> None:
    self._text.flush()

  def close(self) -> None:
    try:
      self._text.flush()
      self._text.detach()  # leave raw pipe for proc
    except Exception:
      pass
    if self._proc.stdin is not None and not self._proc.stdin.closed:
      self._proc.stdin.close()
    rc = self._proc.wait()
    self._out_bin.close()
    if rc != 0:
      err = (self._proc.stderr.read() if self._proc.stderr else b"").decode("utf-8", "replace")
      raise RuntimeError(f"pigz failed writing {self._path} (rc={rc}): {err}")

  def __enter__(self) -> "_PigzTextWriter":
    return self

  def __exit__(self, exc_type, exc, tb) -> None:
    self.close()


def open_gzip_text(
  path: str,
  mode: str = "rt",
  *,
  compresslevel: int = 1,
  encoding: str = "utf-8",
  pigz_threads: int = 0,
):
  """Open gzip text file via best available backend.

  ``mode``: ``rt`` / ``wt`` (also accepts ``rb``/``wb`` for binary).
  """
  backend = gzip_backend()
  if "t" not in mode and "b" not in mode:
    mode = mode + "t"

  if "w" in mode or "a" in mode or "x" in mode:
    if backend == "isal":
      assert _igzip is not None
      return _igzip.open(path, mode, compresslevel=compresslevel, encoding=encoding)
    if backend == "pigz" and ("w" in mode or "x" in mode) and "t" in mode:
      return _PigzTextWriter(path, compresslevel=compresslevel, threads=pigz_threads, encoding=encoding)
    return gzip.open(path, mode, compresslevel=compresslevel, encoding=encoding)

  # read
  if backend == "isal":
    assert _igzip is not None
    return _igzip.open(path, mode, encoding=encoding if "t" in mode else None)
  return gzip.open(path, mode, encoding=encoding if "t" in mode else None)


def open_text_auto(path: str, mode: str = "rt", *, compresslevel: int = 1):
  """Like open(), but use fast gzip when ``path`` ends with ``.gz``."""
  if path.endswith(".gz"):
    return open_gzip_text(path, mode, compresslevel=compresslevel)
  return open(path, mode, encoding="utf-8")
