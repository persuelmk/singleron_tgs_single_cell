"""Strict FASTQ iteration: incomplete trailing records are errors, not EOF."""
from __future__ import annotations


class TruncatedFastqError(RuntimeError):
  """Raised when a FASTQ stream ends mid-record (truncated file / broken gzip)."""


def iter_fastq_records(handle, *, limit: int = 0):
  """Yield ``(read_id, sequence, quality)`` from an open text FASTQ handle.

  A clean EOF between records is normal. If a ``@`` header is read but any of
  the following three lines is missing/empty, raise ``TruncatedFastqError``.
  """
  n = 0
  while limit <= 0 or n < limit:
    header = handle.readline()
    if not header:
      return
    if not header.startswith("@"):
      raise TruncatedFastqError(
        f"FASTQ record #{n + 1}: expected '@' header, got {header[:80]!r}"
      )
    sequence = handle.readline()
    plus = handle.readline()
    quality = handle.readline()
    if not sequence or not plus or not quality:
      raise TruncatedFastqError(
        f"FASTQ truncated after header of record #{n + 1} "
        f"(id={header[1:].split()[0] if len(header) > 1 else '?'!r}): "
        f"missing sequence/plus/quality line"
      )
    # Quality may legitimately be empty only if sequence is empty; still require
    # the line itself (newline present). strip for returned payloads.
    seq = sequence.strip().upper()
    qual = quality.rstrip("\n\r")
    if len(qual) != len(seq):
      # Allow mismatch only when both empty; otherwise warn via hard error —
      # truncated gzip often yields a short last quality line.
      if seq or qual:
        raise TruncatedFastqError(
          f"FASTQ record #{n + 1} id={header[1:].split()[0]!r}: "
          f"sequence length {len(seq)} != quality length {len(qual)} "
          f"(possible truncation)"
        )
    n += 1
    yield header[1:].split()[0], seq, qual
