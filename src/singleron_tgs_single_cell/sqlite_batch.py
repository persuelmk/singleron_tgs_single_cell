"""Batched SQLite lookups by primary-key ``read_id``.

Avoids one ``SELECT … WHERE read_id=?`` round-trip per BAM alignment.
Uses a TEMP table join so batch size is not limited by SQLITE_MAX_VARIABLE_NUMBER.
"""
from __future__ import annotations

import sqlite3
from typing import Iterable, Sequence


class BatchTagLookup:
  """Lookup rows from ``tags`` (or similar) keyed by ``read_id``."""

  def __init__(
    self,
    conn: sqlite3.Connection,
    *,
    table: str = "tags",
    columns: Sequence[str],
    id_column: str = "read_id",
    batch_size: int = 5_000,
  ):
    self.conn = conn
    self.table = table
    self.columns = list(columns)
    self.id_column = id_column
    self.batch_size = max(1, int(batch_size))
    self._temp = "_batch_lookup_ids"
    self.conn.execute(f"CREATE TEMP TABLE IF NOT EXISTS {self._temp} ({id_column} TEXT PRIMARY KEY)")
    col_list = ", ".join(f"t.{c}" for c in self.columns)
    self._select_sql = (
      f"SELECT t.{id_column}, {col_list} "
      f"FROM {self.table} t "
      f"INNER JOIN {self._temp} b ON t.{id_column} = b.{id_column}"
    )

  def lookup_many(self, read_ids: Iterable[str]) -> dict[str, sqlite3.Row | tuple]:
    """Return ``{read_id: row}`` for ids present in ``table``."""
    ids = list(dict.fromkeys(read_ids))  # unique, preserve order
    if not ids:
      return {}
    out: dict[str, sqlite3.Row | tuple] = {}
    insert_sql = f"INSERT OR IGNORE INTO {self._temp} VALUES (?)"
    for start in range(0, len(ids), self.batch_size):
      chunk = ids[start : start + self.batch_size]
      self.conn.execute(f"DELETE FROM {self._temp}")
      self.conn.executemany(insert_sql, ((rid,) for rid in chunk))
      for row in self.conn.execute(self._select_sql):
        out[row[0]] = row
    return out

  def lookup_one(self, read_id: str):
    rows = self.lookup_many([read_id])
    return rows.get(read_id)
