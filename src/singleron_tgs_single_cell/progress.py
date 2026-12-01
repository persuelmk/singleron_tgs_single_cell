"""Progress bars for long-running pipeline steps.

Uses tqdm when installed; otherwise prints a stderr line every ``mininterval`` seconds.
"""

from __future__ import annotations

import sys
import time
from typing import Iterable, Iterator, Optional, TypeVar

T = TypeVar("T")

try:
    from tqdm import tqdm as _tqdm

    _HAS_TQDM = True
except ImportError:  # pragma: no cover
    _HAS_TQDM = False
    _tqdm = None  # type: ignore


class _FallbackBar:
    """Minimal stderr progress when tqdm is unavailable."""

    def __init__(
        self,
        iterable: Optional[Iterable[T]] = None,
        *,
        total: Optional[int] = None,
        desc: str = "",
        unit: str = "it",
        mininterval: float = 2.0,
        disable: bool = False,
    ) -> None:
        self._it = iter(iterable) if iterable is not None else None
        self.total = total
        self.desc = desc
        self.unit = unit
        self.mininterval = mininterval
        self.disable = disable
        self.n = 0
        self.postfix = ""
        self._t0 = time.time()
        self._last = 0.0

    def set_postfix_str(self, s: str, refresh: bool = True) -> None:
        self.postfix = s
        if refresh:
            self._maybe_print(force=True)

    def update(self, n: int = 1) -> None:
        self.n += n
        self._maybe_print()

    def close(self) -> None:
        if not self.disable:
            self._maybe_print(force=True)
            sys.stderr.write("\n")
            sys.stderr.flush()

    def _maybe_print(self, force: bool = False) -> None:
        if self.disable:
            return
        now = time.time()
        if not force and (now - self._last) < self.mininterval:
            return
        self._last = now
        elapsed = max(now - self._t0, 1e-6)
        rate = self.n / elapsed
        if self.total and self.total > 0:
            pct = 100.0 * self.n / self.total
            eta = (self.total - self.n) / rate if rate > 0 else float("inf")
            eta_s = f" ETA {eta/60:.1f}m" if eta < 1e9 else ""
            msg = f"\r{self.desc}: {self.n}/{self.total} ({pct:.1f}%) {rate:.1f} {self.unit}/s{eta_s}"
        else:
            msg = f"\r{self.desc}: {self.n} {self.unit} {rate:.1f} {self.unit}/s"
        if self.postfix:
            msg += f" | {self.postfix}"
        sys.stderr.write(msg)
        sys.stderr.flush()

    def __iter__(self) -> Iterator[T]:
        assert self._it is not None
        for item in self._it:
            yield item
            self.update(1)
        self.close()

    def __enter__(self) -> "_FallbackBar":
        return self

    def __exit__(self, *args: object) -> None:
        self.close()


def progress(
    iterable: Optional[Iterable[T]] = None,
    *,
    total: Optional[int] = None,
    desc: str = "",
    unit: str = "it",
    disable: bool = False,
    mininterval: float = 1.0,
    **kwargs: object,
):
    """Return a tqdm-like progress bar (or stderr fallback)."""
    if disable:
        if iterable is not None:
            return iterable
        return _FallbackBar(disable=True)

    if _HAS_TQDM:
        return _tqdm(  # type: ignore[misc]
            iterable,
            total=total,
            desc=desc,
            unit=unit,
            mininterval=mininterval,
            dynamic_ncols=True,
            file=sys.stderr,
            **kwargs,  # type: ignore[arg-type]
        )

    return _FallbackBar(
        iterable,
        total=total,
        desc=desc,
        unit=unit,
        mininterval=max(mininterval, 2.0),
        disable=False,
    )


def has_tqdm() -> bool:
    return _HAS_TQDM
