"""What the parts of the table of analyses made after the opening share: the data root, a number as the table stores
it, and one row built from numbers."""

from __future__ import annotations

import math
import numbers
from pathlib import Path

from idtrack_reproducibility.paper.after.base import Row

REPOSITORY = Path(__file__).resolve().parents[4]
"""This repository's checkout."""


def data_root() -> Path:
    """The data root of the repository's configuration (README, "Configuration")."""
    from idtrack_reproducibility import config as CFG

    return Path(CFG.get().root)


def rel(path) -> str:
    """A stored file's path as the table names it: relative to the data root where it lies there, else to the
    repository."""
    p = Path(path)
    for base in (data_root(), REPOSITORY):
        try:
            return p.resolve().relative_to(base.resolve()).as_posix()
        except ValueError:
            continue
    return str(path)


def text(x) -> str:
    """A number as the table stores it: an integer as an integer, a decimal in Python's shortest form that reads back
    as the same float, nothing (None, an empty string, not a number) as an empty string; text as it is."""
    if x is None or isinstance(x, str):
        return x or ""
    if isinstance(x, bool):
        raise TypeError("a truth value is not a number of the table")
    if isinstance(x, numbers.Integral):
        return str(int(x))
    f = float(x)
    if math.isnan(f):
        return ""
    return repr(f)


def share(k, n) -> float | None:
    """k / n, or None where n is 0."""
    return k / n if n else None


def row(part: str, row_: str, name: str, experiment: str, half: str, unit: str, value, definition: str,
        source: str, k=None, n=None, low=None, high=None, interval: str = "") -> Row:
    """One row of the table, its numbers written by `text`."""
    return Row(part=part, row=row_, name=name, experiment=experiment, half=half, unit=unit, value=text(value),
               k=text(k), n=text(n), low=text(low), high=text(high), interval=interval, definition=definition,
               source=source)


def points(x):
    """A difference of two shares in percentage points (None stays None)."""
    return None if x is None else 100 * float(x)
