"""What the parts of the table of analyses made after the opening share: the data root, the reading of a stored table,
a number as the table stores it, and one row built from numbers."""

from __future__ import annotations

import csv
import gzip
import math
import numbers
import re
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


def iter_tsv(path):
    """The rows of a stored table separated by tabs (gzipped where its name ends in `.gz`), one dict by the head at a
    time."""
    p = Path(path)
    with (gzip.open(p, "rt", encoding="utf-8", newline="") if p.suffix == ".gz" else
          open(p, encoding="utf-8", newline="")) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def read_tsv(path) -> list[dict]:
    """Every row of a stored table separated by tabs (`iter_tsv`)."""
    return list(iter_tsv(path))


def one(rows: list[dict], **where) -> dict:
    """The one row of `rows` whose columns equal `where`; none or several is an error."""
    hit = [r for r in rows if all(r[c] == v for c, v in where.items())]
    if len(hit) != 1:
        raise ValueError(f"{len(hit)} rows for {where}")
    return hit[0]


def slug(word: str) -> str:
    """A word of a stored table (a table's or a series' name) as a part of a row's name: lower case, every run of
    other characters than letters and digits one underscore."""
    return re.sub(r"[^a-z0-9]+", "_", word.lower()).strip("_")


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


def count(part: str, row_: str, name: str, experiment: str, half: str, k, n, definition: str, source: str) -> Row:
    """One row that counts `k` of a population of `n`."""
    return row(part, row_, name, experiment, half, "count", k, definition, source, k=k, n=n)


def points(x):
    """A difference of two shares in percentage points (None stays None)."""
    return None if x is None else 100 * float(x)
