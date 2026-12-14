"""Rows of the table of analyses made after the opening of the held-out half."""

from __future__ import annotations

from dataclasses import dataclass

@dataclass(frozen=True)
class Row:
    """One number of the table: a share, a count or a difference, with what it is computed from."""

    part: str  # "5.1" to "5.9": the part of the table
    row: str  # the row of the paper's note this number belongs to, as "3.2"
    name: str  # unique in the table: after.<experiment>.<what>, lower case, dots and underscores
    experiment: str  # the experiment whose stored records it reads
    half: str  # "sealed", "open" or "both"
    unit: str  # "count", "percent", "points", "releases", "months", "share" or "text"
    value: str  # as computed, not rounded for print: an integer, a decimal, or text
    k: str  # the numerator where the value is a share or a count of a population, else ""
    n: str  # the denominator or the population's size, else ""
    low: str  # the lower end of the 95 % interval, else ""
    high: str  # the upper end, else ""
    interval: str  # "bootstrap over <units>", "wilson", "jeffreys" or ""
    definition: str  # the population, the numerator and the denominator, in one sentence
    source: str  # the stored files read, relative to the repository or to the data root, separated by "; "
