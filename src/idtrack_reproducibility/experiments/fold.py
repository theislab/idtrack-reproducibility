"""The fold of the development data, one for every experiment: each unit belongs to the open or the sealed half by a
salted hash fixed before any accuracy was read. A unit is sealed when the first eight hexadecimal digits of SHA-256 of
`SALT + unit` give an odd number, else open. Until the package is frozen, IDTrack's accuracy is computed and read on
the open half only; the instruments' own checks, which use no answer of IDTrack, use both halves. What a unit is
(a lineage's smallest gene id, a committee identifier, a gene id of an earlier table) is each experiment's, stated in
its document.

The sealed units seen before the freeze are a closed list, `seen.tsv` beside this module (docs/fold.md, "What was
seen of the sealed half"): one row per experiment and unit, the unit as that experiment's fold computes it. Every
count read on the sealed half leaves them out (`seen`)."""
import csv
import hashlib
import os

SALT = "idtrack-fold-2026-11-30:"
SEEN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "seen.tsv")
SEEN_COLS = ["experiment", "unit", "what", "when", "source"]
SEEN_WHAT = ("answer", "truth", "another truth", "records")
"""What was seen of a unit: an answer of IDTrack; the experiment's own truth; the truth of another experiment that
judges the same gene under its own unit; other records of the gene (neither an answer of IDTrack nor a truth)."""


def fold(unit, salt=SALT):
    """`sealed` or `open` of a unit."""
    return "sealed" if int(hashlib.sha256((salt + unit).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"


def fold_or_none(unit):
    """`fold(unit)`, or `none` for a row without a unit (an empty one)."""
    return fold(unit) if unit else "none"


def seen_rows(path=SEEN):
    """The rows of the closed list of sealed units seen before the freeze."""
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def seen(experiment, path=SEEN):
    """The units of `experiment` seen before the freeze: each sealed by the fold, each to be left out of every count
    read on that experiment's sealed half. An experiment that judges by another experiment's truth (the contests, the
    reliability of answers) asks for that truth's experiment: its units are that experiment's."""
    return frozenset(r["unit"] for r in seen_rows(path) if r["experiment"] == experiment)
