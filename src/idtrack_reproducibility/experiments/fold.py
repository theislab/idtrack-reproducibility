"""The fold of the development data, one for every experiment: each unit belongs to the open or the sealed half by a
salted hash fixed before any accuracy was read. A unit is sealed when the first eight hexadecimal digits of SHA-256 of
`SALT + unit` give an odd number, else open. Until the package is frozen, IDTrack's accuracy is computed and read on
the open half only; the instruments' own checks, which use no answer of IDTrack, use both halves. What a unit is
(a lineage's smallest gene id, a committee identifier, a gene id of an earlier table) is each experiment's, stated in
its document.

The sealed units seen before the freeze are a closed list, `seen.tsv` beside this module (docs/fold.md, "What was
seen of the sealed half"): one row per experiment and unit, the unit as that experiment's fold computes it. Every
count read on the sealed half leaves them out (`seen`).

A unit that is a lineage (the smallest gene id of the ids that Ensembl's gene-level events join) is drawn on Ensembl's
record as it stood when the fold was drawn, release `RECORD_RELEASE` (docs/fold.md, "The lineages as drawn"): every
lineage unit goes through `lineage_units`."""
import csv
import hashlib
import os

SALT = "idtrack-fold-2026-11-30:"
RECORD_RELEASE = 115
"""The release of Ensembl's record when the fold was drawn (2026-11-30): the lineages of the fold are joined by the
gene-level events of the mapping sessions into it and before it, whatever later releases join."""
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


def lineage_units(events, record_release=RECORD_RELEASE):
    """{gene id: its lineage unit} over every id the events name, as drawn with the fold.

    `events`: (old id, new id, the old release of the event's mapping session) of every gene-level event, the rows
    where an id maps to itself included (they name the ids of the record); a missing id is None or empty. An id that
    the events of the sessions from a release before `record_release` name (the record when the fold was drawn) has
    the smallest id of the lineage those events join, whatever later events join to it. An id that only later
    events name joins the unit of the drawn lineage that the later events connect it to (the smallest such unit,
    where they connect it to several), so that a gene development could read under its old id is never held out
    under a new one; it has the smallest id of its later lineage only where no later event connects it to an id of
    the record."""
    early, late, named = {}, {}, set()

    def find(parent, x):
        root = x
        while parent.get(root, root) != root:
            root = parent[root]
        while parent.get(x, x) != root:
            parent[x], x = root, parent[x]
        return root

    def union(parent, a, b):
        ra, rb = find(parent, a), find(parent, b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)

    rows = [(o or None, n or None, int(r)) for o, n, r in events]
    for o, n, r in rows:
        if r < record_release:
            named.update(x for x in (o, n) if x)
            if o and n and o != n:
                union(early, o, n)
    for o, n, r in rows:
        if o and n and o != n:
            union(late, o, n)
    every = {x for o, n, _ in rows for x in (o, n) if x}
    drawn = {x: find(early, x) for x in named}
    by_root = {}
    for x in every - named:
        by_root.setdefault(find(late, x), []).append(x)
    reach = {}
    for x in named:
        root = find(late, x)
        if root in by_root:
            reach[root] = min(reach.get(root, drawn[x]), drawn[x])
    out = dict(drawn)
    for root, xs in by_root.items():
        unit = reach.get(root, min(xs))
        for x in xs:
            out[x] = unit
    return out
