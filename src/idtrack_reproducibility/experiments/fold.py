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
record as it stood when the fold was drawn, the history table of release `RECORD_RELEASE` itself (docs/fold.md, "The
lineages as drawn"): every lineage unit goes through `lineage_units`, with that table (`drawn_pairs`)."""
import csv
import hashlib
import os

SALT = "idtrack-fold-2026-11-30:"
RECORD_RELEASE = 115
"""The release of Ensembl's record when the fold was drawn (2026-11-30): the lineages of the fold are joined by the
gene-level events of that release's history table, whatever a later table adds to it."""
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


def drawn_pairs(organism, release=RECORD_RELEASE):
    """(old id, new id) of every gene-level event of Ensembl's record of `release` (the gene rows of that release's
    core `stable_id_event`, from the truth; a missing id is None): the record the fold's lineages are drawn on."""
    from idtrack_reproducibility.harness import harness_lib as H

    _, ev, _ = H.core_tables(organism, release)
    return [(e[0], e[2]) for e in ev]


def lineage_units(events, drawn):
    """{gene id: its lineage unit} over every id the events or the drawn record name, as drawn with the fold.

    `drawn`: (old id, new id) of every gene-level event of the record the fold was drawn on, Ensembl's history table
    of `RECORD_RELEASE` (`drawn_pairs`); `events`: the same of the record read, the target release's table. The rows
    where an id maps to itself are included (they name the ids of a record); a missing id is None or empty.

    An id the drawn record names has the smallest id of the lineage that the drawn record's events join, whatever a
    later record adds, in any session. An id the drawn record does not name (a later record may file it under any
    session, an earlier one included) joins by the later record's further events, every event the drawn table does
    not hold: it has the unit of the drawn lineage those events connect it to (the smallest such unit, where they
    connect it to several), so that a gene development could read under its old id is never held out under a new
    one; it has the smallest id of its later lineage only where no event connects it to an id of the drawn record."""
    early, late = {}, {}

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

    drawn = [(o or None, n or None) for o, n in drawn]
    rows = [(o or None, n or None) for o, n in events]
    named = {x for o, n in drawn for x in (o, n) if x}
    for o, n in drawn:
        if o and n and o != n:
            union(early, o, n)
    for o, n in drawn + rows:
        if o and n and o != n:
            union(late, o, n)
    every = named | {x for o, n in rows for x in (o, n) if x}
    units = {x: find(early, x) for x in named}
    by_root = {}
    for x in every - named:
        by_root.setdefault(find(late, x), []).append(x)
    reach = {}
    for x in named:
        root = find(late, x)
        if root in by_root:
            reach[root] = min(reach.get(root, units[x]), units[x])
    for root, xs in by_root.items():
        unit = reach.get(root, min(xs))
        for x in xs:
            units[x] = unit
    return units


HALVES = ("open", "sealed", "both")
"""The halves every summary of IDTrack's routes is written for: the open half, the sealed half and both together."""


def developed_on(organism):
    """Whether development read this organism: it has the families' question sets (`config.ORGANISMS`), so its open
    half was open to development. For an organism on which nothing was developed, both halves are held out and opened
    together (`held_out`)."""
    from idtrack_reproducibility import config as CFG

    return organism in CFG.ORGANISMS


def held_out(half, organism=None):
    """Whether rows of IDTrack's answers on `half` lie in the files declared sealed: the sealed half and both halves
    always; the open half too for an organism on which nothing was developed (`developed_on`)."""
    return half != "open" or (organism is not None and not developed_on(organism))


def halves(rows, experiment, unit_of, half_of=None):
    """[(half, its rows, units left out)] for `HALVES`: the open half; the sealed half without the units of
    `experiment` on the list of what was seen (`seen`); both, the open half and that sealed half together. `unit_of`
    gives a row's unit, `half_of` its half (default: `fold` of its unit). The units left out are counted, and every
    summary says how many."""
    gone = seen(experiment)
    half_of = half_of or (lambda r: fold(unit_of(r)))
    open_, sealed, left = [], [], set()
    for r in rows:
        if half_of(r) == "open":
            open_.append(r)
        elif unit_of(r) in gone:
            left.add(unit_of(r))
        else:
            sealed.append(r)
    return [("open", open_, 0), ("sealed", sealed, len(left)), ("both", open_ + sealed, len(left))]


def judged_units(rows, unit_of):
    """The number of distinct units among `rows` (a summary carries it per half beside every rate: under 30 judged
    units of the sealed half a count is stated, never a rate)."""
    return len({unit_of(r) for r in rows})
