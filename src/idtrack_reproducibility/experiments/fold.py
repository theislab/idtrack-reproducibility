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
lineage unit goes through `lineage_units`.

The exercises of the sealed half's code (docs/fold.md, "Which half each stated number reads", 11): the setting
`[fold] exercise` of the configuration runs the steps in a data root of their own, which holds the marker file
`FOLD_EXERCISE` naming the same exercise (`exercise`); a run of record (`[data] of_record`) refuses both
(`record_problems`). With `standin` the fold is as drawn and IDTrack's answers are
stood in for by a route that asks no package (`experiments/exercise.py`). With `split` a unit of the sealed half is
`WITHHELD`, in no half of any summary (`halves`), and the open half is split again by `EXERCISE_SALT` into the two
halves the code reads, so that no answer of IDTrack on a sealed unit reaches a file that is read."""
import atexit
import csv
import hashlib
import os
import sys

SALT = "idtrack-fold-2026-11-30:"
RECORD_RELEASE = 115
"""The release of Ensembl's record when the fold was drawn (2026-11-30): the lineages of the fold are joined by the
gene-level events of the mapping sessions into it and before it, whatever later releases join."""
SEEN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "seen.tsv")
SEEN_COLS = ["experiment", "unit", "what", "when", "source"]
SEEN_WHAT = ("answer", "truth", "another truth", "records")
"""What was seen of a unit: an answer of IDTrack; the experiment's own truth; the truth of another experiment that
judges the same gene under its own unit; other records of the gene (neither an answer of IDTrack nor a truth)."""


EXERCISES = ("standin", "split")
EXERCISE_SALT = "idtrack-fold-exercise-2026-12-05:"
"""The second salt of the exercise `split`: it splits the open half into the two halves the code reads."""
WITHHELD = "withheld"
"""The half of a sealed unit in the exercise `split`: in no half of any summary."""
MARKER = "FOLD_EXERCISE"
"""The file of a data root made for an exercise; it holds the exercise's name."""
_EXERCISE = {}


def exercise():
    """The exercise of the configuration (`[fold] exercise`): `standin`, `split`, or empty for the fold as drawn. An
    exercise runs only in a data root whose marker file (`MARKER`) names it, so that no setting reaches a data root
    that was not made for it."""
    from idtrack_reproducibility import config as CFG

    cfg = CFG.get()
    if _EXERCISE.get("config") is not cfg:
        mode = getattr(cfg, "raw", {}).get("fold", {}).get("exercise", "")
        refused = record_problems(cfg)
        if refused:
            raise SystemExit("; ".join(refused))
        if mode:
            if mode not in EXERCISES:
                raise SystemExit(f"[fold] exercise must be one of {', '.join(EXERCISES)}, not {mode!r}")
            marker = os.path.join(cfg.root, MARKER)
            named = open(marker).read().strip() if os.path.isfile(marker) else None
            if named != mode:
                raise SystemExit(f"[fold] exercise = {mode!r} runs only in a data root made for it: {marker} "
                                 f"{'names ' + repr(named) if named is not None else 'does not exist'}")
        _EXERCISE.update(config=cfg, mode=mode)
    return _EXERCISE["mode"]


def record_problems(cfg=None):
    """What a run of record refuses (`[data] of_record = true` in its configuration: the run whose outputs the paper's
    numbers read): the setting `[fold] exercise`, and the marker of an exercise in its data root. Empty for any other
    run."""
    from idtrack_reproducibility import config as CFG

    cfg = cfg or CFG.get()
    raw = getattr(cfg, "raw", {})
    if not raw.get("data", {}).get("of_record"):
        return []
    out = []
    if "exercise" in raw.get("fold", {}):
        out.append(f"a run of record has no [fold] exercise ({cfg.path})")
    if os.path.exists(os.path.join(cfg.root, MARKER)):
        out.append(f"a run of record's data root holds no {MARKER} ({cfg.root})")
    return out


def _hash_half(salt, unit):
    return "sealed" if int(hashlib.sha256((salt + unit).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"


def drawn(unit):
    """The half of a unit as the fold was drawn, whatever the exercise."""
    return _hash_half(SALT, unit)


def fold(unit, salt=SALT):
    """`sealed` or `open` of a unit; in the exercise `split`, `WITHHELD` for a sealed unit and, for an open unit, its
    half by `EXERCISE_SALT`."""
    half = _hash_half(salt, unit)
    if exercise() != "split":
        return half
    if salt != SALT:
        raise ValueError("the exercise `split` knows the fold's own salt only")
    return WITHHELD if half == "sealed" else _hash_half(EXERCISE_SALT, unit)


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


HALVES = ("open", "sealed", "both")
"""The halves every summary of IDTrack's routes is written for: the open half, the sealed half and both together."""
LABELS = HALVES + (WITHHELD,)
"""Every half a row may carry: `HALVES` and, in the exercise `split`, `WITHHELD`."""


def of_units(units):
    """The half of a group of units (a pair, the series of one list): `WITHHELD` where any member is, else sealed where
    any member is, else open."""
    got = {fold(u) for u in units}
    return WITHHELD if WITHHELD in got else "sealed" if "sealed" in got else "open"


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
    summary says how many. In the exercise `split` a row whose half is `WITHHELD`, or whose unit is sealed as the fold
    was drawn, lies in no half, whatever half `half_of` gives it; the number of such units is printed, never
    written."""
    gone = seen(experiment)
    half_of = half_of or (lambda r: fold(unit_of(r)))
    split = exercise() == "split"
    open_, sealed, left = [], [], set()
    for r in rows:
        if split and (half_of(r) == WITHHELD or _drawn_sealed(unit_of(r))):
            _withheld(experiment, unit_of(r))
            continue
        if half_of(r) == "open":
            open_.append(r)
        elif unit_of(r) in gone:
            left.add(unit_of(r))
        else:
            sealed.append(r)
    return [("open", open_, 0), ("sealed", sealed, len(left)), ("both", open_ + sealed, len(left))]


_WITHHELD = {}


def _drawn_sealed(unit):
    """Whether a row's unit (a string or a number; none for a row without one) is sealed as the fold was drawn."""
    return unit is not None and unit == unit and str(unit) != "" and drawn(str(unit)) == "sealed"


def _withheld(experiment, unit):
    if not _WITHHELD:
        atexit.register(lambda: [print(f"the exercise split: {len(us)} sealed units of {e} in no half",
                                       file=sys.stderr) for e, us in sorted(_WITHHELD.items())])
    _WITHHELD.setdefault(experiment, set()).add(unit)


def judged_units(rows, unit_of):
    """The number of distinct units among `rows` (a summary carries it per half beside every rate: under 30 judged
    units of the sealed half a count is stated, never a rate)."""
    return len({unit_of(r) for r in rows})
