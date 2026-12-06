"""The fold of the development data, one for every experiment: each unit belongs to the open or the sealed half by a
salted hash fixed before any accuracy was read. A unit is sealed when the first eight hexadecimal digits of SHA-256 of
`SALT + unit` give an odd number, else open. IDTrack's accuracy is computed on the open half, the sealed half and both
(`halves`), and until the fold is opened it is read and published on the open half only; the instruments' own checks,
which use no answer of IDTrack, use both halves. What a unit is (a lineage's smallest gene id, a committee
identifier, a gene id of an earlier table) is each experiment's, stated in its document.

The sealed units seen before the freeze are a closed list, `seen.tsv` beside this module (docs/fold.md, "What was
seen of the sealed half"): one row per experiment and unit, the unit as that experiment's fold computes it. Every
count read on the sealed half leaves them out (`seen`).

A unit that is a lineage (the smallest gene id of the ids that Ensembl's gene-level events join) is drawn on Ensembl's
record as it stood when the fold was drawn, the history and gene tables of release `RECORD_RELEASE` (docs/fold.md, "The
lineages as drawn"): every lineage unit goes through `lineage_units`, with that record (`drawn_pairs`) and the sessions'
releases of the table read.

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
gene-level events of that release's history table, whatever a later table adds to it."""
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


WRITTEN = ("experiments", "cache", "families")
"""The locations of a data root that an exercise's steps write (its experiments, the truth readers' caches, family G's
runs of IDTrack that a stand-in writes): in an exercise each lies inside the exercise's own data root."""


def exercise():
    """The exercise of the configuration (`[fold] exercise`): `standin`, `split`, or empty for the fold as drawn. An
    exercise runs only in a data root whose marker file (`MARKER`) names it, and only where every location it writes
    (`WRITTEN`) lies inside that data root, so that no setting or variable (`IDTRACK_REPRO_<LOCATION>`) reaches a data
    root that was not made for it. A data root made for an exercise (the marker in it, or beside the experiments
    location) is refused by a configuration that does not name that exercise. A run of record refuses every exercise
    (`record_problems`)."""
    from idtrack_reproducibility import config as CFG

    cfg = CFG.get()
    if _EXERCISE.get("config") is not cfg:
        mode = getattr(cfg, "raw", {}).get("fold", {}).get("exercise", "")
        refused = record_problems(cfg) + root_problems(cfg)
        if refused:
            raise SystemExit("; ".join(refused))
        _EXERCISE.update(config=cfg, mode=mode)
    return _EXERCISE["mode"]


def _markers(cfg):
    """{marker file: the exercise it names} of the data root and of the folder that holds the experiments location."""
    out = {}
    folders = [getattr(cfg, "root", None)] + ([os.path.dirname(os.path.abspath(cfg.experiments))]
                                              if getattr(cfg, "experiments", None) else [])
    for d in filter(None, folders):  # a configuration made of an experiments location alone has no data root
        p = os.path.join(d, MARKER)
        if os.path.isfile(p):
            out[p] = open(p).read().strip()
    return out


def inside(path, root):
    path, root = os.path.realpath(path), os.path.realpath(root)
    return path == root or path.startswith(root + os.sep)


def moved_by(loc):
    """What sets a location: its variable where it is set, else the configuration's `[data] <loc>`."""
    var = f"IDTRACK_REPRO_{loc.upper()}"
    return var if os.environ.get(var) else f"[data] {loc}"


def root_problems(cfg=None):
    """Why the configuration may not run in its data root: under `[fold] exercise`, a name that is no exercise, a data
    root whose marker does not name it, or a written location (`WRITTEN`) outside the data root (naming the variable or
    the setting that moved it); without it, a marker of an exercise in the data root or beside the experiments
    location."""
    from idtrack_reproducibility import config as CFG

    cfg = cfg or CFG.get()
    mode = getattr(cfg, "raw", {}).get("fold", {}).get("exercise", "")
    found = _markers(cfg)
    if not mode:
        return [f"{p} marks a data root made for the exercise {named!r}, which the configuration does not name "
                f"([fold] exercise)" for p, named in sorted(found.items())]
    if mode not in EXERCISES:
        return [f"[fold] exercise must be one of {', '.join(EXERCISES)}, not {mode!r}"]
    marker = os.path.join(cfg.root, MARKER)
    named = found.get(marker)
    if named != mode:
        return [f"[fold] exercise = {mode!r} runs only in a data root made for it: {marker} "
                f"{'names ' + repr(named) if named is not None else 'does not exist'}"]
    return [f"[fold] exercise = {mode!r} writes only inside its data root {cfg.root}: {moved_by(loc)} puts {loc} at "
            f"{getattr(cfg, loc)}" for loc in WRITTEN if not inside(getattr(cfg, loc), cfg.root)]


def record_problems(cfg=None):
    """What a run of record refuses (`[data] of_record = true` in its configuration: the run whose outputs the paper's
    numbers read): the setting `[fold] exercise`; the marker of an exercise in its data root or beside its experiments
    location; an experiments location outside its data root; and a label of IDTrack (`[experiments] label`) other than
    the installed IDTrack's version (`spine.installed_label`), so that its outputs, its stamps and the fold's log name
    the version that made them. Empty for any other run."""
    from idtrack_reproducibility import config as CFG

    cfg = cfg or CFG.get()
    raw = getattr(cfg, "raw", {})
    if not raw.get("data", {}).get("of_record"):
        return []
    out = []
    if "exercise" in raw.get("fold", {}):
        out.append(f"a run of record has no [fold] exercise ({cfg.path})")
    for p in sorted(_markers(cfg)):
        out.append(f"a run of record's data root holds no {MARKER} ({os.path.dirname(p)})")
    if not inside(cfg.experiments, cfg.root):
        out.append(f"a run of record keeps its experiments inside its data root {cfg.root}: {moved_by('experiments')} "
                   f"puts them at {cfg.experiments}")
    configured = raw.get("experiments", {}).get("label")
    if configured:
        from idtrack_reproducibility.experiments import spine as S
        installed = S.installed_label()
        if configured != installed:
            out.append(f"a run of record's label is the installed IDTrack's version: [experiments] label = "
                       f"{configured!r}, IDTrack {installed!r} is installed (leave the label unset)")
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


def drawn_pairs(organism, release=RECORD_RELEASE):
    """The record the fold's lineages are drawn on, Ensembl's record of `release` in the truth, as (old id, new id)
    pairs (a missing id is None): every gene-level event of its history table (the gene rows of that release's core
    `stable_id_event`), and (id, id) for every gene of its gene table (the core `gene`) that no event names."""
    from idtrack_reproducibility.harness import harness_lib as H

    core, ev, _ = H.core_tables(organism, release)
    pairs = [(e[0], e[2]) for e in ev]
    named = {x for p in pairs for x in p if x}
    return pairs + [(x, x) for x in sorted(gene_table(organism, core) - named)]


def gene_table(organism, core):
    """The gene ids of the core `gene` table of the database `core` (as `harness_lib.core_tables` names it), from the
    truth: the field of each row that is a whole Ensembl gene id (its `stable_id`)."""
    import gzip
    import re

    from idtrack_reproducibility.harness import harness_lib as H

    gene_id = re.compile(r"^ENS[A-Z]*G\d+$")
    found = set()
    with gzip.open(os.path.join(H.truth_dir(organism), "core", core + ".gene.txt.gz"), "rt") as fh:
        for line in fh:
            found.update(x for x in line.rstrip("\n").split("\t") if gene_id.match(x))
    return found


def existed(events, drawn, record_release=RECORD_RELEASE):
    """The ids that existed when the fold was drawn, as the code reads it (docs/fold.md, "The lineages as drawn"):
    those the drawn record names (its history table and its gene table), and those an event of the record read names
    in a session into `record_release` or an earlier release. `events` and `drawn` as in `lineage_units`."""
    return {x for o, n in drawn for x in (o, n) if x} | {x for o, n, r in events if int(r) <= record_release
                                                         for x in (o, n) if x}


def lineage_units(events, drawn, record_release=RECORD_RELEASE):
    """{gene id: its lineage unit} over every id the events or the drawn record name, as drawn with the fold.

    `drawn`: (old id, new id) of the record the fold was drawn on, Ensembl's history and gene tables of
    `RECORD_RELEASE` (`drawn_pairs`); `events`: (old id, new id, the release the event's mapping session leads
    into) of every gene-level event of the record read, the target release's table. The rows where an id maps to
    itself are included (they name the ids of a record); a missing id is None or empty.

    An id existed when the fold was drawn where the drawn record names it or an event of the record read names it in
    a session into `record_release` or an earlier release (a later table may add events to sessions the drawn one
    already held). Such an id keeps the unit it was drawn into: the smallest id of the lineage that the drawn
    record's events join, or itself where the drawn record joins it to no other id, whatever a later record adds. An id
    first named in a session after `record_release` joins by the later record's further events (every event the
    drawn table does not hold): it has the unit of the drawn lineage those events connect it to (the smallest such
    unit, where they connect it to several), so that a gene development could read under its old id is never held
    out under a new one; it has the smallest id of its later lineage only where no event connects it to an id that
    existed when the fold was drawn."""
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
    events = [(o or None, n or None, int(r)) for o, n, r in events]
    named = existed(events, drawn, record_release)
    rows = [(o, n) for o, n, _ in events]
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
LABELS = HALVES + (WITHHELD,)
"""Every half a row may carry: `HALVES` and, in the exercise `split`, `WITHHELD`."""


def of_units(units):
    """The half of a group of units (a pair, the series of one list): `WITHHELD` where any member is, else sealed where
    any member is, else open."""
    got = {fold(u) for u in units}
    return WITHHELD if WITHHELD in got else "sealed" if "sealed" in got else "open"


def place_unit(symbol, committee_genes):
    """The unit of an entry that asks a symbol at a place (the knowledge experiment's places): the committee's gene
    where the committee reads the symbol as one gene (`committee_genes`, the identifiers it reads the symbol to), else
    the symbol itself."""
    genes = sorted(committee_genes)
    return genes[0] if len(genes) == 1 else symbol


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
