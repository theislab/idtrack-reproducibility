"""Step `contests`: the rules in force measured and the challengers judged by the one bar, on the open half, the sealed
half and both of each truth, per relation of the assemblies (docs/experiments/contests.md).

    python -m idtrack_reproducibility.experiments.contests.contest --label <label> --organism <o> [--organism ...]
        --sequence <sequence products folder> --committees <committees tables folder>
        --molecules <recount truth folder> --expression <expression truth table> [--truth <truth store>]
        [--released <label>] [--sizes-only]

The step `fresh_continued` (`--fresh-continued [--judge]`) reads the molecules and `--judged-before` and no
committees' tables; `held_out` (`--held-out`) reads the committees' tables of the organism held out.

Reads the reference's rows (`<experiments>/contests/<label>/reference/<organism>.tsv.gz`) and the truths, through
`truths.py` alone (the fold applied there, before any row is joined to a unit); asks `matrix.judge` before a truth
judges a statement; writes under `<experiments>/contests/<label>/`:

- `outcomes/<contest>_<relation>.tsv`, one per contest and relation of the assemblies (`same`, one assembly; `chain`,
  through Ensembl's chain; `none`, a change with no chain): per class, organism, truth and half (`half`: `open`,
  `sealed`, `both`, by `fold.halves` on the truth's own unit, without the units of the truth's experiment on the list
  of what was seen) the units, what was dropped and why, the judged units, the side's share right with Wilson's
  interval and an interval by lineage, the units whose record does not hold the truth's gene; then a row `all` per
  class and half with the kind of row (a rule in force, measured; a challenger at the bar), the word the engine copies
  (the open half's), the outcome of the bar on that half, the judges, the command and the commit;
- `listed/<contest>.tsv`: ten judged units of the open half per class, chosen by a seeded hash of the unit;
- `units/<contest>.tsv`: every judged unit of the open half;
- `outcomes/keys_against_shared_identifiers_by_sequence.tsv` (with `--released <label>`, the run's own label): where
  record and content are silent, keys against IDTrack's best answers through a shared identifier that the sequence
  experiment stored for the label (`answers_<label>.jsonl.gz`), by sequence (`keys_against_shared_identifiers`);
- `sizes.tsv`, `matrix.tsv`, `truths.tsv`, and the tables of `tables.py`.

With `--fresh-continued --judge` (step `fresh_continued`, `--molecules` and `--judged-before`), the first exception's
fresh test continued over the recount's further libraries, in `fresh_continued/` (`fresh_continued`).

Every file that holds outcomes is written twice (`split`): the published file holds the open half and the rows that
judge nothing; its twin `<name>_sealed.tsv` holds the sealed half and both (and every half of an organism on which
nothing was developed, `fold.held_out`), declared sealed and unpublished until the fold is opened. No unit of the
sealed half shapes a published file: an outcome file has a row for every class the contest declares
(`Contest.classes`), organism and truth, and its columns are those of its own rows (`write_twins`).
"""
import argparse
import csv
import dataclasses
import gzip
import hashlib
import os
import subprocess
from collections import Counter, defaultdict

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.contests import bar as BAR
from idtrack_reproducibility.experiments.contests import matrix as MX
from idtrack_reproducibility.experiments.contests import truths as TR

SEED = "contests-2026-12-01"  # the seed of the listed units: the ten smallest hashes of `SEED:organism:unit`
LISTED = 10
MODULE = "idtrack_reproducibility.experiments.contests.contest"
RELATIONS = ("same", "chain", "none")
RULE, CHALLENGER = "rule in force, measured", "challenger at the bar"
WITHDRAWN = "rule fixed beforehand, measured, withdrawn: it fails on the organism held out against a line written first"
MEASUREMENT = "a measurement: it decides nothing"
NOT_SHOWN = ("challenger that passed on the open organisms and was not shown to hold on the organism held out against "
             "a line written first")
WIDER = "committees_any_duplicate"  # printed beside the committees wherever they judge


# --- the reference's rows ----------------------------------------------------------------------------------------


def _split(s):
    return [x for x in s.split(";") if x] if s else []


def _pairs(s, cast=str):
    out = {}
    for x in _split(s):
        k, _, v = x.rpartition(":")
        out[k] = cast(v) if v != "" else None
    return out


class Unit(dict):
    """One row of the reference, parsed."""

    @property
    def key(self):
        return (self["gene_id"], self["read"], self["target"])


def read_reference(path):
    units = []
    with gzip.open(path, "rt", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            u = Unit(r)
            u["read"], u["target"] = int(r["read"]), int(r["target"])
            u["own_listed"] = r["own_listed"] == "1"
            for k in ("record", "content", "candidates", "place", "keys", "first_reach"):
                u[k] = _split(r[k])
            u["votes"] = _pairs(r["votes"], int)
            u["nearest"] = _pairs(r["nearest"])
            u["keys_by"] = {x.partition(":")[0]: set(x.partition(":")[2].split("|")) - {""}
                            for x in _split(r.get("keys_by", ""))}
            status, _, gene = r["top"].partition(":")
            u["top"] = (status, gene or None)
            units.append(u)
    return units


# --- rule B's steps among the genes the record names --------------------------------------------------------------


def content_selects(u, among):
    """The one gene of `among` with the most votes of content, or None."""
    v = {g: u["votes"].get(g, 0) for g in among}
    top = max(v.values(), default=0)
    hit = [g for g, n in v.items() if n == top and top > 0]
    return hit[0] if len(hit) == 1 else None


def place_selects(u, among):
    """The one gene of `among` in the nearest class of place (identical; half; overlap), or None."""
    for k in ("identical", "half", "overlap"):
        hit = [g for g in among if u["nearest"].get(g) == k]
        if hit:
            return hit[0] if len(hit) == 1 else None
    return None


def keys_select(u, among):
    hit = [g for g in among if g in set(u["keys"])]
    return hit[0] if len(hit) == 1 else None


# --- the classes: each returns None (not in the class) or (class, the side judged, the other side, statements) ----
#
# The side judged is the challenger's gene for a challenger, the rule's answer for a rule in force; `statements` lists
# the statements the matrix must allow the truth to judge (place through a chain needs no `how`).


def first_exception(u):
    """An id listed at the release read and at the target: the record names the id, content names one other gene."""
    if not u["own_listed"] or len(u["record"]) != 1 or len(u["content"]) != 1 or u["content"] == u["record"]:
        return None
    return "id_listed", u["content"][0], u["record"], ("content", "record")


def content_against_retired_record(u):
    """An id the target no longer lists: the record names one gene, content names one other."""
    if u["own_listed"] or len(u["record"]) != 1 or len(u["content"]) != 1 or u["content"] == u["record"]:
        return None
    return "id_retired", u["content"][0], u["record"], ("content", "record")


def first_holder(u):
    """A retired id whose first holder after its last release, walked by its record, reaches one gene and the holder
    at the target (content) names one other. The challenger: the first holder."""
    if u["set"] != "retired" or len(u["first_reach"]) != 1 or len(u["content"]) != 1 or u["first_reach"] == u["content"]:
        return None
    return "retired", u["first_reach"][0], u["content"], ("content",)


def content_as_separator(u):
    """Rule B's step of content, as the rule words it: the record names several genes and content names exactly one of
    them, whatever the nearest place says (`as_worded`); and, a class of its own beside it, those of them where the
    nearest place selects none (`content_alone`). A unit can be in both."""
    if len(u["record"]) < 2:
        return None
    c = content_selects(u, u["record"])
    if not c:
        return None
    found = [("as_worded", c, u["record"], ("content", "record"))]
    if not place_selects(u, u["record"]):
        found.append(("content_alone", c, u["record"], ("content", "record")))
    return found


def nearest_place_as_separator(u):
    """The record names several genes and the nearest place selects exactly one of them, whatever content says."""
    if len(u["record"]) < 2:
        return None
    p = place_selects(u, u["record"])
    if not p:
        return None
    return "nearest_place", p, u["record"], ("place", "record")


def content_and_place_differ(u):
    """Content and the nearest place each select one of the record's genes and they differ. Challenger: content."""
    if len(u["record"]) < 2:
        return None
    c, p = content_selects(u, u["record"]), place_selects(u, u["record"])
    if not (c and p and c != p):
        return None
    return "differ", c, [p], ("content", "place")


def top_score(u):
    """The record names several genes that keys do not separate (no other statement separates), reached through one
    fork whose highest score is unique. Challenger: Ensembl's score."""
    if len(u["record"]) < 2:
        return None
    if keys_select(u, u["record"]):
        return None
    status, gene = u["top"]
    if status != "top":
        return None
    return "unique_top_score", gene, u["record"], ("record",)


def keys_as_separator(u):
    """The record names several genes and keys (the records of other databases that were the gene's own) name exactly
    one of them. Challenger: keys."""
    if len(u["record"]) < 2:
        return None
    k = keys_select(u, u["record"])
    if not k:
        return None
    return "keys", k, u["record"], ("keys", "record")


def identical_place(u):
    """Record and content name no gene of the target; the identical place names one."""
    if u["record"] or u["content"] or len(u["place"]) != 1 or u["own_listed"]:
        return None
    return "place_where_record_silent", u["place"][0], [], ("place",)


PLACE_CLASSES = ("identical", "half", "overlap", "apart", "not_comparable")
"""The classes of place of a gene against the gene read (`statements.Statements.nearest`; `not_comparable` where the
places cannot be compared)."""


def content_where_record_silent(u):
    """The record names no gene and content names one: by the class of place of content's gene against the gene read
    (`identical`, `half`, `overlap`; `apart`, places compared and no shared base; `not_comparable`)."""
    if u["record"] or len(u["content"]) != 1:
        return None
    c = u["content"][0]
    return (u["nearest"].get(c) or "not_comparable"), c, [], ("content",)


def content_could_name(u):
    """The genes content could name: every gene that holds one of the gene's transcripts at the target."""
    return set(u["votes"]) | set(u["candidates"])


def record_one_successor(u):
    """A retired id whose record names one gene: rule A's answer."""
    if u["set"] != "retired" or len(u["record"]) != 1:
        return None
    return "record_one_gene", u["record"][0], [], ("record",)


def second_origin(u):
    """The record names one gene; content and a second origin (identical place or keys) name one other."""
    if len(u["record"]) != 1 or len(u["content"]) != 1 or u["content"] == u["record"]:
        return None
    c = u["content"][0]
    second = [k for k in ("place", "keys") if u[k] == [c]]
    if not second:
        return None
    return "with_" + "_and_".join(second), c, u["record"], ("content", "record") + tuple(second)


def place_and_keys(u):
    """The record names one gene, content is silent, and the identical place and keys name together one other."""
    if len(u["record"]) != 1 or u["content"] or len(u["place"]) != 1 or u["keys"] != u["place"] \
            or u["place"] == u["record"]:
        return None
    return "place_and_keys", u["place"][0], u["record"], ("place", "keys", "record")


def no_unit(u):
    return None


# --- the contests ------------------------------------------------------------------------------------------------

_BOTH = ("sequence", "committees")
_PLACE_SAME = ("committees", "expression")
_PLACE_CHAIN = ("committees", "molecules", "expression")


@dataclasses.dataclass
class Contest:
    name: str
    what: str
    kind: str  # RULE or CHALLENGER
    cls: object
    truths: dict  # {relation: truths judging accuracy}
    words: dict  # {relation: a word, or {bar outcome: word} for a challenger}
    side: str  # what is judged: the challenger, or the rule's answer
    default: str
    sets: dict = dataclasses.field(default_factory=dict)  # {truth: the set of units it judges}
    agreement: dict = dataclasses.field(default_factory=dict)  # {relation: truths printed as agreement}
    no_bar: tuple = ()  # relations reported without a bar
    as_challenger: bool = False  # a rule in force also printed held to the bar as a challenger
    run: bool = True
    waits: str = ""
    line_class: str = ""  # a class judged by the line written beforehand (`line_verdict`) in every cell of 30 units
    could_name: object = None  # the genes the statement could name: units whose truth's gene is not among them counted
    classes: tuple = ("-",)  # every class `cls` can return: the rows of the outcome files, whatever units there are


def _bar_words(decides, tie, default):
    return {"decides": decides, "tie": tie, "default": default, "not_run": default}


_RETIRED = dict(sequence="retired", committees="retired", molecules="listed", expression="listed")
CONTESTS = [
    Contest("first_exception", "content against the gene record, the id listed: an id still listed at the target "
            "whose transcripts of the release read are mostly another gene's", CHALLENGER, first_exception,
            {"same": ("molecules", "expression"), "chain": ("molecules",)},
            {"same": _bar_words("holder", "tie", "record"), "chain": "record", "none": "record"},
            "the gene that holds the transcripts", "the record stands, contested", sets=dict(_RETIRED),
            classes=("id_listed",)),
    Contest("content_against_retired_record", "content against the gene record, the id retired", CHALLENGER,
            content_against_retired_record, {"same": ("sequence", "molecules", "expression")},
            {"same": _bar_words("content", "tie", "record"), "chain": "record", "none": "record"},
            "the gene content names", "the record stands, contested", sets=dict(_RETIRED), classes=("id_retired",)),
    Contest("first_holder", "the holder at the target against the first holder", CHALLENGER, first_holder,
            {r: _BOTH for r in RELATIONS}, {r: _bar_words("first", "tie", "target") for r in RELATIONS},
            "the first holder, walked by its record", "the holder at the target", sets=dict(_RETIRED),
            classes=("retired",)),
    Contest("content_as_separator", "separation among recorded successors by content", RULE, content_as_separator,
            {r: _BOTH for r in RELATIONS}, {r: "no" for r in RELATIONS}, "content's gene",
            "a tie of the record's genes", sets=dict(_RETIRED), as_challenger=True,
            classes=("as_worded", "content_alone")),
    Contest("nearest_place_as_separator", "separation among recorded successors by the nearest place", WITHDRAWN,
            nearest_place_as_separator, {"same": ("committees",), "chain": ("committees", "molecules")},
            {"same": "no", "chain": "no", "none": "no"}, "the gene at the nearest place",
            "a tie of the record's genes", sets=dict(_RETIRED), agreement={"chain": ("sequence",)}, as_challenger=True,
            classes=("nearest_place",)),
    Contest("content_and_place_differ", "content and the nearest place each select a recorded successor and differ",
            MEASUREMENT, content_and_place_differ, {"same": ("committees",), "chain": ("committees",)},
            {"same": "tie", "chain": "tie", "none": "tie"}, "content's gene (the place's gene is the other side)",
            "a tie of the record's genes: no statement separates", sets=dict(_RETIRED),
            agreement={"chain": ("sequence",)}, classes=("differ",)),
    Contest("keys_as_separator", "separation among recorded successors by keys", NOT_SHOWN, keys_as_separator,
            {r: ("sequence", "committees", "molecules") for r in RELATIONS}, {r: "no" for r in RELATIONS},
            "the gene keys name", "a tie of the record's genes", sets=dict(_RETIRED), as_challenger=True,
            classes=("keys",)),
    Contest("top_score", "the unique top score of a fork where nothing separates", CHALLENGER, top_score,
            {r: _BOTH for r in RELATIONS}, {r: _bar_words("score", "tie", "no") for r in RELATIONS},
            "Ensembl's unique top score", "a tie of the record's genes", sets=dict(_RETIRED),
            classes=("unique_top_score",)),
    Contest("identical_place", "identical place where the record and the content are silent", RULE, identical_place,
            {"same": _PLACE_SAME, "chain": _PLACE_CHAIN}, {"same": "yes", "chain": "yes", "none": "cannot speak"},
            "the gene at the identical place", "no answer", sets=dict(_RETIRED), agreement={"chain": ("sequence",)},
            no_bar=("same",), as_challenger=True, classes=("place_where_record_silent",)),
    Contest("content_where_record_silent", "content where the record is silent, by the class of place of content's gene "
            "against the gene read", RULE, content_where_record_silent,
            {r: ("committees", "molecules") for r in RELATIONS}, {r: "yes" for r in RELATIONS}, "content's gene",
            "the statements below content (identical place, then keys), or no answer", sets=dict(_RETIRED),
            agreement={r: ("sequence",) for r in RELATIONS}, line_class="apart", could_name=content_could_name,
            classes=PLACE_CLASSES),
    Contest("record_one_successor", "the record's one successor (rule A)", RULE, record_one_successor,
            {r: _BOTH for r in RELATIONS}, {r: "record" for r in RELATIONS}, "the record's gene", "",
            sets=dict(_RETIRED), classes=("record_one_gene",)),
    Contest("second_origin_against_record", "content and a second origin (identical place or keys) against the record",
            CHALLENGER, second_origin, {r: ("sequence", "committees", "molecules") for r in RELATIONS},
            {r: _bar_words("content", "tie", "record") for r in RELATIONS}, "content's gene",
            "the record stands, contested", sets=dict(_RETIRED),
            classes=("with_place", "with_keys", "with_place_and_keys")),
    Contest("place_and_keys_against_record", "identical place and keys together against the record, content silent",
            CHALLENGER, place_and_keys, {r: ("sequence", "committees", "molecules") for r in RELATIONS},
            {r: _bar_words("place and keys", "tie", "record") for r in RELATIONS}, "the gene place and keys name",
            "the record stands; the gene at the old place listed", sets=dict(_RETIRED), classes=("place_and_keys",)),
    Contest("scheme_rules", "a string read as the identifier its form embeds, by the schemes the graph measures",
            CHALLENGER, no_unit, {}, {r: "read" for r in RELATIONS}, "the scheme's reading", "read", run=False,
            waits="its units are the association catalogue's strings, not the reference's gene ids: run with "
                  "`--schemes` (the step `scheme_readings` reads them; the papers' lead variants judge them)"),
]
BY_NAME = {c.name: c for c in CONTESTS}


# --- judging -----------------------------------------------------------------------------------------------------


def halves(members, truth, lineage=None, key=lambda m: m[0].key):
    """[(half, its members, units left out as seen, the members left out)] of `members` under one truth, by
    `fold.halves` on the truth's own unit (`Table.unit_of`) and the list of what was seen of the truth's experiment;
    and the number of members with no unit under the truth (in no half)."""
    tagged, no_unit = [], 0
    for m in members:
        unit, half = truth.unit_of(key(m), lineage)
        if unit:
            tagged.append((m, unit, half))
        else:
            no_unit += 1
    out = []
    for half, rows, left in FO.halves(tagged, truth.experiment, lambda x: x[1], lambda x: x[2]):
        kept = {id(x) for x in rows}
        gone = [x[0] for x in tagged if half == "sealed" and x[2] != "open" and id(x) not in kept]
        out.append((half, [x[0] for x in rows], left, gone))
    return out, no_unit


def held(row, organisms):
    """Whether a row holds an outcome of IDTrack held out (`fold.held_out`): a row with a half, on the sealed half or
    both, or on any half of an organism on which nothing was developed (a row `all` is held where any organism it sums
    is). A row without a half judges nothing."""
    half = row.get("half", "")
    if not half:
        return False
    org = row.get("organism", "")
    orgs = organisms if org in ("all", "") else [org]
    return any(FO.held_out(half, o) for o in orgs) if orgs else FO.held_out(half)


def split(rows, organisms):
    """(published rows, sealed rows) of an outcome file (`held`)."""
    return [r for r in rows if not held(r, organisms)], [r for r in rows if held(r, organisms)]


JUDGES_NOTHING = ("contest", "relation", "cls", "organism", "truth", "note")
"""The columns of an outcome's row that judges nothing (a contest not run, a relation no truth judges)."""


def write_twins(path, rows, organisms, columns=()):
    """The published file and its sealed twin `<name>_sealed.tsv` beside it. The published file's columns are those
    of its own rows (`columns` where it has none), so that no row of the twin adds one; the twin has the same columns
    first, then any its rows add."""
    pub, sealed = split(rows, organisms)
    keys = []
    for r in pub:
        keys += [k for k in r if k not in keys]
    keys = keys or list(columns)
    write_tsv(path, pub, keys)
    write_tsv(path[:-len(".tsv")] + "_sealed.tsv", sealed, keys)
    return pub, sealed


def evaluate(members, truth, judge_cell, lineage, could_name=None):
    """Judge class members [(unit, side, other)] of one half against one truth: counts, the judged rows, and
    [(lineage, right)] for the interval by lineage."""
    c, judged, clusters = Counter(), [], []
    for u, side, other in members:
        c["units"] += 1
        reason = judge_cell(u, side)
        if reason:
            c[reason] += 1
            continue
        t = truth.get(u.key)
        if t is None:
            c["dropped_no_truth"] += 1
            continue
        if t.kind == "several":
            c["dropped_truth_several"] += 1
            continue
        if t.kind == "none":
            c["dropped_truth_none"] += 1
            continue
        c["judged"] += 1
        right = t.gene == side
        c["right"] += int(right)
        c["other_right_expected"] += BAR.score(other, t.gene)[0]
        c["neither"] += int(not right and t.gene not in other)
        c["record_lacks_truth"] += int(bool(u["record"]) and t.gene not in u["record"])
        if could_name is not None:
            c["statement_could_not_name"] += int(t.gene not in could_name(u))
        judged.append((u, side, other, t))
        clusters.append((lineage.get(u["gene_id"], u["gene_id"]), right))
    return c, judged, clusters


def dedupe_earliest(members, truth):
    """One unit per gene id: the earliest release read among the class members the truth holds a row for (of either
    half), else the earliest release read."""
    best = {}
    for m in members:
        u = m[0]
        has = u.key in truth.rows or u.key in truth.sealed
        rank = (not has, u["read"])
        if u["gene_id"] not in best or rank < best[u["gene_id"]][0]:
            best[u["gene_id"]] = (rank, m)
    return [m for _, m in best.values()]


def commit_of(path):
    try:
        head = subprocess.run(["git", "-C", path, "rev-parse", "--short=7", "HEAD"], capture_output=True, text=True)
        dirty = subprocess.run(["git", "-C", path, "status", "--porcelain", "--", "src"], capture_output=True, text=True)
        return head.stdout.strip() + ("+changes" if dirty.stdout.strip() else "") if head.returncode == 0 else "unknown"
    except OSError:
        return "unknown"


DROPS = ("dropped_forbidden_cell", "dropped_judged_by_another_truth", "dropped_no_truth", "dropped_truth_several",
         "dropped_truth_none")


def _word(spec, relation, outcome):
    w = spec.words.get(relation, "")
    return w.get(outcome, "") if isinstance(w, dict) else w


def _unit_row(spec, rel, cls, org, tname, use, half, u, side, other, t):
    return dict(contest=spec.name, relation=rel, cls=cls, organism=org, truth=tname, use=MX.LABELS[use], half=half,
                unit=t.unit, gene_id=u["gene_id"], read=u["read"], target=u["target"], side=side,
                other=";".join(other), truth_gene=t.gene, truth_detail=t.detail, record=";".join(u["record"]),
                content=";".join(u["content"]), votes=";".join(f"{g}:{k}" for g, k in sorted(u["votes"].items())),
                place=";".join(u["place"]))


def run_contest(spec, reference, tables, lineages, command, commit, label, committee_db=None):
    """{relation: rows of its outcome file} and the listed units of one contest. Every cell is judged on the three
    halves of its truth (`halves`); the bar is computed on each half as on the open one. The word the engine copies is
    the open half's on every half's row `all`. `run_contest.units`: the judged units of the open and the sealed half
    (the units seen left out); `run_contest.judged`: every judged unit, those seen included (for the tables that split
    them again)."""
    members = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))  # relation -> class -> organism -> [...]
    for org, units in reference.items():
        for u in units:
            found = spec.cls(u)
            for cls, side, other, statements in (found if isinstance(found, list) else [found] if found else []):
                if cls not in spec.classes:
                    raise ValueError(f"{spec.name}: class {cls!r} is not declared")
                members[u["relation"]][cls][org].append((u, side, other, statements))
    out, listed, written, judged_all = {}, [], [], []
    for rel in RELATIONS:
        rows = []
        for cls in sorted(spec.classes):  # the declared classes, whatever units there are: no half shapes the rows
            cells, measured = defaultdict(list), defaultdict(list)
            accuracy = spec.truths.get(rel, ())
            agreement = spec.agreement.get(rel, ())
            names = list(accuracy) + [t for t in agreement if t not in accuracy]
            if "committees" in accuracy:
                names.append(WIDER)
            for org in sorted(reference):
                ms = members[rel][cls].get(org, [])
                if not spec.run or not names:  # a row that judges nothing: no count of units (`counts/sizes.tsv`)
                    rows.append(dict(contest=spec.name, relation=rel, cls=cls, organism=org, truth="",
                                     note=("not run: " + spec.waits) if not spec.run else "no truth judges this relation"))
                    continue
                for tname in names:
                    table = tables.get((tname, org))
                    if table is None or (not table.rows and not table.sealed):
                        continue
                    base = "committees" if tname == WIDER else tname
                    use = MX.AGREEMENT if tname in agreement and tname not in accuracy else MX.ACCURACY
                    pool = [m for m in ms if m[0]["set"] == spec.sets.get(base, "retired")]

                    committee = (committee_db or {}).get(org, "")

                    def cell(u, side, base=base, use=use, by={id(m[0]): m[3] for m in pool}, committee=committee):
                        for st in by[id(u)]:
                            how = None
                            if st == "keys":  # keys through a committee's record where it names the side's gene
                                how = "committee" if committee and committee in u.get("keys_by", {}).get(side, ()) \
                                    else "other"
                            if MX.allowed(base, st, u["relation"] if st == "place" else None, how, use) is None:
                                return "dropped_forbidden_cell"
                        return None

                    if base in ("molecules", "expression"):
                        pool = dedupe_earliest(pool, table)
                    lineage = lineages.get(org, {})
                    by_half, no_unit = halves([m[:3] for m in pool], table, lineage)
                    for half, part, left, gone in by_half:
                        c, judged, clusters = evaluate(part, table, cell, lineage, spec.could_name)
                        n, right = c["judged"], c["right"]
                        lo, hi = BAR.wilson(right, n)
                        blo, bhi = BAR.lineage_interval(clusters, seed=f"{spec.name}:{rel}:{cls}:{org}:{tname}")
                        row = dict(contest=spec.name, relation=rel, cls=cls, organism=org, truth=tname,
                                   use=MX.LABELS[use], half=half, units=len(part),
                                   **({"no_unit": no_unit} if half == "both" else {}),  # in no half: with both alone
                                   **{k: c[k] for k in DROPS}, judged=n,
                                   judged_units=FO.judged_units(judged, lambda j: j[3].unit), left_out_seen=left,
                                   right=right, other_right=round(c["other_right_expected"], 2), neither=c["neither"],
                                   record_lacks_truth=c["record_lacks_truth"],
                                   **({"statement_could_not_name": c["statement_could_not_name"]}
                                      if spec.could_name else {}),
                                   share=round(right / n, 4) if n else "",
                                   low=round(lo, 4) if n else "", high=round(hi, 4) if n else "",
                                   lineage_low=round(blo, 4) if n else "", lineage_high=round(bhi, 4) if n else "",
                                   lineages=len({x for x, _ in clusters}))
                        barred = use == MX.ACCURACY and rel not in spec.no_bar and tname != WIDER
                        if use == MX.ACCURACY and tname != WIDER:
                            measured[half].append((right, n))
                        if barred and (spec.kind == CHALLENGER or spec.as_challenger):
                            for b in BAR.BARS:
                                row[f"cell_{b:.2f}"] = BAR.outcome([(right, n)], bar=b)
                            cells[half].append((right, n))
                        elif tname == WIDER:
                            row["note"] = "printed beside: the wider rule for duplicates"
                        elif use == MX.AGREEMENT:
                            row["note"] = "agreement of two alignments, never accuracy"
                        elif rel in spec.no_bar:
                            row["note"] = "reported without a bar"
                        rows.append(row)
                        if tname == WIDER or half == "both":
                            continue
                        mine = [_unit_row(spec, rel, cls, org, tname, use, half, u, side, other, t)
                                for u, side, other, t in judged]
                        written += mine
                        judged_all.extend(mine)
                        if gone:
                            judged_all.extend(_unit_row(spec, rel, cls, org, tname, use, half, u, side, other, t)
                                              for u, side, other, t in evaluate(gone, table, cell, lineage)[1])
                        if half == "open":
                            for x in mine:
                                h = hashlib.sha256(f"{SEED}:{org}:{x['gene_id']}:{x['read']}:{x['target']}".encode())
                                listed.append(((rel, cls), (h.hexdigest(), tname), x))
            word = None
            for half in FO.HALVES:
                ms_ = measured[half]
                total = dict(contest=spec.name, relation=rel, cls=cls, organism="all", truth="all", half=half,
                             kind=spec.kind, judged=sum(n for _, n in ms_), right=sum(r for r, _ in ms_),
                             cells_with_30=sum(1 for _, n in ms_ if n >= BAR.MIN_UNITS))
                if spec.run and (spec.kind == CHALLENGER or spec.as_challenger) and rel not in spec.no_bar:
                    prefix = "outcome" if spec.kind == CHALLENGER else "as_challenger"
                    for b in BAR.BARS:
                        total[f"{prefix}_{b:.2f}"] = BAR.outcome(cells[half], bar=b) if cells[half] else "not_run"
                if word is None:  # the open half's, first: the word the engine copies
                    word = _word(spec, rel, total.get("outcome_0.90", "not_run"))
                total.update(word=word, judges=";".join(spec.truths.get(rel, ())),
                             agreement=";".join(spec.agreement.get(rel, ())), side=spec.side, default=spec.default,
                             command=command, commit=commit, label=label)
                if not spec.run:
                    total["note"] = "not run: " + spec.waits
                elif spec.kind == RULE:
                    total["note"] = "a rule in force: its word is the reading of the shares measured above"
                elif spec.kind == WITHDRAWN:
                    total["note"] = "withdrawn: the organism held out fails the line written before it was judged"
                elif spec.kind == NOT_SHOWN:
                    total["note"] = ("not shown to hold on the organism held out against the line written before it "
                                     "was judged: it does not separate in any relation; the open organisms' cells are "
                                     "printed as measured")
                elif spec.kind == MEASUREMENT:
                    total["note"] = ("a measurement: no statement separates the record's genes, so the answer is "
                                     "their tie")
                rows.append(total)
        out[rel] = rows
    if spec.line_class:
        verdicts = defaultdict(list)
        for rows in out.values():
            for r in rows:
                if (r.get("cls") == spec.line_class and r.get("organism") != "all" and r.get("use") == MX.LABELS[MX.ACCURACY]
                        and r.get("truth") != WIDER and r.get("judged", 0) >= BAR.MIN_UNITS):
                    r["line"] = line_verdict(r["right"], r["judged"])
                    verdicts[r["half"]].append(r["line"])
        word = "no" if "fails" in verdicts["open"] else "yes"
        for rows in out.values():
            for r in rows:
                if r.get("organism") == "all" and r.get("cls") == spec.line_class:
                    r["word"] = word
                    r["line"] = ";".join(sorted(set(verdicts[r["half"]]))) or "no cell of 30 judged units"
    chosen = []
    for key in sorted({k for k, _, _ in listed}):
        hs = sorted(((h, r) for k, h, r in listed if k == key), key=lambda x: x[0])
        chosen += [r for _, r in hs[:LISTED]]
    order = {h: i for i, h in enumerate(FO.HALVES)}

    def ranked(xs):
        return sorted(xs, key=lambda x: (order[x["half"]], x["relation"], x["cls"], x["organism"], x["truth"],
                                         x["gene_id"], x["read"]))

    run_contest.units = ranked(written)
    run_contest.judged = ranked(judged_all)
    return out, chosen


# --- the sizing table: every statement against sequence ----------------------------------------------------------


def _state(genes):
    return "0" if not genes else ("1" if len(genes) == 1 else "n")


STATEMENTS = ("record", "content", "place", "keys")
SIZE_COUNTS = ("no_truth", "truth_one", "truth_several", "truth_none") + tuple(
    f"{k}_{v}" for k in STATEMENTS for v in ("right", "another_gene", "agrees", "disagrees", "not_judged_forbidden"))
"""The counts of a row of the sizing table, each an integer in every row."""


def sizes(reference, tables, lineages=None):
    """Per organism, relation and pattern of the four statements (each silent `0`, one gene `1`, several `n`) of the
    retired ids, on each half of the sequence truth (`half`, `halves`): the ids, and where sequence names one gene,
    each statement that names one gene: right, another gene, or not judged (a forbidden cell; place through a chain as
    agreement). A pattern has a row of the open half only where ids of the open half show it, so that no statement of
    a sealed unit makes a published row; the retired ids of both halves by pattern are the counts' (`counts.py`)."""
    groups = defaultdict(list)
    for org, units in reference.items():
        for u in units:
            if u["set"] != "retired":
                continue
            pattern = "".join(_state(u[k]) for k in STATEMENTS)
            singles = {k: u[k][0] for k in STATEMENTS if len(u[k]) == 1}
            agree = "-" if len(singles) < 2 else ("agree" if len(set(singles.values())) == 1 else "differ")
            groups[(org, u["relation"], pattern, agree)].append((u, singles))
    rows = []
    for (org, rel, pattern, agree), us in sorted(groups.items()):
        seq = tables.get(("sequence", org))
        if seq is None:
            continue
        for half, part, left, _ in halves(us, seq, (lineages or {}).get(org), key=lambda m: m[0].key)[0]:
            if half == "open" and not part:
                continue
            c, judged = Counter(), []
            for u, singles in part:
                t = seq.get(u.key)
                if t is None:
                    c["no_truth"] += 1
                    continue
                c[f"truth_{t.kind}"] += 1
                if t.kind != "one":
                    continue
                judged.append(t)
                for k, g in singles.items():
                    if k == "place" and u["relation"] == "none":
                        continue
                    r_ = u["relation"] if k == "place" else None
                    cell = MX.allowed("sequence", k, r_, "other" if k == "keys" else None, MX.AGREEMENT)
                    if cell is None:
                        c[f"{k}_not_judged_forbidden"] += 1
                        continue
                    tag = "agrees" if cell == MX.AGREEMENT else "right"
                    c[f"{k}_{tag if g == t.gene else ('disagrees' if cell == MX.AGREEMENT else 'another_gene')}"] += 1
            rows.append(dict(organism=org, relation=rel, pattern=pattern, single_statements=agree, half=half,
                             ids=len(part), judged_units=FO.judged_units(judged, lambda t: t.unit),
                             left_out_seen=left, **{k: c[k] for k in SIZE_COUNTS}))
    return rows


# --- keys against the run's own links through a shared identifier: its own rule -----------------------------------


def released_shared_identifier_answers(path, keys):
    """{(gene id, release): genes} of IDTrack's best answers that pass through a shared identifier, read from the
    sequence experiment's stored answers of the run's own label (`answers_<label>.jsonl.gz`, inferred links allowed)
    for the keys given only (a line of another key is skipped before its answer is used)."""
    import json

    out = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            r = json.loads(line)
            k = (r["gene_id"], int(r["release"]))
            if k not in keys or not r.get("bridges_allowed"):
                continue
            best = [c for c in r.get("candidates", ()) if c.get("best")]
            if best and any(kind in W.SHARED_IDENTIFIER_STEPS for c in best for kind in c.get("kinds", ())):
                out[k] = sorted({c["gene"].rsplit(".", 1)[0] for c in best})
    return out


def keys_against_shared_identifiers(reference, sequence_tables, released, lineages=None):
    """Where record and content are silent, keys against IDTrack's links through a shared identifier, by sequence,
    per organism, relation and half of the sequence truth (`halves`): right, another gene and none for each (an answer
    of several genes by the one scoring rule). The links are deleted when, in every cell of a half with at least
    `bar.MIN_UNITS` judged units, keys give at least nine tenths of their right answers and no more wrong ones; a row
    `all` per half gives that half's outcome. `released`: {organism: {(gene id, release): genes}}; an organism without
    stored answers is not judged (an empty side would hand the keys every cell)."""
    rows, verdicts = [], defaultdict(list)
    for org, units in sorted(reference.items()):
        table = sequence_tables.get(org)
        if table is None or org not in released:
            continue
        by_rel = defaultdict(list)
        for u in units:
            if u["set"] == "retired" and not u["record"] and not u["content"]:
                by_rel[u["relation"]].append(u)
        for rel, us in sorted(by_rel.items()):
            for half, part, left, _ in halves(us, table, (lineages or {}).get(org), key=lambda u: u.key)[0]:
                c, judged = Counter(), []
                for u in part:
                    t = table.get(u.key)
                    if t is None or t.kind != "one":
                        continue
                    MX.judge("sequence", "keys", how="other")
                    c["judged"] += 1
                    judged.append(t)
                    shared = released[org].get((u["gene_id"], u["read"]), [])
                    for side, genes in (("keys", u["keys"]), ("shared", shared)):
                        right, wrong, none = BAR.score(genes, t.gene)
                        c[f"{side}_right"] += right
                        c[f"{side}_another_gene"] += wrong
                        c[f"{side}_none"] += none
                if not c["judged"]:
                    continue
                row = dict(organism=org, relation=rel, half=half,
                           judged_units=FO.judged_units(judged, lambda t: t.unit), left_out_seen=left,
                           **{k: round(v, 2) for k, v in c.items()})
                if c["judged"] >= BAR.MIN_UNITS:
                    ok = (c["keys_right"] >= 0.9 * c["shared_right"]
                          and c["keys_another_gene"] <= c["shared_another_gene"])
                    row["verdict"] = "keys_suffice" if ok else "shared_identifiers_stay"
                    verdicts[half].append(ok)
                rows.append(row)
    outcomes = {h: ("not_run" if not verdicts[h] else
                    "delete_shared_identifiers" if all(verdicts[h]) else "keep_shared_identifiers_one_release")
                for h in FO.HALVES}
    return rows, outcomes


def write_tsv(path, rows, keys=None):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    keys = list(keys or [])
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)


def load_truths(organisms, reference, sequence, committees, molecules, expression):
    """{(truth, organism): truths.Table}, every table through `truths.py` (the fold applied there)."""
    from idtrack_reproducibility.experiments.expression_twice import sources as EXS

    tables = {}
    for org in organisms:
        genes = {u["gene_id"] for u in reference[org]}
        targets = {u["target"] for u in reference[org] if u["set"] == "retired"}
        (b,) = targets or {None}
        mine = TR.belongs_to(genes)
        tables[("sequence", org)] = TR.sequence(os.path.join(sequence, org, "sequence.tsv.gz"), b, TR.Regions(org))
        path = os.path.join(committees, f"ensembl_ids_{org}.tsv.gz")
        tables[("committees", org)] = TR.committees(path, b, "named")
        tables[(WIDER, org)] = TR.committees(path, b, "any")
        tables[("molecules", org)] = TR.molecules(molecules, b, mine)
        old, new = EXS.RELEASES[EXS.OLD]["ensembl"], EXS.RELEASES[EXS.NEW]["ensembl"]
        tables[("expression", org)] = TR.expression(expression, old, new, mine)
    return tables


def fresh_continued(label, organism, molecules, judged_before, judge=False):
    """Step `fresh_continued`: the first exception's fresh test continued (`tables.fresh_continued`), in
    `<label>/fresh_continued/`: the counts after each library (`counts.tsv`, the open half's units, no verdict); with
    `judge`, the test judged at the library where the counts stop: its cells on the open half (`outcomes.tsv`) with
    the sealed half and both in the twin (`outcomes_sealed.tsv`), and the judged units of the open half (`units.tsv`)
    and of the sealed half (`units_sealed.tsv`). The order: the libraries the fresh test is judged with that the first
    run's did not count, then the recount's further libraries (`recount.sources.FRESH_ORDER`) whose truth exists."""
    from idtrack_reproducibility.experiments.contests import tables as TB
    from idtrack_reproducibility.experiments.recount import sources as RS

    base = os.path.join(CFG.get().experiments, "contests", label)
    units = read_reference(os.path.join(base, "reference", f"{organism}.tsv.gz"))
    target = max(u["target"] for u in units if u["set"] == "retired")
    before = TB.libraries_judged_before(judged_before).get(organism, set())
    have = {lib for lib, _ in TR.molecule_pairs(molecules, target)}
    first = sorted(x for x in have if x not in before and x not in RS.FRESH_ORDER
                   and RS.LIBRARIES.get(x, {}).get("organism") == organism)
    order = first + [x for x in RS.FRESH_ORDER if x in have]
    belongs = TR.belongs_to({u["gene_id"] for u in units})
    lineages = TR.lineages(os.path.join(CFG.get().experiments, "sequence", "products", "full", organism,
                                        "queries.tsv.gz"))
    counts, cells, judged = TB.fresh_continued(units, molecules, target, belongs, sorted(before), order, judge,
                                               lineages, organism)
    command = (f"python -m {MODULE} --label {label} --organism {organism} --molecules <recount truth> "
               f"--judged-before <the first run's truths table> --fresh-continued" + (" --judge" if judge else ""))
    commit = commit_of(os.path.dirname(os.path.abspath(__file__)))
    for r in counts + cells:
        r.update(command=command, commit=commit, label=label)
    out = os.path.join(base, "fresh_continued")
    os.makedirs(out, exist_ok=True)
    write_tsv(os.path.join(out, "counts.tsv"), [dict(r, organism=organism) for r in counts])
    for r in counts:
        print(r["library"], "fresh judged on the open half, wording (i), one assembly:",
              r[f"{TB.WORDINGS[0]}_same_judged"], "judged here" if r["judged_here"] else "")
    if judge:
        write_twins(os.path.join(out, "outcomes.tsv"), cells, [organism])
        pub, sealed = split(judged, [organism])
        cols = ("organism", "relation", "wording", "half", "unit", "library", "gene_id", "read", "target", "holder",
                "truth_gene", "truth_detail", "holder_right")
        write_tsv(os.path.join(out, "units.tsv"), pub, cols)
        write_tsv(os.path.join(out, "units_sealed.tsv"), sealed, cols)


def _readings(base, organisms):
    """The rows of the step `scheme_readings` of every organism that has them, both halves."""
    out = []
    for o in organisms:
        for path in (os.path.join(base, "schemes", f"{o}{x}.tsv") for x in ("", "_sealed")):
            if not os.path.exists(path):
                continue
            with open(path, newline="") as f:
                out += [dict(r, organism=o) for r in csv.DictReader(f, delimiter="\t")]
    return out


def _old_keys(path, organisms, reference, molecules):
    """{organism: keys of the molecules' rows (open or sealed) of the libraries an earlier run judged with}."""
    from idtrack_reproducibility.experiments.contests import tables as TB

    libs = TB.libraries_judged_before(path)
    out = {}
    for o in organisms:
        if not libs.get(o):
            continue
        b = max(u["target"] for u in reference[o] if u["set"] == "retired")
        t = TR.molecules(molecules, b, TR.belongs_to({u["gene_id"] for u in reference[o]}), libraries_only=libs[o])
        out[o] = set(t.rows) | set(t.sealed)
    return out


def run(label, organisms, sequence, committees, molecules, expression, released="", sizes_only=False,
        truth_store="", judged_before="", retired="", schemes=""):
    from idtrack_reproducibility.experiments.contests import tables as TB

    base = os.path.join(CFG.get().experiments, "contests", label)
    reference = {o: read_reference(os.path.join(base, "reference", f"{o}.tsv.gz")) for o in organisms}
    tables = load_truths(organisms, reference, sequence, committees, molecules, expression)
    lineages = {o: TR.lineages(os.path.join(sequence, o, "queries.tsv.gz")) for o in organisms}
    write_tsv(os.path.join(base, "truths.tsv"),
              [dict(truth=t, organism=o, rows=len(tb.rows), **tb.counts) for (t, o), tb in sorted(tables.items())])
    command = (f"python -m {MODULE} --label {label} " + " ".join(f"--organism {o}" for o in organisms)
               + " --sequence <sequence products> --committees <committees tables> --molecules <recount truth> "
                 "--expression <expression truth> --truth <truth store>")
    commit = commit_of(os.path.dirname(os.path.abspath(__file__)))
    write_twins(os.path.join(base, "sizes.tsv"), sizes(reference, tables, lineages), organisms)
    write_tsv(os.path.join(base, "matrix.tsv"), MX.table())
    if sizes_only:
        return
    committee_db = {o: TR.committee_database(os.path.join(committees, f"ensembl_ids_{o}.tsv.gz")) for o in organisms}
    readings = _readings(base, organisms) if schemes else None
    separator_units = []
    first_run = dict(tables)
    if judged_before:  # the first exception keeps the libraries it was first judged with; fresh genes are judged apart
        libs = TB.libraries_judged_before(judged_before)
        for o in organisms:
            first_run[("molecules", o)] = TR.molecules(molecules, max(
                u["target"] for u in reference[o] if u["set"] == "retired"), TR.belongs_to(
                {u["gene_id"] for u in reference[o]}), libraries_only=libs.get(o, set()))
    for spec in CONTESTS:
        if spec.name == "scheme_rules" and readings is not None:
            continue
        per_relation, chosen = run_contest(spec, reference, first_run if spec.name == "first_exception" else tables,
                                           lineages, command, commit, label, committee_db)
        if spec.name == "first_exception" and judged_before:
            for rows in per_relation.values():
                for r in rows:
                    if r["organism"] == "all":
                        r["note"] = ("judged by the libraries of its first run; the genes no library of that run "
                                     "judged decide, by the bar on their own, whether the tie becomes the gene that "
                                     "holds the transcripts (`first_exception_fresh_<relation>.tsv`)")
        for rel, rows in per_relation.items():
            write_twins(os.path.join(base, "outcomes", f"{spec.name}_{rel}.tsv"), rows, organisms)
            print(spec.name, rel, sorted({(r["cls"], r["word"]) for r in rows if r["organism"] == "all"}))
        write_tsv(os.path.join(base, "listed", f"{spec.name}.tsv"), split(chosen, organisms)[0])
        write_twins(os.path.join(base, "units", f"{spec.name}.tsv"), run_contest.units, organisms)
        if spec.name == KEYS_RULE:
            separator_units = run_contest.judged
    write_twins(os.path.join(base, "tables", "keys_by_database.tsv"),
                TB.keys_by_database(reference, tables, committee_db, separator_units), organisms)
    write_tsv(os.path.join(base, "tables", "key_continuity.tsv"), TB.key_continuity(base, organisms))
    if released:
        answers = {}
        for org in organisms:
            path = os.path.join(sequence, org, f"answers_{released}.jsonl.gz")
            if not os.path.exists(path):
                raise SystemExit(f"contests: --released {released}: no stored answers {path}")
            answers[org] = released_shared_identifier_answers(path, {k[:2] for k in tables[("sequence", org)].rows})
        rows, outcomes = keys_against_shared_identifiers(reference, {o: tables[("sequence", o)] for o in organisms},
                                                         answers, lineages)
        rows += [dict(organism="all", half=h, outcome=outcomes[h], command=command + f" --released {released}",
                      commit=commit, label=label) for h in FO.HALVES]
        write_twins(os.path.join(base, "outcomes", "keys_against_shared_identifiers_by_sequence.tsv"), rows,
                    organisms)
    if judged_before:
        cells, units = TB.first_exception_fresh(reference, tables, _old_keys(judged_before, organisms, reference,
                                                                           molecules), organisms, lineages)
        for r in cells:
            r.update(command=command + " --judged-before <the earlier run's truths table>", commit=commit, label=label)
        for rel in RELATIONS:
            write_twins(os.path.join(base, "outcomes", f"first_exception_fresh_{rel}.tsv"),
                        [r for r in cells if r["relation"] == rel], organisms)
        write_twins(os.path.join(base, "units", "first_exception_fresh.tsv"), units, organisms)
    if readings is not None:
        rows, units = TB.scheme_rules(readings, schemes)
        spec = BY_NAME["scheme_rules"]
        for rel in RELATIONS:
            mine = [dict(contest=spec.name, **r, kind=spec.kind, side=spec.side, default=spec.default,
                         command=command + " --schemes <the association experiment's units>", commit=commit,
                         label=label) for r in rows if r["relation"] == rel]
            write_twins(os.path.join(base, "outcomes", f"scheme_rules_{rel}.tsv"), mine or [dict(
                contest=spec.name, relation=rel, units=0, word="read", note="no unit: no string read at a release of "
                                                                            "this relation to the target")], [])
        write_tsv(os.path.join(base, "listed", "scheme_rules.tsv"), [])
        write_twins(os.path.join(base, "units", "scheme_rules.tsv"), units, [])
    if retired:
        recs = {}
        for o in organisms:
            for fold in ("open", "sealed"):  # the recount's retired units of each half (its own files)
                path = os.path.join(retired, f"{o}_units_{fold}.tsv")
                if os.path.exists(path):
                    with open(path, newline="") as f:
                        recs.setdefault(o, []).extend(csv.DictReader(f, delimiter="\t"))
        rows, units = TB.place_where_record_ends_by_molecules(reference, recs, tables, lineages)
        for r in rows:
            r.update(command=command + " --retired <the recount's retired units>", commit=commit, label=label)
        write_twins(os.path.join(base, "tables", "place_where_record_ends_by_molecules.tsv"), rows, organisms)
        write_twins(os.path.join(base, "units", "place_where_record_ends_by_molecules.tsv"), units, organisms)
    TB.write_all(base, reference, tables, lineages, committees, truth_store or CFG.get().truth, committee_db,
                 organisms)


# --- an organism held out of development: the rules of place judged once, against a line written beforehand ------

HELD_OUT_RULES = (("nearest_place_as_separator", "nearest_place", "side"),
                  ("identical_place", "place_where_record_silent", "side"), ("content_and_place_differ", "differ", "other"),
                  ("keys_as_separator", "keys", "side"))
NOT_HELD_OUT = ("second_origin_against_record", "place_and_keys_against_record")
KEYS_RULE = "keys_as_separator"  # judged on the organism held out against its own line (`organism_line`)
LINE = 0.90  # holds where the lower bound reaches it; fails where the upper bound is below it


def line_verdict(right, n, line=LINE, min_units=BAR.MIN_UNITS):
    """The held-out line: `holds at the bar`, `fails`, `measured, short of the bar`, or `under 30 units` (no
    conclusion)."""
    if n < min_units:
        return f"under {min_units} units: no conclusion"
    lo, hi = BAR.wilson(right, n)
    return "holds at the bar" if lo >= line else "fails" if hi < line else "measured, short of the bar"


def organism_line(lines, rule=KEYS_RULE, min_units=BAR.MIN_UNITS):
    """The line of a rule over the relations of the organism held out, written before it was judged: the rule holds
    only where at least one relation has `min_units` judged units and every relation with that many holds at the bar
    (each relation a cell of its own; a relation with fewer judged units is printed and judges nothing). Every other
    case, a relation that fails or is short of the bar, or no relation with enough units, is `does not hold`."""
    cells = [x for x in lines if x["rule"] == rule and x["relation"] in RELATIONS]
    full = [x for x in cells if x["judged"] >= min_units]
    holds = bool(full) and all(x["verdict"] == "holds at the bar" for x in full)
    return "holds" if holds else "does not hold"


def _committee_units(path):
    """{(gene id, last release)} of the retired ids on the reference assembly that carried a committee record at
    their last release (identity columns only: no verdict is read)."""
    out = set()
    if os.path.exists(path):
        with gzip.open(path, "rt", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["retired"] == "1" and r["reference_at_last"] == "1" and (r["d_id"] or r["a_id"]):
                    out.add((r["gene_id"], int(r["last_release"])))
    return out


def held_out(label, organism, committees, units_only=False):
    """The contests on an organism held out of development: every unit judged once, the committees the one judge;
    `held_out/<organism>/units.tsv` first (the units of each rule and relation, and those that carried a committee
    record, before any is judged: a measure over every half with the package as the instrument), then the outcome
    files and `line_sealed.tsv`: per rule of place and relation, the share right on both halves with its interval and
    the line written before (`line_verdict`). Nothing was developed on the organism, so every half of its outcomes is
    held out (`fold.held_out`): the outcomes lie in the sealed twins, the listed and judged units and the line in
    sealed files alone; the published outcome files hold the rows that judge nothing, with no count of units."""
    base = os.path.join(CFG.get().experiments, "contests", label)
    out = os.path.join(base, "held_out", organism)
    units = read_reference(os.path.join(base, "reference", f"{organism}.tsv.gz"))
    path = os.path.join(committees, f"ensembl_ids_{organism}.tsv.gz")
    named = _committee_units(path)
    committee = TR.committee_database(path)
    sizes = []
    for spec in CONTESTS:
        c = Counter()
        for u in units:
            found = spec.cls(u)
            for x in (found if isinstance(found, list) else [found] if found else []):
                c[(x[0], u["relation"], "units")] += 1
                c[(x[0], u["relation"], "with_committee_record")] += int((u["gene_id"], u["read"]) in named
                                                                        and u["set"] == "retired")
                if "keys" in x[3]:
                    through = bool(committee) and committee in u.get("keys_by", {}).get(x[1], ())
                    c[(x[0], u["relation"], "keys_through_committee_record")] += int(through)
                    c[(x[0], u["relation"], "keys_through_committee_record_only")] += int(
                        through and set(u.get("keys_by", {}).get(x[1], ())) == {committee})
        for (cls, rel, what), n in sorted(c.items()):
            if what == "units":
                sizes.append(dict(contest=spec.name, cls=cls, relation=rel, units=n,
                                  with_committee_record=c[(cls, rel, "with_committee_record")],
                                  keys_through_committee_record=c[(cls, rel, "keys_through_committee_record")],
                                  keys_through_committee_record_only=c[
                                      (cls, rel, "keys_through_committee_record_only")]))
    write_tsv(os.path.join(out, "units.tsv"), sizes)
    if units_only:
        return
    b = max(u["target"] for u in units if u["set"] == "retired")
    tables = {("committees", organism): TR.committees(path, b, "named"),
              (WIDER, organism): TR.committees(path, b, "any")}
    write_tsv(os.path.join(out, "truths.tsv"),
              [dict(truth=t, organism=o, rows=len(tb.rows), **tb.counts) for (t, o), tb in sorted(tables.items())])
    command = f"python -m {MODULE} --label {label} --organism {organism} --committees <committees tables> --held-out"
    commit = commit_of(os.path.dirname(os.path.abspath(__file__)))
    reference = {organism: units}
    lines = []
    for spec in CONTESTS:
        if spec.name in NOT_HELD_OUT:
            spec = dataclasses.replace(spec, run=False, waits="not judged on an organism held out: it is judged "
                                                               "once, for the contests declared for it")
        per_relation, chosen = run_contest(spec, reference, tables, {}, command, commit, label,
                                           {organism: committee})
        for rel, rows in per_relation.items():
            write_twins(os.path.join(out, "outcomes", f"{spec.name}_{rel}.tsv"), rows, [organism], JUDGES_NOTHING)
            for name, cls, which in HELD_OUT_RULES:
                if spec.name != name:
                    continue
                for r in rows:
                    if r.get("truth") != "committees" or r.get("cls") != cls or r.get("organism") != organism \
                            or r.get("half") != "both":
                        continue
                    n = r["judged"]
                    right = r["right"] if which == "side" else int(round(r["other_right"]))
                    lo, hi = BAR.wilson(right, n)
                    lines.append(dict(rule=name, relation=rel, organism=organism, half="both", judge="committees",
                                      judged=n, right=right,
                                      share=round(right / n, 4) if n else "", low=round(lo, 4) if n else "",
                                      high=round(hi, 4) if n else "", line=LINE, verdict=line_verdict(right, n),
                                      side="the place's gene" if which == "other" else spec.side,
                                      record_lacks_truth=r["record_lacks_truth"],
                                      dropped_forbidden_cell=r["dropped_forbidden_cell"], command=command,
                                      commit=commit, label=label))
        write_tsv(os.path.join(out, "listed", f"{spec.name}_sealed.tsv"), split(chosen, [organism])[1])
        write_tsv(os.path.join(out, "units", f"{spec.name}_sealed.tsv"), split(run_contest.units, [organism])[1])
    lines.append(dict(rule=KEYS_RULE, relation="every relation", organism=organism, half="both", judge="committees",
                      judged=sum(x["judged"] for x in lines if x["rule"] == KEYS_RULE),
                      right=sum(x["right"] for x in lines if x["rule"] == KEYS_RULE), line=LINE,
                      verdict=organism_line(lines), side=BY_NAME[KEYS_RULE].side, command=command, commit=commit,
                      label=label))
    write_tsv(os.path.join(out, "line_sealed.tsv"), split(lines, [organism])[1])
    print(f"{organism}: {len(lines)} lines of the rules judged, in the sealed files")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--label", required=True)
    ap.add_argument("--organism", action="append", required=True)
    ap.add_argument("--sequence", default="", help="the sequence experiment's products of the scope full")
    ap.add_argument("--committees", default="", help="the committees experiment's tables (read by the contests and "
                                                     "by --held-out)")
    ap.add_argument("--molecules", default="", help="the recount experiment's truth folder")
    ap.add_argument("--expression", default="", help="the expression experiment's truth table")
    ap.add_argument("--truth", default="", help="the truth store (Ensembl's cross-references, NCBI's pairing); "
                                                "default the configured one")
    ap.add_argument("--judged-before", default="", help="the published truths table of an earlier run: the first "
                                                        "exception is judged again on genes its libraries never judged")
    ap.add_argument("--retired", default="", help="the recount experiment's retired units of the open half: the "
                                                  "identical place where the record ends judged by molecules")
    ap.add_argument("--schemes", default="", help="the association experiment's units: the scheme rules' readings "
                                                  "(step `scheme_readings`) judged by the papers' lead variants")
    ap.add_argument("--released", default="", help="the label of IDTrack's stored answers in the sequence "
                                                   "experiment (the run's own): keys against its links through a "
                                                   "shared identifier")
    ap.add_argument("--fresh-continued", action="store_true", help="the first exception's fresh test continued over "
                                                                    "the recount's further libraries: the counts")
    ap.add_argument("--judge", action="store_true", help="with --fresh-continued: judge it where the counts stop")
    ap.add_argument("--sizes-only", action="store_true", help="write the sizes table, the truths' counts and the "
                                                                 "matrix, and run no contest (to read the sizes first)")
    ap.add_argument("--held-out", action="store_true", help="an organism held out of development: the committees "
                                                             "judge every unit once, against the line written before")
    ap.add_argument("--units-only", action="store_true", help="with --held-out: write the units of each rule and stop")
    a = ap.parse_args(argv)
    if not a.fresh_continued and not a.committees:  # an argument is required by the modes that read it
        ap.error("--committees is required but with --fresh-continued")
    if a.fresh_continued:
        for o in a.organism:
            fresh_continued(a.label, o, a.molecules, a.judged_before, a.judge)
        return
    if a.held_out:
        for o in a.organism:
            held_out(a.label, o, a.committees, a.units_only)
        return
    run(a.label, a.organism, a.sequence, a.committees, a.molecules, a.expression, a.released, a.sizes_only, a.truth,
        a.judged_before, a.retired, a.schemes)


if __name__ == "__main__":
    main()
