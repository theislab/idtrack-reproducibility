"""Step `contests`: the contests, each judged on the open half of each truth by the one bar (docs/experiments/contests.md).

    python -m idtrack_reproducibility.experiments.contests.contest --label <label> --organism <o> [--organism ...]
        --sequence <sequence products folder> --committees <committees tables folder>
        --molecules <recount truth folder> --expression <expression truth table>

Reads the reference's rows (`<experiments>/contests/<label>/reference/<organism>.tsv.gz`) and the truths, through
`truths.py` alone (the fold applied there, before any row is joined to a unit); asks `matrix.judge` before a truth
judges a statement; writes under `<experiments>/contests/<label>/`:

- `outcomes/<contest>.tsv`: per class of the contest, per organism and truth, the units, what was dropped and why,
  the judged discordant units, the challenger right with its Wilson interval, and the outcome at each bar; a row
  `all` per class with the outcome over every organism, the default, the command and the commits;
- `sizes.tsv`: the table of the statements against sequence that sizes the others (the first contest);
- `listed/<contest>.tsv`: ten judged units per class, chosen by a seeded hash of the unit, with both sides and the truth;
- `matrix.tsv`: which truth may judge which statement.
"""
import argparse
import csv
import gzip
import hashlib
import os
import subprocess
from collections import Counter, defaultdict

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.contests import bar as BAR
from idtrack_reproducibility.experiments.contests import matrix as MX
from idtrack_reproducibility.experiments.contests import truths as TR

SEED = "contests-2026-12-01"  # the seed of the listed units: the ten smallest hashes of `SEED:organism:unit`
LISTED = 10
MODULE = "idtrack_reproducibility.experiments.contests.contest"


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
            status, _, gene = r["top"].partition(":")
            u["top"] = (status, gene or None)
            units.append(u)
    return units


# --- rule B: separation among the genes the record names ---------------------------------------------------------


def separate_by_content(u, among):
    v = {g: u["votes"].get(g, 0) for g in among}
    top = max(v.values(), default=0)
    hit = [g for g, n in v.items() if n == top and top > 0]
    return hit[0] if len(hit) == 1 else None


def separate_by_place(u, among):
    for k in ("identical", "half", "overlap"):
        hit = [g for g in among if u["nearest"].get(g) == k]
        if hit:
            return hit[0] if len(hit) == 1 else None
    return None


def separate_by_keys(u, among):
    hit = [g for g in among if g in set(u["keys"])]
    return hit[0] if len(hit) == 1 else None


# --- the classes of each contest: (class, challenger gene, default genes, statements judged) ----------------------
#
# A class function takes a unit and returns None (not in the class) or (class name, challenger, default, sides), where
# `sides` lists the (statement, how) of the two sides for the matrix; `how` for place: `selecting` or `alone`.


def content_against_record(u):
    """Content against the gene record within one assembly: the record names one gene, content names one other."""
    if u["relation"] != "same" or len(u["record"]) != 1 or len(u["content"]) != 1 or u["content"] == u["record"]:
        return None
    cls = "id_listed" if u["own_listed"] else "id_retired"
    return cls, u["content"][0], u["record"], (("content", None), ("record", None))


def holder_at_target_against_first_holder(u):
    """A retired id whose first holder after its last release, walked by its record, reaches one gene of the target
    and the holder at the target (content) names one other."""
    if u["set"] != "retired" or len(u["first_reach"]) != 1 or len(u["content"]) != 1 or u["first_reach"] == u["content"]:
        return None
    return "retired", u["first_reach"][0], u["content"], (("content", None), ("content", None))


def separation_among_successors(u):
    """The record names several genes: separated by content, by nearest place, and where the two differ."""
    if u["set"] != "retired" or len(u["record"]) < 2:
        return None
    among = u["record"]
    c, p = separate_by_content(u, among), separate_by_place(u, among)
    if c and p and c != p:
        return "content_and_place_differ", c, [p], (("content", None), ("place", "selecting"))
    if c:
        return "by_content", c, among, (("content", None), ("record", None))
    if p:
        return "by_nearest_place", p, among, (("place", "selecting"), ("record", None))
    return None


def top_score_of_a_fork(u):
    """The record names several genes that nothing separates; the unique highest score inside one fork."""
    if u["set"] != "retired" or len(u["record"]) < 2:
        return None
    among = u["record"]
    if separate_by_content(u, among) or separate_by_place(u, among) or separate_by_keys(u, among):
        return None
    status, gene = u["top"]
    if status != "top":
        return None
    return "unique_top_score", gene, among, (("record", None), ("record", None))


def identical_place_where_record_silent(u):
    """Record and content name no gene of the target; the gene at the identical place names one."""
    if u["record"] or u["content"] or len(u["place"]) != 1 or u["own_listed"]:
        return None
    return u["relation"], u["place"][0], [], (("place", "alone"),)


def content_and_second_origin_against_record(u):
    """The record names one gene; content and a second origin (identical place or keys) name one other."""
    if len(u["record"]) != 1 or len(u["content"]) != 1 or u["content"] == u["record"]:
        return None
    c = u["content"][0]
    second = [k for k in ("place", "keys") if u[k] == [c]]
    if not second:
        return None
    return "with_" + "_and_".join(second), c, u["record"], (("content", None), ("record", None))


def keys_where_record_and_content_silent(u):
    """Record and content silent; keys name one gene (the comparator, the released link through a shared identifier,
    is read from stored answers when the contest is run)."""
    if u["record"] or u["content"] or len(u["keys"]) != 1:
        return None
    return u["relation"], u["keys"][0], [], (("keys", "other"),)


# --- the contests: what each compares, its truths per relation, its default ---------------------------------------

CONTESTS = {
    "content_against_record": dict(
        what="content against the gene record, one assembly (the id listed; the id retired)",
        cls=content_against_record, challenger="content", default="the record stands, contested",
        truths={"id_listed": {"same": ("molecules", "expression")},
                "id_retired": {"same": ("sequence", "molecules", "expression")}},
        sets={"molecules": "listed", "expression": "listed", "sequence": "retired"}, run=True),
    "holder_at_target_against_first_holder": dict(
        what="the holder at the target against the first holder (the challenger)",
        cls=holder_at_target_against_first_holder, challenger="first holder", default="the holder at the target",
        truths={"retired": {r: ("sequence", "committees") for r in ("same", "chain", "none")}},
        sets={"sequence": "retired", "committees": "retired"}, run=True),
    "separation_among_successors": dict(
        what="separation among recorded successors: by content, by nearest place, and where the two differ",
        cls=separation_among_successors, challenger="the separating kind (content where the two differ)",
        default="a tie of the record's genes (where the two differ: a tie of the two)",
        truths={c: {"chain": ("sequence",), "none": ("sequence",), "same": ("committees",)}
                for c in ("by_content", "by_nearest_place", "content_and_place_differ")},
        sets={"sequence": "retired", "committees": "retired"}, run=True),
    "top_score_of_a_fork": dict(
        what="the unique top score of a fork where nothing separates (Ensembl's score as the challenger)",
        cls=top_score_of_a_fork, challenger="the unique top score", default="a tie of the record's genes",
        truths={"unique_top_score": {r: ("sequence",) for r in ("same", "chain", "none")}},
        sets={"sequence": "retired"}, run=True),
    "identical_place_where_record_silent": dict(
        what="identical place where the record and the content are silent",
        cls=identical_place_where_record_silent, challenger="identical place", default="decides",
        truths={"same": {"same": ("committees", "expression")},
                "chain": {"chain": ("committees", "molecules", "expression")}},
        agreement={"chain": ("sequence",)}, no_bar=("same",),
        sets={"committees": "retired", "molecules": "listed", "expression": "listed", "sequence": "retired"}, run=True),
    "content_and_second_origin_against_record": dict(
        what="content and a second origin against the record", cls=content_and_second_origin_against_record,
        challenger="content with a second origin", default="the record stands, contested",
        truths={}, sets={}, run=False, waits="the second origin of keys: graph format 7"),
    "keys_against_shared_identifiers": dict(
        what="keys at the target against the released links through a shared identifier, record and content silent",
        cls=keys_where_record_and_content_silent, challenger="keys",
        default="the shared identifiers stay one release as a labelled last kind",
        truths={}, sets={}, run=False, waits="the keys: graph format 7 (`shared_identifiers` runs it then)"),
    "scheme_rules": dict(
        what="a string read as the identifier its form embeds, by the schemes the graph measures",
        cls=lambda u: None, challenger="the scheme's reading", default="read",
        truths={}, sets={}, run=False,
        waits="the schemes of graph format 7's record and the readings that read them (`schemes.py`); its judge is "
              "the association catalogue's lead variants"),
}


# --- keys against the released links through a shared identifier: its own rule ----------------------------------

SHARED_STEP_KINDS = ("bridge_near", "bridge_far", "shared_identifier")


def released_shared_identifier_answers(path, keys):
    """{(gene id, release): genes} of the released package's best answers that pass through a shared identifier, read
    from the sequence experiment's stored answers (`answers_<label>.jsonl.gz`, inferred links allowed) for the keys
    given only (the open half's: a line of another key is skipped before its answer is used)."""
    import json

    out = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            r = json.loads(line)
            k = (r["gene_id"], int(r["release"]))
            if k not in keys or not r.get("bridges_allowed"):
                continue
            best = [c for c in r.get("candidates", ()) if c.get("best")]
            if best and any(kind in SHARED_STEP_KINDS for c in best for kind in c.get("kinds", ())):
                out[k] = sorted({c["gene"].rsplit(".", 1)[0] for c in best})
    return out


def keys_against_shared_identifiers(reference, sequence_tables, released):
    """Where record and content are silent, keys against the released links through a shared identifier, by sequence:
    right, another gene and none for each (an answer of several genes by the one scoring rule). The links are deleted
    when, in every organism with at least `bar.MIN_UNITS` judged units, keys give at least nine tenths of their right
    answers and no more wrong ones. `released`: {organism: {(gene id, release): genes}}."""
    rows, verdicts = [], []
    for org, units in sorted(reference.items()):
        table = sequence_tables.get(org)
        c = Counter()
        for u in units:
            if u["set"] != "retired" or u["record"] or u["content"]:
                continue
            if table is None or u.key in table.sealed:
                continue
            t = table.get(u.key)
            if t is None or t.kind != "one":
                continue
            MX.judge("sequence", "keys", how="other")
            c["judged"] += 1
            for side, genes in (("keys", u["keys"]), ("shared", released.get(org, {}).get((u["gene_id"], u["read"]), []))):
                right, wrong, none = BAR.score(genes, t.gene)
                c[f"{side}_right"] += right
                c[f"{side}_another_gene"] += wrong
                c[f"{side}_none"] += none
        row = dict(organism=org, **{k: round(v, 2) for k, v in c.items()})
        if c["judged"] >= BAR.MIN_UNITS:
            ok = c["keys_right"] >= 0.9 * c["shared_right"] and c["keys_another_gene"] <= c["shared_another_gene"]
            row["verdict"] = "keys_suffice" if ok else "shared_identifiers_stay"
            verdicts.append(ok)
        rows.append(row)
    outcome = ("not_run" if not verdicts else
               "delete_shared_identifiers" if all(verdicts) else "keep_shared_identifiers_one_release")
    return rows, outcome


def evaluate(units, truth, judge_cell):
    """Judge class members against one truth (open rows only): counts, and the judged rows."""
    c, judged = Counter(), []
    for u, challenger, default in units:
        c["units"] += 1
        reason = judge_cell(u)
        if reason:
            c[reason] += 1
            continue
        if u.key in truth.sealed:
            c["dropped_sealed"] += 1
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
        right_c = t.gene == challenger
        right_d = BAR.score(default, t.gene)[0]
        c["challenger_right"] += int(right_c)
        c["default_right_expected"] += right_d
        c["neither"] += int(not right_c and t.gene not in default)
        judged.append((u, challenger, default, t))
    return c, judged


def _dedupe_earliest(members, truth):
    """One unit per gene id: the earliest release read among the class members the truth holds a row for (sealed rows
    counted as held), else the earliest release read."""
    best = {}
    for m in members:
        u = m[0]
        held = u.key in truth.rows or u.key in truth.sealed
        g = u["gene_id"]
        rank = (not held, u["read"])
        if g not in best or rank < best[g][0]:
            best[g] = (rank, m)
    return [m for _, m in best.values()]


def commit_of(path):
    try:
        head = subprocess.run(["git", "-C", path, "rev-parse", "--short=7", "HEAD"], capture_output=True, text=True)
        dirty = subprocess.run(["git", "-C", path, "status", "--porcelain", "--", "src"], capture_output=True, text=True)
        return head.stdout.strip() + ("+changes" if dirty.stdout.strip() else "") if head.returncode == 0 else "unknown"
    except OSError:
        return "unknown"


def run_contest(name, spec, reference, tables, command, commit, label):
    """Rows of the outcome table and the listed units of one contest."""
    rows, listed = [], []
    members = defaultdict(lambda: defaultdict(list))  # cls -> organism -> [(unit, challenger, default, sides)]
    for org, units in reference.items():
        for u in units:
            found = spec["cls"](u)
            if found:
                cls, ch, de, sides = found
                members[cls][org].append((u, ch, de, sides))
    classes = sorted(set(members) | set(spec["truths"])) or ["all"]  # a contest with no unit today still says so
    for cls in classes:
        cells = []
        relations = spec["truths"].get(cls, {})
        agreement = spec.get("agreement", {}).get(cls, ())
        for org in sorted(reference):
            ms = members[cls].get(org, [])
            size = dict(all=len(ms), retired=sum(1 for m in ms if m[0]["set"] == "retired"),
                        listed=sum(1 for m in ms if m[0]["set"] == "listed"))
            truth_names = sorted({t for ts in relations.values() for t in ts} | set(agreement))
            if not spec["run"] or not truth_names:
                rows.append(dict(contest=name, cls=cls, organism=org, truth="", use="", units=size["all"],
                                 units_retired=size["retired"], units_listed=size["listed"],
                                 note="not run: " + spec.get("waits", "no truth for this class")))
                continue
            for tname in truth_names:
                use = MX.AGREEMENT if tname in agreement else MX.ACCURACY
                table = tables.get((tname, org))
                if table is None:
                    continue
                pool = [m for m in ms if m[0]["set"] == spec["sets"][tname]]

                def cell_allowed(u, sides=None, tname=tname, use=use, m_sides={id(m[0]): m[3] for m in pool}):
                    allowed_here = tname in relations.get(u["relation"], ()) or (
                        use == MX.AGREEMENT and u["relation"] == cls)
                    for st, how in m_sides[id(u)]:
                        if MX.allowed(tname, st, u["relation"] if st == "place" else None, how, use) is None:
                            return "dropped_forbidden_cell"
                    if not allowed_here:
                        return "dropped_judged_by_another_truth"
                    return None

                if tname in ("molecules", "expression"):
                    pool = _dedupe_earliest(pool, table)
                c, judged = evaluate([(m[0], m[1], m[2]) for m in pool], table, cell_allowed)
                n, right = c["judged"], c["challenger_right"]
                lo, hi = BAR.wilson(right, n)
                row = dict(contest=name, cls=cls, organism=org, truth=tname, use=MX.LABELS[use], units=len(pool),
                           units_retired=sum(1 for m in pool if m[0]["set"] == "retired"),
                           units_listed=sum(1 for m in pool if m[0]["set"] == "listed"),
                           **{k: c[k] for k in ("dropped_forbidden_cell", "dropped_judged_by_another_truth",
                                                 "dropped_sealed", "dropped_no_truth",
                                                 "dropped_truth_several", "dropped_truth_none")},
                           judged=n, challenger_right=right, default_right=round(c["default_right_expected"], 2),
                           neither=c["neither"], share=round(right / n, 4) if n else "",
                           low=round(lo, 4) if n else "", high=round(hi, 4) if n else "")
                if use == MX.ACCURACY and cls not in spec.get("no_bar", ()):
                    for b in BAR.BARS:
                        row[f"cell_{b:.2f}"] = BAR.outcome([(right, n)], bar=b)
                    cells.append((right, n))
                else:
                    row["note"] = "agreement, never accuracy" if use == MX.AGREEMENT else "reported without a bar"
                rows.append(row)
                for u, ch, de, t in judged:
                    h = hashlib.sha256(f"{SEED}:{org}:{u['gene_id']}:{u['read']}:{u['target']}".encode()).hexdigest()
                    listed.append((cls, h, dict(contest=name, cls=cls, organism=org, truth=tname, gene_id=u["gene_id"],
                                                read=u["read"], target=u["target"], relation=u["relation"],
                                                challenger=ch, default=";".join(de), truth_gene=t.gene,
                                                truth_detail=t.detail, record=";".join(u["record"]),
                                                content=";".join(u["content"]), votes=";".join(
                                                    f"{g}:{k}" for g, k in sorted(u["votes"].items())),
                                                place=";".join(u["place"]))))
        if spec["run"] and cls not in spec.get("no_bar", ()) and relations:
            total = dict(contest=name, cls=cls, organism="all", truth="all", use="accuracy",
                         judged=sum(n for _, n in cells), challenger_right=sum(r for r, _ in cells),
                         cells_with_30=sum(1 for _, n in cells if n >= BAR.MIN_UNITS))
            for b in BAR.BARS:
                total[f"outcome_{b:.2f}"] = BAR.outcome(cells, bar=b)
            total.update(default=spec["default"], challenger=spec["challenger"], command=command, commit=commit,
                         label=label)
            if total["outcome_0.90"] == "not_run":
                total["note"] = "no cell reaches 30 judged discordant units: the default is kept"
            rows.append(total)
        elif not spec["run"]:
            rows.append(dict(contest=name, cls=cls, organism="all", truth="all", default=spec["default"],
                             challenger=spec["challenger"], note="not run: " + spec.get("waits", ""),
                             command=command, commit=commit, label=label,
                             units=sum(len(v) for v in members[cls].values())))
    chosen = []
    for cls in sorted({c for c, _, _ in listed}):
        hs = sorted(((h, r) for c, h, r in listed if c == cls), key=lambda x: (x[0], x[1]["truth"]))
        chosen += [r for _, r in hs[:LISTED]]
    return rows, chosen


# --- the sizing table: every statement against sequence ----------------------------------------------------------


def _state(genes):
    return "0" if not genes else ("1" if len(genes) == 1 else "n")


def sizes(reference, tables):
    """Per organism, relation and pattern of the four statements (each silent `0`, one gene `1`, several `n`): the
    retired ids of both halves, then on the open half where sequence names one gene, each statement that names one
    gene: right, another gene, or not judged (a forbidden cell; place through a chain as agreement)."""
    out = defaultdict(Counter)
    for org, units in reference.items():
        seq = tables.get(("sequence", org))
        for u in units:
            if u["set"] != "retired":
                continue
            pattern = "".join(_state(u[k]) for k in ("record", "content", "place", "keys"))
            singles = {k: u[k][0] for k in ("record", "content", "place", "keys") if len(u[k]) == 1}
            agree = "-" if len(singles) < 2 else ("agree" if len(set(singles.values())) == 1 else "differ")
            c = out[(org, u["relation"], pattern, agree)]
            c["retired_both_halves"] += 1
            if seq is None:
                continue
            if u.key in seq.sealed:
                c["sealed"] += 1
                continue
            t = seq.get(u.key)
            if t is None:
                c["no_truth"] += 1
                continue
            c[f"truth_{t.kind}"] += 1
            if t.kind != "one":
                continue
            for k, g in singles.items():
                how = "alone"  # in this table place names a gene: through a chain, agreement only
                rel = u["relation"] if k == "place" else None
                if k == "place" and u["relation"] == "none":
                    continue
                cell = MX.allowed("sequence", k, rel, how if k == "place" else ("other" if k == "keys" else None),
                                  MX.AGREEMENT)
                if cell is None:
                    c[f"{k}_not_judged_forbidden"] += 1
                    continue
                tag = "agrees" if cell == MX.AGREEMENT else "right"
                c[f"{k}_{tag if g == t.gene else ('disagrees' if cell == MX.AGREEMENT else 'another_gene')}"] += 1
    rows = []
    for (org, rel, pattern, agree), c in sorted(out.items()):
        rows.append(dict(organism=org, relation=rel, pattern=pattern, single_statements=agree, **c))
    return rows


def write_tsv(path, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    keys = []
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
        tables[("committees", org)] = TR.committees(os.path.join(committees, f"ensembl_ids_{org}.tsv.gz"), b)
        tables[("molecules", org)] = TR.molecules(molecules, b, mine)
        old, new = EXS.RELEASES[EXS.OLD]["ensembl"], EXS.RELEASES[EXS.NEW]["ensembl"]
        tables[("expression", org)] = TR.expression(expression, old, new, mine)
    return tables


def run(label, organisms, sequence, committees, molecules, expression, released="", sizes_only=False):
    base = os.path.join(CFG.get().experiments, "contests", label)
    reference = {o: read_reference(os.path.join(base, "reference", f"{o}.tsv.gz")) for o in organisms}
    tables = load_truths(organisms, reference, sequence, committees, molecules, expression)
    write_tsv(os.path.join(base, "truths.tsv"),
              [dict(truth=t, organism=o, rows=len(tb.rows), **tb.counts) for (t, o), tb in sorted(tables.items())])
    command = f"python -m {MODULE} --label {label} " + " ".join(f"--organism {o}" for o in organisms)
    commit = commit_of(os.path.dirname(os.path.abspath(__file__)))
    write_tsv(os.path.join(base, "sizes.tsv"), sizes(reference, tables))
    write_tsv(os.path.join(base, "matrix.tsv"), MX.table())
    if sizes_only:
        return
    for name, spec in CONTESTS.items():
        rows, chosen = run_contest(name, spec, reference, tables, command, commit, label)
        write_tsv(os.path.join(base, "outcomes", f"{name}.tsv"), rows)
        write_tsv(os.path.join(base, "listed", f"{name}.tsv"), chosen)
        print(name, [(r["cls"], r.get("outcome_0.90", r.get("note", ""))) for r in rows if r["organism"] == "all"])
    if released and any(u["keys"] for units in reference.values() for u in units):
        answers = {}
        for org in organisms:
            path = os.path.join(sequence, org, f"answers_{released}.jsonl.gz")
            seq = tables[("sequence", org)]
            if os.path.exists(path):
                answers[org] = released_shared_identifier_answers(path, {k[:2] for k in seq.rows})
        rows, outcome = keys_against_shared_identifiers(reference, {o: tables[("sequence", o)] for o in organisms},
                                                        answers)
        rows.append(dict(organism="all", outcome=outcome, command=command, commit=commit, label=label))
        write_tsv(os.path.join(base, "outcomes", "keys_against_shared_identifiers.tsv"), rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--label", required=True)
    ap.add_argument("--organism", action="append", required=True)
    ap.add_argument("--sequence", required=True, help="the sequence experiment's products of the scope full")
    ap.add_argument("--committees", required=True, help="the committees experiment's tables")
    ap.add_argument("--molecules", required=True, help="the recount experiment's truth folder")
    ap.add_argument("--expression", required=True, help="the expression experiment's truth table")
    ap.add_argument("--released", default="", help="the label of the released package's stored answers in the "
                                                   "sequence experiment, for the contest of keys (run once keys exist)")
    ap.add_argument("--sizes-only", action="store_true", help="write the sizes table, the truths' counts and the "
                                                                 "matrix, and run no contest (to read the sizes first)")
    a = ap.parse_args(argv)
    run(a.label, a.organism, a.sequence, a.committees, a.molecules, a.expression, a.released, a.sizes_only)


if __name__ == "__main__":
    main()
