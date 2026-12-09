"""The reach table and the reliability tables of an IDTrack tree's answers (`engine_answers.py`).

    python -m idtrack_reproducibility.experiments.reliability.tables --label <label> --reference-label <label>
        --organism <organism> ... --sequence <products> --committees <tables> --molecules <recount truth>
        --expression <expression truth>

**Reach** (`<label>/tables/reach.tsv`, the open half; its twin `reach_sealed.tsv`, the sealed half and both,
unpublished until the fold is opened): per organism, set of units (retired ids; listed ids), relation of the
assemblies and half, how many units each kind of statement answers where the kinds above it are silent (the tree's
`decided_by`, in the order the tree reads them), how many end in a tie, and how many get no answer. It reads no truth,
but every count is of IDTrack's answers, so it is split by `fold.halves` on the unit of the truths that judge the set
(`REACH_UNITS`): the sequence experiment's lineage for retired ids (as the contests' table of sizes), the gene id for
listed ids (the unit of molecules and of expression alike), sealed where any of those truths seals it, the sealed half
and both without the units seen of their experiments (`left_out_seen`), with the distinct units (`judged_units`).

**Reliability** (`<label>/tables/reliability.tsv`, `<label>/tables/reliability_by_kind.tsv`, the open half; their twins
`reliability_sealed.tsv` and `reliability_by_kind_sealed.tsv`, the sealed half and both, unpublished until the fold is
opened): for each class of answer (what decided it, the agreement, the relation of the assemblies, a fork among its
evidence), each truth the matrix allows for what decided it, and each half of that truth (`half`: the fold applied in
`truths.py`, split by `fold.halves` on the truth's own unit without the units of its experiment on the list of what was
seen, `left_out_seen`), the judged units, the expected share right by the one scoring rule (an answer of k genes scores
1/k where the truth's gene is among them), its Wilson interval, an interval by lineage (`lineage_low`, `lineage_high`)
and one by the truth's own unit (`truth_unit_low`, `truth_unit_high`: the committee's id for the committees' truth,
the gene for molecules and expression, the truth's lineage for the sequence), both drawn by `_lineage`, and the count
of units answered with exactly the truth's gene alone (`right_exact`, an integer, so that a cell under 30 judged units
is stated as a count). A tie is judged as the
statement that spoke first (the gene record or the content: one origin, Ensembl's mapping); an answer through a shared
identifier as keys through a committee's record (the committees never judge it, since the identifier may be the
committee's own). Molecules and expression keep one unit per gene, its earliest release read, as the contests do. A cell
under 30 judged units is printed and marked.
"""
import argparse
import csv
import gzip
import os
from collections import Counter, defaultdict

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.contests import bar as BAR
from idtrack_reproducibility.experiments.contests import contest as CT
from idtrack_reproducibility.experiments.contests import matrix as MX
from idtrack_reproducibility.experiments.contests import truths as TR

KINDS = ("same_release", "record", "content", "place", "shared_identifier", "tie")
TRUTHS = ("sequence", "committees", "molecules", "expression")
_SETS = dict(sequence="retired", committees="retired", molecules="listed", expression="listed")
# The truths whose unit splits the reach of each set into halves (`reach_unit`).
REACH_UNITS = dict(retired=("sequence",), listed=("molecules", "expression"))
MODULE = "idtrack_reproducibility.experiments.reliability.tables"


def statement_of(decided_by, relation):
    """The matrix's row of what decided an answer: (statement, relation, how)."""
    if decided_by in ("record", "same_release", "tie"):
        return "record", None, None
    if decided_by == "content":
        return "content", None, None
    if decided_by == "place":
        return "place", relation, None
    if decided_by == "shared_identifier":
        return "keys", None, "committee"
    raise ValueError(f"unknown kind {decided_by!r}")


def read_answers(path):
    with gzip.open(path, "rt", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def reach_unit(r, org, tables, lineages):
    """(unit, half) of an answer's row for the reach: the unit under the first truth of its set (`REACH_UNITS`;
    `truths.Table.unit_of`, the lineage from `lineages`), withheld where any of the set's truths withholds it (the
    exercise `split`: `fold.halves` then leaves the row in no half), else sealed where any seals it, open where one
    gives it a unit and none seals it, `none` where none gives it a unit. Without a truth's table, the unit is that
    truth's kind of unit (`truths.BY`) and its half the fold of it."""
    key = (r["gene_id"], int(r["read"]), int(r["target"]))
    lineage = (lineages or {}).get(org, {})
    unit, halves_ = "", set()
    for tname in REACH_UNITS[r["set"]]:
        t = (tables or {}).get((tname, org))
        if t is not None:
            u, h = t.unit_of(key, lineage)
        else:
            u = lineage.get(key[0], key[0]) if TR.BY.get(tname) == "lineage" else key[0]
            h = FO.fold(u)
        unit = unit or u
        halves_.add(h)
    for h in (FO.WITHHELD, "sealed", "open"):
        if h in halves_:
            return unit, h
    return unit, "none"


def reach_halves(tagged, experiments):
    """[(half, its rows, units left out)] of [(row, unit, half)] by `fold.halves`, once per experiment whose list of
    what was seen applies: a unit seen of any of them is left out of the sealed half and both."""
    rows, left = list(tagged), 0
    for e in experiments:
        (_, open_, _), (_, sealed, gone), _ = FO.halves(rows, e, lambda x: x[1], lambda x: x[2])
        rows, left = open_ + sealed, left + gone
    return [("open", open_, 0), ("sealed", sealed, left), ("both", open_ + sealed, left)]


def reach(answers, tables=None, lineages=None):
    """{organism: rows} counted per set, relation and half (no truth; `reach_unit`, `reach_halves`)."""
    rows = []
    for org, rs in sorted(answers.items()):
        groups = defaultdict(list)
        for r in rs:
            groups[(r["set"], r["relation"])].append(r)
        for (s, rel), part in sorted(groups.items()):
            tagged = [(r, *reach_unit(r, org, tables, lineages)) for r in part]
            no_unit = sum(1 for x in tagged if x[2] == "none")
            experiments = list(dict.fromkeys(TR.EXPERIMENTS[t] for t in REACH_UNITS[s]))
            for half, members, left in reach_halves([x for x in tagged if x[2] != "none"], experiments):
                k = Counter()
                for r, _unit, _half in members:
                    k["units"] += 1
                    if r["decided_by"]:
                        k[r["decided_by"]] += 1
                    elif r["status"] == "error":
                        k["error"] += 1
                    else:
                        k["no_answer"] += 1
                rows.append(dict(organism=org, set=s, relation=rel, half=half, units=k["units"],
                                 judged_units=FO.judged_units(members, lambda x: x[1]), left_out_seen=left,
                                 no_unit=no_unit, **{x: k[x] for x in KINDS}, no_answer=k["no_answer"],
                                 error=k["error"]))
    return rows


def judge(answers, tables, lineages, keys=("decided_by", "agreement", "relation", "fork")):
    """Rows of the reliability of each class of answer (the tuple `keys`) and truth. A cell is formed over the answers
    of every half, but a half has a row of it only where it holds an answer of the cell or leaves a unit of it out as
    seen, so that which rows of a half exist never depends on IDTrack's answers on another. The answers of a cell to
    which the truth gives no unit lie in no half: their number (`no_unit`) is written in the rows held out alone
    (`fold.held_out`), empty in a published row."""
    cells = defaultdict(list)  # (organism, class, truth) -> [(unit key, genes, lineage)]
    for org, rs in answers.items():
        for r in rs:
            if not r["decided_by"]:
                continue
            cls = tuple(r[k] if k != "relation" else r["relation"] for k in keys)
            for tname in TRUTHS:
                if r["set"] != _SETS[tname]:
                    continue
                st, rel, how = statement_of(r["decided_by"], r["relation"])
                if st == "place" and rel not in ("same", "chain"):
                    continue
                if MX.allowed(tname, st, rel, how) is None:
                    continue
                cells[(org, cls, tname)].append(r)
    rows = []
    for (org, cls, tname), rs in sorted(cells.items()):
        t = tables.get((tname, org))
        if t is None:
            continue
        if tname in ("molecules", "expression"):  # one unit per gene, its earliest release read with a truth row
            best = {}
            for r in rs:
                k = (r["gene_id"], int(r["read"]), int(r["target"]))
                has = k in t.rows or k in t.sealed
                rank = (not has, int(r["read"]))
                if r["gene_id"] not in best or rank < best[r["gene_id"]][0]:
                    best[r["gene_id"]] = (rank, r)
            rs = [r for _, r in best.values()]
        lineage = lineages.get(org, {})
        parts, no_unit = CT.halves(rs, t, lineage, key=lambda r: (r["gene_id"], int(r["read"]), int(r["target"])))
        for half, part, left, _ in parts:
            if not part and not left:
                continue
            c, clusters, by_unit, judged = Counter(), [], [], []
            for r in part:
                c["units"] += 1
                x = t.get((r["gene_id"], int(r["read"]), int(r["target"])))
                if x is None or x.kind != "one":
                    c["no_truth_one_gene"] += 1
                    continue
                genes = [g for g in r["genes"].split(";") if g]
                right, wrong, none = BAR.score(genes, x.gene)
                c["judged"] += 1
                c["right"] += right
                c["another_gene"] += wrong
                c["none"] += none
                c["right_exact"] += exact(genes, x.gene)
                judged.append(x)
                clusters.append((lineage.get(r["gene_id"], r["gene_id"]), right))
                by_unit.append((x.unit, right))
            n = c["judged"]
            lo, hi = BAR.wilson(c["right"], n)
            blo, bhi = _lineage(clusters, f"reliability:{org}:{'/'.join(cls)}:{tname}")
            ulo, uhi = _lineage(by_unit, f"reliability:{org}:{'/'.join(cls)}:{tname}:truth_unit")
            rows.append(dict(organism=org, **dict(zip(keys, cls)), truth=tname, half=half,
                             use=MX.LABELS[MX.ACCURACY], units=c["units"],
                             no_unit=no_unit if FO.held_out(half, org) else "",
                             no_truth_one_gene=c["no_truth_one_gene"], judged=n,
                             judged_units=FO.judged_units(judged, lambda x: x.unit), left_out_seen=left,
                             right=round(c["right"], 2), right_exact=c["right_exact"],
                             another_gene=round(c["another_gene"], 2),
                             none=round(c["none"], 2), share=round(c["right"] / n, 4) if n else "",
                             low=round(lo, 4) if n else "", high=round(hi, 4) if n else "",
                             lineage_low=round(blo, 4) if n else "", lineage_high=round(bhi, 4) if n else "",
                             truth_unit_low=round(ulo, 4) if n else "", truth_unit_high=round(uhi, 4) if n else "",
                             note="" if n >= BAR.MIN_UNITS else f"under {BAR.MIN_UNITS} judged units"))
    return rows


def exact(genes, gene):
    """1 where an answer names exactly the truth's gene and no other, else 0."""
    return int(set(genes) == {gene})


def _lineage(clusters, seed, replicates=BAR.BOOT_REPLICATES):
    """The 95 % interval of a share of expected right by a bootstrap over clusters, as `bar.lineage_interval` draws
    them (clusters with replacement, each with all its units; seeded by `seed`), a unit's right being a fraction where
    its answer names several genes (1/k). `clusters` is [(cluster, right)]: the lineage, or the truth's own unit."""
    import hashlib
    import random

    by = {}
    for lineage, right in clusters:
        n, r = by.get(lineage, (0, 0.0))
        by[lineage] = (n + 1, r + right)
    if not by:
        return float("nan"), float("nan")
    groups = list(by.values())
    rng = random.Random(int(hashlib.sha256(seed.encode()).hexdigest()[:16], 16))
    shares = []
    for _ in range(replicates):
        n = r = 0
        for _ in groups:
            gn, gr = groups[rng.randrange(len(groups))]
            n += gn
            r += gr
        shares.append(r / n)
    shares.sort()
    return shares[int(0.025 * replicates)], shares[min(replicates - 1, int(0.975 * replicates))]


def run(label, reference_label, organisms, sequence, committees, molecules, expression, by_kind_only=False):
    base = os.path.join(CFG.get().experiments, "reliability", label)
    ref = os.path.join(CFG.get().experiments, "contests", reference_label)
    answers = {o: read_answers(os.path.join(base, "answers", f"{o}.tsv.gz")) for o in organisms
               if os.path.exists(os.path.join(base, "answers", f"{o}.tsv.gz"))}
    reference = {o: CT.read_reference(os.path.join(ref, "reference", f"{o}.tsv.gz")) for o in answers}
    tables = CT.load_truths(list(answers), reference, sequence, committees, molecules, expression)
    lineages = {o: TR.lineages(os.path.join(sequence, o, "queries.tsv.gz")) for o in answers}
    command = (f"python -m {MODULE} --label {label} --reference-label {reference_label} "
               + " ".join(f"--organism {o}" for o in organisms)
               + " --sequence <sequence products> --committees <committees tables> --molecules <recount truth> "
                 "--expression <expression truth>")
    commit = CT.commit_of(os.path.dirname(os.path.abspath(__file__)))
    out = dict(reach=reach(answers, tables, lineages), reliability=judge(answers, tables, lineages),
               reliability_by_kind=judge(answers, tables, lineages, keys=("decided_by", "relation")))
    for rows in out.values():
        for r in rows:
            r.update(command=command, commit=commit, label=label, reference=reference_label)
    write(os.path.join(base, "tables"), out, organisms)
    return out


def write(folder, out, organisms):
    """Each table of `out` ({name: rows}) as `<name>.tsv`, the rows not held out, and its sealed twin
    `<name>_sealed.tsv`, the sealed half and both (`contest.write_twins`)."""
    for name, rows in out.items():
        CT.write_twins(os.path.join(folder, f"{name}.tsv"), rows, organisms)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--label", required=True)
    ap.add_argument("--reference-label", required=True, help="the contests experiment's label whose reference holds the units")
    ap.add_argument("--organism", action="append", required=True)
    ap.add_argument("--sequence", required=True)
    ap.add_argument("--committees", required=True)
    ap.add_argument("--molecules", required=True)
    ap.add_argument("--expression", required=True)
    a = ap.parse_args(argv)
    run(a.label, a.reference_label, a.organism, a.sequence, a.committees, a.molecules, a.expression)


if __name__ == "__main__":
    main()
