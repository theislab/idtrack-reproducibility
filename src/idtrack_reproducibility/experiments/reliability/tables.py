"""The reach table and the reliability tables of an IDTrack tree's answers (`engine_answers.py`).

    python -m idtrack_reproducibility.experiments.reliability.tables --label <label> --reference-label <label>
        --organism <organism> ... --sequence <products> --committees <tables> --molecules <recount truth>
        --expression <expression truth>

**Reach** (`<label>/tables/reach.tsv`; no truth, both halves): per organism, set of units (retired ids; listed ids) and
relation of the assemblies, how many units each kind of statement answers where the kinds above it are silent (the
tree's `decided_by`, in the order the tree reads them), how many end in a tie, and how many get no answer.

**Reliability** (`<label>/tables/reliability.tsv`, `<label>/tables/reliability_by_kind.tsv`, the open half; their twins
`reliability_sealed.tsv` and `reliability_by_kind_sealed.tsv`, the sealed half and both, unpublished until the fold is
opened): for each class of answer (what decided it, the agreement, the relation of the assemblies, a fork among its
evidence), each truth the matrix allows for what decided it, and each half of that truth (`half`: the fold applied in
`truths.py`, split by `fold.halves` on the truth's own unit without the units of its experiment on the list of what was
seen, `left_out_seen`), the judged units, the expected share right by the one scoring rule (an answer of k genes scores
1/k where the truth's gene is among them), its Wilson interval and an interval by lineage. A tie is judged as the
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


def reach(answers):
    """{organism: rows} counted per set, relation and what decided (no truth)."""
    rows = []
    for org, rs in sorted(answers.items()):
        c = defaultdict(Counter)
        for r in rs:
            k = c[(r["set"], r["relation"])]
            k["units"] += 1
            if r["decided_by"]:
                k[r["decided_by"]] += 1
            elif r["status"] == "error":
                k["error"] += 1
            else:
                k["no_answer"] += 1
        for (s, rel), k in sorted(c.items()):
            rows.append(dict(organism=org, set=s, relation=rel, units=k["units"],
                             **{x: k[x] for x in KINDS}, no_answer=k["no_answer"], error=k["error"]))
    return rows


def judge(answers, tables, lineages, keys=("decided_by", "agreement", "relation", "fork")):
    """Rows of the reliability of each class of answer (the tuple `keys`) and truth."""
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
            c, clusters, judged = Counter(), [], []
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
                judged.append(x)
                clusters.append((lineage.get(r["gene_id"], r["gene_id"]), right))
            n = c["judged"]
            lo, hi = BAR.wilson(c["right"], n)
            blo, bhi = _lineage(clusters, f"reliability:{org}:{'/'.join(cls)}:{tname}")
            rows.append(dict(organism=org, **dict(zip(keys, cls)), truth=tname, half=half,
                             use=MX.LABELS[MX.ACCURACY], units=c["units"], no_unit=no_unit,
                             no_truth_one_gene=c["no_truth_one_gene"], judged=n,
                             judged_units=FO.judged_units(judged, lambda x: x.unit), left_out_seen=left,
                             right=round(c["right"], 2), another_gene=round(c["another_gene"], 2),
                             none=round(c["none"], 2), share=round(c["right"] / n, 4) if n else "",
                             low=round(lo, 4) if n else "", high=round(hi, 4) if n else "",
                             lineage_low=round(blo, 4) if n else "", lineage_high=round(bhi, 4) if n else "",
                             note="" if n >= BAR.MIN_UNITS else f"under {BAR.MIN_UNITS} judged units"))
    return rows


def _lineage(clusters, seed, replicates=BAR.BOOT_REPLICATES):
    """The 95 % interval of a share of expected right by a bootstrap over lineages, as `bar.lineage_interval` draws them
    (lineages with replacement, each with all its units; seeded by `seed`), a unit's right being a fraction where its
    answer names several genes (1/k)."""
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
    out = dict(reach=reach(answers), reliability=judge(answers, tables, lineages),
               reliability_by_kind=judge(answers, tables, lineages, keys=("decided_by", "relation")))
    for name, rows in out.items():
        for r in rows:
            r.update(command=command, commit=commit, label=label, reference=reference_label)
        path = os.path.join(base, "tables", f"{name}.tsv")
        if name == "reach":  # no truth: both halves, published
            CT.write_tsv(path, rows)
        else:
            CT.write_twins(path, rows, organisms)
    return out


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
