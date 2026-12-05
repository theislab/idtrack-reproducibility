"""The stand-in of the experiment `reliability` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

ORDER = (("record", "record"), ("content", "content"), ("place", "place"), ("keys", "shared_identifier"))
"""The reference's statements in the order IDTrack's engine reads them, each with the kind that decides by it."""


def answer(u):
    """The answer of a unit of the contests' reference by its first statement that names a gene (`ORDER`): its genes,
    what decided (`same_release` where the unit is read at its target, `tie` where the statement names several), the
    agreement of the other statements that speak (`contested` where one names none of its genes, `corroborated` where
    every one names one of them), the fork of the record where the record decides; {} where no statement speaks."""
    said = [(kind, sorted({str(g).split(".")[0] for g in u[col]})) for col, kind in ORDER if u[col]]
    if not said:
        return {}
    kind, genes = said[0]
    others = [set(g) for _, g in said[1:]]
    agreement = ("contested" if any(not (o & set(genes)) for o in others) else "corroborated" if others
                 else "single")
    decided = "same_release" if u["read"] == u["target"] else kind if len(genes) == 1 else "tie"
    fork = int(kind == "record" and str(u.get("record_forked", "0")) == "1")
    rel = u["relation"]
    return dict(status="converted" if len(genes) == 1 else "tie", genes=";".join(genes), tie=int(len(genes) > 1),
                decided_by=decided, agreement=agreement, assembly_relation=rel, fork=fork,
                answer_class=f"{decided}/{agreement}/{rel}/{'fork' if fork else 'no_fork'}" if rel else "", error="")


def truths():
    """The folders of the truths that judge the answers, as the step `tables` is given them: the sequence experiment's
    products, the committees' tables, the molecules' truth and the expression's truth."""
    import os

    from idtrack_reproducibility import config as CFG
    from idtrack_reproducibility.experiments.reliability import steps as ST

    exp = CFG.get().experiments
    return (os.path.join(exp, "sequence", "products", "full"), os.path.join(exp, "authority_record", "tables"),
            *(x.replace("{experiments}", exp) for x in (ST.MOLECULES, ST.EXPRESSION)))


def judging_units(org, reference):
    """A function of an answer's set and key (gene id, release read, target): its units under each truth that may judge
    its set (`tables.TRUTHS`), each on the truth's own unit (`truths.Table.unit_of`, as `contest.halves` reads it for
    `tables.judge`; the reach's unit, `tables.reach_unit`, is among them), the truths loaded as `tables.run` loads
    them for the units of the contests' reference `reference`."""
    import os

    from idtrack_reproducibility.experiments.contests import contest as CT
    from idtrack_reproducibility.experiments.contests import truths as TR
    from idtrack_reproducibility.experiments.reliability import tables as TB

    sequence, committees, molecules, expression = truths()
    tables = CT.load_truths([org], {org: reference}, sequence, committees, molecules, expression)
    lineage = TR.lineages(os.path.join(sequence, org, "queries.tsv.gz"))

    def units_of(set_, key):
        return [tables[(t, org)].unit_of(key, lineage)[0] for t in TB.TRUTHS if TB._SETS[t] == set_]
    return units_of


def left_empty(units, empty):
    """Whether an answer is left empty: it has a unit under every truth that may judge it, each outside the half kept
    (`empty`), since an answer counted on the kept half of one truth must stay as it is."""
    return bool(units) and all(x and empty(x) for x in units)


@SI.register("reliability")
def reliability(ctx):
    """IDTrack's answers of `reliability/engine_answers.py`, every unit of the contests' reference it asks (every
    retired id; a listed id whose key the molecules' or the expression's truth holds), are the reference's own
    statements read in the engine's order (`answer`). The reference is the contests experiment's under the same label
    (`contests/<label>/reference/<organism>.tsv.gz`), so the contests' stand-in is written first; the expression's
    truth that selects the listed units is the expression experiment's (`expression_twice:score`), run first. A unit's
    fold is that of each truth that may judge its set (`tables.TRUTHS`), on the truth's own unit
    (`truths.Table.unit_of`, as `contest.halves` reads it for `tables.judge`): an answer is left empty only where the
    unit is sealed under every one of them, since an answer counted on an open half of one truth must stay as it is."""
    import csv
    import gzip
    import io
    import os

    from idtrack_reproducibility import config as CFG
    from idtrack_reproducibility.experiments.contests import contest as CT
    from idtrack_reproducibility.experiments.contests import truths as TR
    from idtrack_reproducibility.experiments.expression_twice import sources as EXS
    from idtrack_reproducibility.experiments.reliability import engine_answers as EA

    exp = CFG.get().experiments
    sequence, committees, molecules, expression = truths()
    if not os.path.exists(expression):
        raise SystemExit(f"{expression} is written by expression_twice:score: run it before this stand-in")
    for org in ctx.organisms:
        ref = os.path.join(exp, "contests", EX.LABEL, "reference", f"{org}.tsv.gz")
        if not os.path.exists(ref):
            raise SystemExit(f"{ref} is the contests' stand-in: write it before this one")
        units = CT.read_reference(ref)
        target = max(u["target"] for u in units if u["set"] == "retired")
        mine = TR.belongs_to({u["gene_id"] for u in units})
        m = TR.molecules(molecules, target, mine)
        e = TR.expression(expression, EXS.RELEASES[EXS.OLD]["ensembl"], EXS.RELEASES[EXS.NEW]["ensembl"], mine)
        keys = set(m.rows) | m.sealed | set(e.rows) | e.sealed
        asked = [u for u in units if u["set"] == "retired" or u.key in keys]
        if ctx.sealed_empty:  # the truths are read only to find the units of the sealed half
            units_of = judging_units(org, units)

        def sealed(u):
            return left_empty(units_of(u["set"], u.key), ctx.empty)

        path = ctx.dst(EX.LABEL, "answers", f"{org}.tsv.gz")
        with io.TextIOWrapper(gzip.GzipFile(path, "wb", mtime=0), newline="") as f:
            w = csv.DictWriter(f, fieldnames=EA.COLUMNS, delimiter="\t", lineterminator="\n", restval="")
            w.writeheader()
            for u in asked:
                a = {} if ctx.sealed_empty and sealed(u) else answer(u)
                w.writerow(dict(set=u["set"], gene_id=u["gene_id"], read=u["read"], target=u["target"],
                                relation=u["relation"], **(a or dict(status="unresolved"))))
        SI.write_json(ctx.dst(EX.LABEL, "answers", f"{org}.json"), organism=org, reference=EX.LABEL, units=len(asked),
                      route="the reference's statements in the engine's order")


@SI.register_emptier("reliability")
def empty(ctx):
    """The answers of `reliability/engine_answers.py` that `tables` reads, `<label>/answers/<organism>.tsv.gz` (the
    record beside them, `<organism>.json`, holds no answer and is left as it is): the row of a unit whose units under
    every truth that may judge its set (`judging_units`, on the contests' reference of the same label, as `tables.run`
    reads it) all lie outside the published half (`left_empty`) answers nothing: its set, gene id, releases and
    relation, status `unresolved` and every other column empty, as the stand-in writes it; every other row is written
    again in the same dialect, as it was."""
    import csv
    import gzip
    import os

    from idtrack_reproducibility.experiments import spine as S
    from idtrack_reproducibility.experiments.contests import contest as CT
    from idtrack_reproducibility.experiments.reliability import steps as ST

    label = S.label()
    for org in ctx.organisms or ST.ORGANISMS:
        path = ctx.path(label, "answers", f"{org}.tsv.gz")
        if not os.path.exists(path):
            continue
        reference = CT.read_reference(os.path.join(S.exp_root("contests"), label, "reference", f"{org}.tsv.gz"))
        units_of = judging_units(org, reference)
        with gzip.open(path, "rt", newline="") as fh, SI.gzip_text(ctx.out(path)) as fo:
            rows = csv.reader(fh, delimiter="\t")
            head = next(rows)
            w = csv.writer(fo, delimiter="\t", lineterminator="\n")
            w.writerow(head)
            keep = ("set", "gene_id", "read", "target", "relation")
            for row in rows:
                r = dict(zip(head, row))
                if left_empty(units_of(r["set"], (r["gene_id"], int(r["read"]), int(r["target"]))), ctx.empty):
                    row = [r[c] if c in keep else "unresolved" if c == "status" else "" for c in head]
                w.writerow(row)
