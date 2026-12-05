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
    from idtrack_reproducibility.experiments.reliability import steps as ST
    from idtrack_reproducibility.experiments.reliability import tables as TB

    exp = CFG.get().experiments
    molecules, expression = (x.replace("{experiments}", exp) for x in (ST.MOLECULES, ST.EXPRESSION))
    sequence, committees = os.path.join(exp, "sequence", "products", "full"), os.path.join(exp, "authority_record",
                                                                                          "tables")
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
            tables = CT.load_truths([org], {org: units}, sequence, committees, molecules, expression)
            lineage = TR.lineages(os.path.join(sequence, org, "queries.tsv.gz"))

        def sealed(u):
            us = [tables[(t, org)].unit_of(u.key, lineage)[0] for t in TB.TRUTHS if TB._SETS[t] == u["set"]]
            return bool(us) and all(x and ctx.empty(x) for x in us)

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
