"""The stand-in of the experiment `recount` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

ROUTES = (("idtrack_strict", "release_aware"), ("idtrack", "release_aware_tiers"), ("idtrack_symbol", "exact_symbol"))
"""IDTrack's route of `recount/idtrack_answers.py` and the experiment's own route that stands in for it."""
EMPTY = dict(answers="", status="unresolved", all="")
"""The columns of a row of IDTrack's routes that answers nothing, as the stand-in writes it."""


@SI.register("recount")
def recount(ctx):
    """IDTrack's three routes of `recount/idtrack_answers.py` for every pair whose genes the experiment lists
    (`routes/<organism>/<a>_<b>/a_genes.tsv`) are three routes of the experiment's own in the same folder (`ROUTES`):
    recorded links only is the release-aware baseline on the gene-level record (`release_aware`), inferred links the
    baseline on the record's three tiers (`release_aware_tiers`), the symbol asked the exact name (`exact_symbol`).
    A route's answer is its genes; the status is IDTrack's word for one gene, several or none. The unit of a row is
    the gene of release a, `a_gene`, whose fold the truth tables hold (`truth.py`, read by `score` and `retired`)."""
    import csv
    import os

    from idtrack_reproducibility.experiments.recount import sources as S

    for org in ctx.organisms:
        for a, b in S.pairs(org):
            folder = ("routes", org, f"{a}_{b}")
            if not os.path.exists(ctx.path(*folder, "a_genes.tsv")):
                continue  # a pair this run does not count
            with open(ctx.path(*folder, "a_genes.tsv"), newline="") as fh:
                genes = [r["a_gene"] for r in csv.DictReader(fh, delimiter="\t")]
            for route, own in ROUTES:
                if not os.path.exists(ctx.path(*folder, f"{own}.tsv")):
                    raise SystemExit(f"the stand-in of {route} reads {ctx.path(*folder, own + '.tsv')}, which the "
                                     "step `routes` writes")
                with open(ctx.path(*folder, f"{own}.tsv"), newline="") as fh:
                    answers = {r["a_gene"]: r["answers"] for r in csv.DictReader(fh, delimiter="\t")}
                with open(ctx.dst(*folder, f"{route}_{EX.LABEL}.tsv"), "w", newline="") as fh:
                    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
                    w.writerow(["a_gene", "answers", "status", "all"])
                    for g in genes:
                        best = [] if ctx.empty(g) else sorted({x for x in answers.get(g, "").split(";") if x})
                        status = "converted" if len(best) == 1 else "tie" if best else "unresolved"
                        w.writerow([g, ";".join(best), status, ";".join(best)])
            SI.write_json(ctx.dst(*folder, f"idtrack_meta_{EX.LABEL}.json"), a=a, b=b, genes=len(genes),
                          routes={route: own for route, own in ROUTES})


@SI.register_emptier("recount")
def empty(ctx):
    """IDTrack's three routes of `recount/idtrack_answers.py` that `score` and `retired` read,
    `routes/<organism>/<a>_<b>/<route>_<label>.tsv` (`ROUTES`; the record beside them, `idtrack_meta_<label>.json`,
    holds the version and the seconds and is left as it is): the row of a gene of release a whose unit, the gene
    itself (`a_gene`, as the truth tables' `fold` reads it), lies outside the published half answers nothing (no
    gene, status `unresolved`); every other row is written again in the same dialect, as it was."""
    import csv
    import glob
    import os

    from idtrack_reproducibility.experiments import spine as S
    from idtrack_reproducibility.experiments.recount import steps as ST

    for org in ctx.organisms or ST.ORGANISMS:
        for folder in sorted(glob.glob(ctx.path("routes", org, "*"))):
            for route, _ in ROUTES:
                path = os.path.join(folder, f"{route}_{S.label()}.tsv")
                if not os.path.exists(path):
                    continue
                with open(path, newline="") as fh, open(ctx.out(path), "w", newline="") as fo:
                    w = csv.writer(fo, delimiter="\t", lineterminator="\n")
                    rows = csv.reader(fh, delimiter="\t")
                    head = next(rows)
                    w.writerow(head)
                    at = {c: i for i, c in enumerate(head)}
                    for row in rows:
                        if ctx.empty(row[at["a_gene"]]):
                            row = [EMPTY.get(c, x) for c, x in zip(head, row)]
                        w.writerow(row)
