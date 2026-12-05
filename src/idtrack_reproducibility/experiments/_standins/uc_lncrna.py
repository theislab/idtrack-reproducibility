"""The stand-in of the experiment `uc_lncrna` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

OWN = {"idtrack_undated": "newest", "idtrack_recorded": "newest", "idtrack_self_dated": "by_hand",
       "idtrack_given": "stated", "idtrack_era": "era"}
"""IDTrack's route: the experiment's own route (`routes.py`, `signatures.py routes`) that stands in for it."""


def answer_rows(ctx, questions, own):
    """IDTrack's rows of `answers.py` (`answers.COLUMNS`, its routes in order) for the questions, from the own routes'
    rows `own` ({(unit, name, route): row}). A route that reads a release the question lacks (the stated release, the
    era's, the paper's own by hand) is `not_asked`, as `answers.py` writes it; a paper sealed as drawn gets no
    answer."""
    from idtrack_reproducibility.experiments.uc_lncrna import answers as A
    out = []
    for q in questions:
        u, n = q["unit"], q["name"]
        empty = ctx.empty(u)
        for route in A.ROUTES:
            r = own.get((u, n, OWN[route]), {})
            asked = {"idtrack_given": q.get("stated_release"), "idtrack_era": q.get("era_release"),
                     "idtrack_self_dated": r.get("release")}.get(route, True)
            if not asked:
                out.append(dict(unit=u, name=n, route=route, release="", answer="", status="not_asked", tier="",
                                match="", read_at="", inferred="", other_readings="", seconds=""))
                continue
            genes = "" if empty else r.get("answer", "")
            status = ("none" if empty and r.get("status") != "not_a_name" else r.get("status", "not_a_name"))
            out.append(dict(unit=u, name=n, route=route, release=r.get("release", ""), answer=genes, status=status,
                            tier="recorded" if genes else "", match="", read_at=r.get("release", ""),
                            inferred=0 if genes else "", other_readings="", seconds=0))
    return out


@SI.register("uc_lncrna")
def uc_lncrna(ctx):
    """IDTrack's answers of `uc_lncrna/answers.py` (to the target release, `routes/answers.tsv`) and of its two runs
    on the signatures' terms (to release 102, `signatures/routes{,_sealed}.tsv`) are the experiment's own archive
    routes (`OWN`): undated and recorded links only, the newest table that holds the name; dated by itself, the release
    found by hand from the paper's names (as IDTrack dates a paper's names); given the release, the stated release;
    the era's release, the era route. The unit of a question is its paper (`papers.py`: `fold.fold_or_none(<unit>)`,
    the column `unit`); every answer of a paper sealed as drawn is left empty."""
    import csv

    from idtrack_reproducibility.experiments.uc_lncrna import answers as A
    from idtrack_reproducibility.experiments.uc_lncrna import paths as P

    def read(*parts):
        with open(ctx.path(*parts), newline="") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    def write(path, rows):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=A.COLUMNS, delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    for questions, routes, path in ((("tables", "questions.tsv"), ("routes", "answers.tsv"),
                                     ("answers", EX.LABEL, "answers.tsv")),
                                    (("signatures", "questions.tsv"), ("signatures", "routes.tsv"),
                                     ("signatures", EX.LABEL, "idtrack.tsv")),
                                    (("signatures", "questions_sealed.tsv"), ("signatures", "routes_sealed.tsv"),
                                     ("signatures", EX.LABEL, "idtrack_sealed.tsv"))):
        own = {(r["unit"], r["name"], r["route"]): r for r in read(*routes)}
        write(ctx.dst(*path), answer_rows(ctx, read(*questions), own))
    SI.write_json(ctx.dst("answers", EX.LABEL, "manifest.json"), idtrack_version=EX.LABEL, graph="", graph_bytes=0,
                  target=P.SNAPSHOT, load_seconds=0, answer_seconds=0, route=dict(OWN))


ANSWERS = (("answers", "answers.tsv", "manifest.json"), ("signatures", "idtrack.tsv", "idtrack.tsv.json"),
           ("signatures", "idtrack_sealed.tsv", "idtrack_sealed.tsv.json"))
"""IDTrack's three answer files (folder, the table under the run's label, its record) as `answers.py` writes them."""


@SI.register_emptier("uc_lncrna")
def uc_lncrna_emptier(ctx):
    """Empties IDTrack's answers that `score.py` and `signatures.py compute` read, under the run's label: `answers.tsv`
    and the two runs on the signatures' terms, `idtrack.tsv` and `idtrack_sealed.tsv`; and each paper's own dating in
    their records (`manifest.json`, `idtrack{,_sealed}.tsv.json`, `self_dated`), which no summary reads. A question's
    unit is its paper (the column `unit`). On a paper outside the published half, every route that was asked answers
    nothing (no gene, the status `none`, no tier, match, release read, inferred link or other reading; 0 seconds, as
    the stand-in writes), the route dated by IDTrack itself also loses the release its dating gave, a route that was
    not asked stays as it is, and the paper's dating is null (no name counts)."""
    import os

    from idtrack_reproducibility.experiments import spine as S
    from idtrack_reproducibility.experiments._standins.uc_gwas import rewrite_json
    from idtrack_reproducibility.experiments._standins.uc_gwas import rewrite_tsv

    def answer(r):
        if not ctx.empty(r["unit"]) or r["status"] == "not_asked":
            return None
        return dict(answer="", status="none", tier="", match="", read_at="", inferred="", other_readings="",
                    seconds=0, **({"release": ""} if r["route"] == "idtrack_self_dated" else {}))

    def dating(record):
        for u in record.get("self_dated", {}):
            if ctx.empty(u):
                record["self_dated"][u] = None

    for folder, table, record in ANSWERS:
        for name, rewrite in ((table, lambda p: rewrite_tsv(p, ctx.out(p), answer, quoted=True)),
                              (record, lambda p: rewrite_json(p, ctx.out(p), dating, indent=1, default=str))):
            p = ctx.path(folder, S.label(), name)
            if os.path.exists(p):
                rewrite(p)
