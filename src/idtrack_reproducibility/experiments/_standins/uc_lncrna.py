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
