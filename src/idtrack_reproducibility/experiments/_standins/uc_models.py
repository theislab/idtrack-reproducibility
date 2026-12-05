"""The stand-in of the experiment `uc_models` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

OWN = {"undated": "release_latest", "self": "release_dated", "given": "release_stated", "given_id": "release_stated"}
"""A question's mode: the experiment's own route (`routes.py`) that stands in for IDTrack's answer; `release_stated`
where the list states a release, else `release_dated` (the release `routes.py` gives the modes `given`)."""


def _gz(path):
    """A gzip text file without the time of writing in its header: the same rows give the same bytes."""
    import gzip
    import io
    return io.TextIOWrapper(gzip.GzipFile(path, "wb", mtime=0), newline="")


@SI.register("uc_models")
def uc_models(ctx):
    """IDTrack's answers of `uc_models/idtrack_answers.py` to every list's questions (`derived/questions/<list>.tsv`)
    are the gene ids at the vocabulary's release of the experiment's own release-aware routes on the same line
    (`derived/routes/<list>.tsv.gz`, `OWN`): undated, every release's table (the latest that names the line); dated by
    itself, the overlap dating's release (the list's own tokens, as IDTrack dates a list); given the release (symbol
    or id), the stated release, else the dated one. Both IDTrack routes (recorded links only, inferred) get the same
    ids. The unit is the list's (`routes.write_list`: `fold.fold(<unit>)`, the list's `fold`); every answer of a list
    whose unit is sealed as drawn is left empty. Every list is written whatever organisms are given: the summaries
    read every list."""
    import csv
    import glob
    import gzip
    import json
    import os

    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments.uc_models import idtrack_answers as IA

    for qpath in sorted(glob.glob(ctx.path("derived", "questions", "*.tsv"))):
        lid = os.path.basename(qpath)[:-4]
        with open(ctx.path("derived", "lists", f"{lid}.json")) as fh:
            meta = json.load(fh)
        if FO.fold(meta["unit"]) != meta["fold"]:
            raise SystemExit(f"uc_models: the half of {lid} is not that of its unit {meta['unit']}")
        empty = ctx.empty(meta["unit"])
        own = {}
        with gzip.open(ctx.path("derived", "routes", f"{lid}.tsv.gz"), "rt", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                own[(r["route"], r["line"])] = r
        with open(qpath, newline="") as fh:
            qs = list(csv.DictReader(fh, delimiter="\t"))
        groups = {}
        for q in qs:
            groups.setdefault((q["from_release"], q["to_release"]), []).append(q)
        rows = []
        for (_, to), group in groups.items():
            for route in ("idtrack_recorded", "idtrack_inferred"):
                for q in group:
                    src = OWN[q["mode"]] if meta.get("release_stated") or q["mode"] in ("undated", "self") \
                        else "release_dated"
                    r = own.get((src, q["line"]), {})
                    ids = "" if empty else r.get("ids", "")
                    fr = {"undated": "", "self": "" if empty else r.get("read_at", "")}.get(q["mode"],
                                                                                           q["from_release"])
                    n = len(ids.split())
                    rows.append(dict(list_id=lid, line=q["line"], query=q["query"], kind=q["kind"], mode=q["mode"],
                                     from_release=fr, to_release=to, route=route, ids=ids,
                                     status="converted" if n == 1 else ("tie" if n else "unresolved"), notes=""))
        with _gz(ctx.dst("derived", "answers", EX.LABEL, f"{lid}.tsv.gz")) as fh:
            w = csv.DictWriter(fh, IA.COLUMNS, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
