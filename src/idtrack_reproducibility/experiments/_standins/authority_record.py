"""The stand-in of the experiment `authority_record` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

ROUTES = {"retired": {"idtrack_recorded": "release_aware", "idtrack_inferred": "record_tiers"},
          "symbols": {"idtrack_recorded": "release_aware", "idtrack_inferred": "release_aware"}}
"""{task: {IDTrack's route: the experiment's own route that stands in for it}}."""


@SI.register("authority_record")
def authority_record(ctx):
    """IDTrack's answers of `authority_record/answers.py`, every line of `queries/<task>_<organism>.tsv` in both modes,
    are the routes of the experiment's own that `lines` wrote (`routes/<task>_<organism>.tsv.gz`, `ROUTES`): for a
    retired id, `idtrack_recorded` the gene-level record (`release_aware`) and `idtrack_inferred` the gene-level record
    or, where it reaches nothing, the transcript- and translation-level record (`record_tiers`); for a symbol at its
    date, both the symbol read in the gene table of its own release and walked to the target (`release_aware`). No
    link passes through a shared identifier (`bridges` 0, no `bridge_databases`). The unit of a line is its committee
    identifier (`unit` of `lines/<task>_<organism>.tsv.gz`, as `score.halves` reads it)."""
    import collections
    import csv
    import gzip
    import io

    from idtrack_reproducibility.experiments.authority_record import answers as AN
    from idtrack_reproducibility.experiments.authority_record.lines import read_gz

    for org in ctx.organisms:
        for task, own in sorted(ROUTES.items()):
            unit = {r["qid"]: r["unit"] for r in read_gz(ctx.path("lines", f"{task}_{org}.tsv.gz"))}
            routes = {(r["qid"], r["route"]): r["targets"]
                      for r in read_gz(ctx.path("routes", f"{task}_{org}.tsv.gz"))}
            by = collections.defaultdict(list)
            with open(ctx.path("queries", f"{task}_{org}.tsv")) as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    by[(int(r["from_release"]), int(r["to_release"]))].append(r["qid"])
            path = ctx.dst("answers", f"{task}_{org}_idtrack-{EX.LABEL}.tsv.gz")
            with io.TextIOWrapper(gzip.GzipFile(path, "wb", mtime=0), encoding="utf-8") as out:
                out.write("\t".join(AN.COLUMNS) + "\n")
                for key in sorted(by):
                    for route in ("idtrack_recorded", "idtrack_inferred"):
                        for qid in by[key]:
                            tg = sorted(x for x in routes.get((qid, own[route]), "").split(",") if x)
                            if ctx.empty(unit[qid]):
                                tg = []
                            row = dict(qid=qid, route=route, idtrack_version=EX.LABEL,
                                       status="converted" if len(tg) == 1 else "tie" if tg else "unresolved",
                                       notes="", match="", read_elsewhere=0, targets=",".join(tg), n_targets=len(tg),
                                       bridges=0, bridge_databases="", error="")
                            out.write("\t".join(str(row[c]) for c in AN.COLUMNS) + "\n")
