"""The stand-in of the experiment `crossmodal` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

ROUTE = "coalesced"
"""The route of every task that stands in for each of IDTrack's readings (`design.tsv`, role `coalesced`)."""


@SI.register("crossmodal")
def crossmodal(ctx):
    """IDTrack's answers of `crossmodal/answers.py`, every question of `queries/<task>.tsv.gz` of the organism, are the
    task's coalesced route (`routes/<task>.tsv.gz`, route `coalesced`: per row, the first source in the order the
    design fixed that names a gene), the row's answer given to each of its questions, whatever the reading. Nothing is
    dated: a question asked at the release IDTrack finds for its list (`self`) is read undated, and the dating table
    holds, per task, table and reading asked so, its strings, every one counted nowhere (the row `answers.py` writes
    where IDTrack dates nothing). The unit of a question is its row's (`unit` of `tables/<task>/units.tsv.gz`, as
    `score.lines_of` joins it); a row of several units is empty only where all of them are sealed."""
    import collections
    import gzip
    import io
    import os

    import pandas as pd

    from idtrack_reproducibility.experiments.crossmodal import answers as A
    from idtrack_reproducibility.experiments.crossmodal import common as C
    from idtrack_reproducibility.experiments.crossmodal import tasks as T

    tasks = [t for t in T.TASKS if os.path.exists(C.queries_file(t))]
    for task in tasks:
        routes = C.read_tsv(C.routes_file(task))
        routes = routes[routes["route"] == ROUTE]
        answer = dict(zip(zip(routes["table"], routes["row"]), routes["answer"]))
        units = C.read_tsv(C.tables(task, "units.tsv.gz"), usecols=["table", "row", "unit"])
        of_row = collections.defaultdict(set)
        for k, u in zip(zip(units["table"], units["row"]), units["unit"]):
            of_row[k].add(u)
        for org in ctx.organisms:
            q = A.load_queries(task, org).copy()
            if "member" not in q.columns:
                q["member"] = "0"
            dating = []
            for (tk, table, reading), g in q[q["from_release"] == "self"].groupby(["task", "table", "reading"],
                                                                               sort=True):
                n = len({s for s in g["string"] if s})
                dating.append(dict(task=tk, table=table, reading=reading, strings=n, band="", margin="", release="",
                                   not_found=n))
            q["from_release"] = ["" if f == "self" else f for f in q["from_release"]]
            path = ctx.dst("answers", EX.LABEL, f"{task}__{org}.tsv.gz")
            with io.TextIOWrapper(gzip.GzipFile(path, "wb", mtime=0), encoding="utf-8") as fh:
                fh.write("\t".join(A.COLUMNS) + "\n")
                for (fr, to, _db, _br), g in q.groupby(["from_release", "to_release", "from_database", "bridges"],
                                                       sort=True):
                    for tk, table, row, reading, m, s in zip(g["task"], g["table"], g["row"], g["reading"],
                                                             g["member"], g["string"]):
                        rec = dict(task=tk, table=table, row=row, reading=reading, member=m, string=s,
                                   from_release=fr, to_release=to)
                        if not s:
                            rec["status"] = "empty"
                        else:
                            us = of_row.get((table, row), set())
                            genes = sorted(C.split(answer.get((table, row), "")))
                            if us and all(ctx.empty(u) for u in us):
                                genes = []
                            rec.update(status="converted" if len(genes) == 1 else "tie" if genes else "unresolved",
                                       best="|".join(genes), all="|".join(genes), bridges=0 if genes else "",
                                       match="", read_release="", from_databases="", decided_by="", fallback=0,
                                       notes="", other_readings=0)
                        fh.write("\t".join(str(rec.get(c, "")) for c in A.COLUMNS) + "\n")
            pd.DataFrame(dating, columns=A.DATING).to_csv(ctx.dst("answers", EX.LABEL, f"{task}__dating_{org}.tsv"),
                                                          sep="\t", index=False)
            SI.write_json(ctx.dst("answers", EX.LABEL, f"{task}__manifest_{org}.json"), organism=org, task=task,
                          questions=len(q), route=f"the task's route `{ROUTE}`; nothing dated")
