"""The stand-in of the experiment `crossmodal` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

ROUTE = "coalesced"
"""The route of every task that stands in for each of IDTrack's readings (`design.tsv`, role `coalesced`)."""


def row_units(task):
    """{(table, row): its units} of a task (`unit` of `tables/<task>/units.tsv.gz`, as `score.lines_of` joins it to a
    row's answer)."""
    import collections

    from idtrack_reproducibility.experiments.crossmodal import common as C

    units = C.read_tsv(C.tables(task, "units.tsv.gz"), usecols=["table", "row", "unit"])
    out = collections.defaultdict(set)
    for k, u in zip(zip(units["table"], units["row"]), units["unit"]):
        out[k].add(u)
    return out


def all_empty(units, empty):
    """Whether a question asked for `units` is left empty: it has a unit and every one is."""
    return bool(units) and all(empty(u) for u in units)


@SI.register("crossmodal")
def crossmodal(ctx):
    """IDTrack's answers of `crossmodal/answers.py`, every question of `queries/<task>.tsv.gz` of the organism, are the
    task's coalesced route (`routes/<task>.tsv.gz`, route `coalesced`: per row, the first source in the order the
    design fixed that names a gene), the row's answer given to each of its questions, whatever the reading. Nothing is
    dated: a question asked at the release IDTrack finds for its list (`self`) is read undated, and the dating table
    holds, per task, table and reading asked so, its strings, every one counted nowhere (the row `answers.py` writes
    where IDTrack dates nothing). The unit of a question is its row's (`unit` of `tables/<task>/units.tsv.gz`, as
    `score.lines_of` joins it); a row of several units is empty only where all of them are sealed."""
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
        of_row = row_units(task)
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
                            genes = sorted(C.split(answer.get((table, row), "")))
                            if all_empty(of_row.get((table, row), set()), ctx.empty):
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


EMPTY = dict(status="unresolved", best="", all="", bridges="", match="", read_release="", from_databases="",
             decided_by="", fallback="0", notes="", other_readings="0")
"""The fields of an emptied answer, as the stand-in writes one: no gene, no release read, no note."""


def _lines(path):
    import gzip

    with (gzip.open(path, "rt", newline="") if path.endswith(".gz") else open(path, newline="")) as fh:
        lines = fh.read().split("\n")
    return lines, lines[0].split("\t")


def _write_lines(path, lines, gz):
    import gzip

    data = "\n".join(lines).encode()
    if gz:
        with gzip.GzipFile(path, "wb", mtime=0) as fh:
            fh.write(data)
    else:
        with open(path, "wb") as fh:
            fh.write(data)


@SI.register_emptier("crossmodal")
def crossmodal_emptier(ctx):
    """IDTrack's answers and datings of every task (`answers/<label>/<task>__<organism>.tsv.gz`, read by the task's
    `score`; `answers/<label>/<task>__dating_<organism>.tsv`, read by `report` and the task network's `dating`), with
    those outside the half the code publishes left empty and every other row as it is. The unit of a question is its
    row's (`row_units`); a row of several units is emptied only where all of them are outside (`all_empty`), and an
    emptied answer is the stand-in's (`EMPTY`). A dating of a table and reading asked at the release IDTrack finds for
    the list (`self` in `queries/<task>.tsv.gz`) is the question of every unit of the table: where all of them are
    outside, its row dates nothing (no band, margin or release; every string counted nowhere, as the step writes where
    IDTrack dates nothing) and its answers' `from_release` is empty (the step's release where the list is not dated).
    A question without a string (status `empty`) and the manifests stay."""
    import collections
    import glob
    import os

    from idtrack_reproducibility.experiments import spine as S
    from idtrack_reproducibility.experiments.crossmodal import answers as A
    from idtrack_reproducibility.experiments.crossmodal import common as C
    from idtrack_reproducibility.experiments.crossmodal import tasks as T

    label = S.label()
    for task in T.TASKS:
        found = sorted(glob.glob(C.answers(label, f"{task}__*.tsv.gz")))
        organisms = ctx.organisms or [os.path.basename(p)[len(task) + 2:-len(".tsv.gz")] for p in found]
        organisms = [o for o in organisms if os.path.exists(C.answers(label, f"{task}__{o}.tsv.gz"))]
        if not organisms:
            continue
        of_row = row_units(task)
        of_table = collections.defaultdict(set)
        for (table, _), us in of_row.items():
            of_table[table] |= us
        q = C.read_tsv(C.queries_file(task), usecols=["table", "reading", "organism", "from_release"])
        for org in organisms:
            mine = q[(q["organism"] == org) & (q["from_release"] == "self")]
            undated = {(t, r) for t, r in zip(mine["table"], mine["reading"])
                       if all_empty(of_table.get(t, set()), ctx.empty)}
            path = C.answers(label, f"{task}__{org}.tsv.gz")
            lines, head = _lines(path)
            assert tuple(head) == A.COLUMNS, head
            at = {c: head.index(c) for c in head}
            for i, line in enumerate(lines[1:], 1):
                f = line.split("\t")
                if not line:
                    continue
                if (f[at["table"]], f[at["reading"]]) in undated:
                    f[at["from_release"]] = ""
                if f[at["status"]] != "empty" and all_empty(of_row.get((f[at["table"]], f[at["row"]]), set()),
                                                            ctx.empty):
                    for c, v in EMPTY.items():
                        f[at[c]] = v
                lines[i] = "\t".join(f)
            _write_lines(ctx.out(path), lines, True)
            path = C.answers(label, f"{task}__dating_{org}.tsv")
            if not os.path.exists(path):
                continue
            lines, head = _lines(path)
            assert tuple(head) == A.DATING, head
            at = {c: head.index(c) for c in head}
            for i, line in enumerate(lines[1:], 1):
                f = line.split("\t")
                if line and (f[at["table"]], f[at["reading"]]) in undated:
                    f[at["band"]] = f[at["margin"]] = f[at["release"]] = ""
                    f[at["not_found"]] = f[at["strings"]]
                    lines[i] = "\t".join(f)
            _write_lines(ctx.out(path), lines, False)
