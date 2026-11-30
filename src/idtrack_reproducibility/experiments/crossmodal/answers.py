"""IDTrack's answers to every task's questions for one organism (the only step that runs IDTrack).

Usage (with IDTrack on the path):
    python -m idtrack_reproducibility.experiments.crossmodal.answers <organism> <graph .npz> <label> [<task> ...]

Reads the `queries/<task>.tsv.gz` of every task (or of the tasks named), keeps the questions of the organism (a task
that asks none of the organism gets tables with their header only), and asks the graph as a user
does, one call of `API.convert_many` per group of questions with the same settings: `from_release` (none: undated; a
release; `self`: the release IDTrack finds for the list itself: `API.source_inference(<the distinct strings of the
task, table and reading>, mode="release")`, the first origin of its band), `to_release`, `from_database` and
`allow_bridges` (`bridges` 0: recorded links only). Every answer is stored, the sealed half's too (they are scored
only on the open half until the package is frozen).

Writes, per task, `answers/<label>/<task>__<organism>.tsv.gz`: the question's `task`, `table`, `row`, `reading`, `member` (the order of a
group's member where a row asks several strings: the first member answered is the row's answer), `string`, the release it
was read from (`from_release`, resolved), and the answer: `status`, `best` (the best view's target genes, without
version, `|`-joined), `all` (every candidate), `bridges` (the most bridges on a best candidate), `match`,
`read_release` (the release the identifier was read at), `from_databases`, `decided_by`, `fallback`, `reasons`,
`other_readings` (their number); `answers/<label>/<task>__dating_<organism>.tsv` (per, table and reading: the number of
distinct strings, the band of releases, its margin, the release read, the strings counted nowhere); and
`answers/<label>/<task>__manifest_<organism>.json` (graph, version, commit, seconds).
"""
import gzip
import json
import os
import subprocess
import sys
import time

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal import tasks as T

COLUMNS = ("task", "table", "row", "reading", "member", "string", "from_release", "to_release", "status", "best", "all",
           "bridges", "match", "read_release", "from_databases", "decided_by", "fallback", "reasons",
           "other_readings")


DATING = ("task", "table", "reading", "strings", "band", "margin", "release", "not_found")


def answer_fields(r):
    ok = r.status != "error"
    best = r.view("best") if ok else ()
    return dict(status=r.status, best=C.join(C.base(c.gene) for c in best),
                all=C.join(C.base(c.gene) for c in (r.view("all") if ok else ())),
                bridges=max((c.bridges for c in best), default=""), match=r.match or "",
                read_release="" if r.from_release is None else r.from_release,
                from_databases="|".join(r.from_databases or ()), decided_by=r.decided_by or "",
                fallback=int(bool(getattr(r, "from_release_fallback", False))), reasons=",".join(r.reasons or ()),
                other_readings=len(r.other_readings or ()))


def _origin_release(origin):
    return int(origin[-1]) if isinstance(origin, (list, tuple)) else int(origin)


def load_queries(task, organism):
    q = C.read_tsv(C.queries_file(task))
    return q[q["organism"] == organism]


def date_lists(api, q):
    """{(task, table, reading): (release or None, row of the dating table)} for every reading asked at `self`."""
    from idtrack.errors import UnknownIdentifierError

    out = {}
    sub = q[q["from_release"] == "self"]
    for (task, table, reading), g in sub.groupby(["task", "table", "reading"], sort=True):
        strings = sorted({s for s in g["string"] if s})
        try:
            inf = api.source_inference(strings, mode="release")
            band = [_origin_release(o) for o in inf.band]
            nf = inf.not_found if isinstance(inf.not_found, int) else len(inf.not_found)
            rel, margin = band[0], inf.margin
        except UnknownIdentifierError:
            band, rel, margin, nf = [], None, "", len(strings)
        out[(task, table, reading)] = (rel, dict(task=task, table=table, reading=reading, strings=len(strings),
                                                 band="|".join(map(str, band)), margin=margin,
                                                 release="" if rel is None else rel, not_found=nf))
    return out


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) < 3:
        sys.exit(__doc__)
    organism, graph, label = argv[:3]
    tasks = argv[3:] or [t for t in T.TASKS if os.path.exists(C.queries_file(t))]
    import idtrack
    from idtrack import API

    t0 = time.time()
    api = API.load(graph)
    load_s = time.time() - t0
    pkg = os.path.dirname(os.path.dirname(os.path.abspath(idtrack.__file__)))
    commit = subprocess.run(["git", "-C", pkg, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    os.makedirs(C.answers(label), exist_ok=True)
    for task in tasks:
        t1 = time.time()
        q = load_queries(task, organism)
        out = C.answers(label, f"{task}__{organism}.tsv.gz")
        dated = date_lists(api, q) if len(q) else {}
        q = q.copy()
        if "member" not in q.columns:
            q["member"] = "0"
        q["from_release"] = [str(dated[(t, b, r)][0] or "") if f == "self" else f
                             for t, b, r, f in zip(q["task"], q["table"], q["reading"], q["from_release"])]
        keys = ["from_release", "to_release", "from_database", "bridges"]
        secs = {}
        with gzip.open(out + ".part", "wt") as fh:
            fh.write("\t".join(COLUMNS) + "\n")
            for k, g in q.groupby(keys, sort=True):
                fr, to, db, br = k
                t = time.time()
                strings = sorted({s for s in g["string"] if s})
                res = dict(zip(strings, api.convert_many(strings, from_release=int(fr) if fr else None,
                                                         to_release=int(to) if to else None,
                                                         from_database=db or None, allow_bridges=br != "0")))
                for tk, table, row, reading, m, s in zip(g["task"], g["table"], g["row"], g["reading"], g["member"],
                                                         g["string"]):
                    a = answer_fields(res[s]) if s else dict(status="empty")
                    rec = dict(task=tk, table=table, row=row, reading=reading, member=m, string=s, from_release=fr,
                               to_release=to, **a)
                    fh.write("\t".join(str(rec.get(c, "")) for c in COLUMNS) + "\n")
                secs["/".join(k)] = round(time.time() - t, 1)
        os.replace(out + ".part", out)
        pd.DataFrame([v[1] for v in dated.values()], columns=DATING).to_csv(
            C.answers(label, f"{task}__dating_{organism}.tsv"), sep="\t", index=False)
        json.dump(dict(graph=os.path.basename(graph), graph_bytes=os.path.getsize(graph),
                       version=getattr(idtrack, "__version__", ""), label=label, commit=commit,
                       load_seconds=round(load_s, 1), seconds=round(time.time() - t1, 1), groups=secs,
                       questions=len(q)), open(C.answers(label, f"{task}__manifest_{organism}.json"), "w"), indent=1)
        print(task, organism, len(q), "questions", round(time.time() - t1), "s")


if __name__ == "__main__":
    main()
