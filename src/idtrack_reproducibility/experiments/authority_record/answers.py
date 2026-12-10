"""IDTrack's answers to the experiment's questions, stored per line and named by IDTrack's version.

Usage (in an environment that holds IDTrack and its dependencies, with the package on the path):
    python -m idtrack_reproducibility.experiments.authority_record.answers --graph <graph file> \
        --queries <queries .tsv> --out <answers .tsv.gz>

Each query line (`qid`, `identifier`, `from_release`, `to_release`) is converted twice: with recorded links only
(`inference=False`, `allow_bridges=False` before IDTrack 0.2.0: route `idtrack_recorded`) and with inferred links
(route `idtrack_inferred`), with `explain`, so
that the databases through which an inferred link passed are kept (`bridge_databases`: the databases of the steps
`bridge_near` and `bridge_far` of the best targets' paths, `shared_identifier` from IDTrack 0.2.0's 4ed8ba9 on; `transcript` where a bridge passed through a shared
transcript). Lines are grouped by release and converted with `convert_many`. One row per line and route: the best
answer's genes without version (`targets`), the status, the codes of the notes, how the identifier matched, whether it was read at
another release than asked, the bridges on the best paths and an error (its type, then its message). Nothing here
judges an answer: the scoring (`score.py`) does, on the open half of the fold, the sealed half and both. This module
imports nothing of the benchmark package beyond itself and `idtrack_import.py` (which needs the standard library
alone), so that it runs in IDTrack's own environment.
Each row's `idtrack_version` is the version of the IDTrack installed in the step's environment, whose commit the step
prints (`idtrack_import.py`).
"""
import argparse
import collections
import csv
import gzip
import os
import resource
import sys
import time

from idtrack_reproducibility.idtrack_import import import_idtrack

COLUMNS = ["qid", "route", "idtrack_version", "status", "notes", "match", "read_elsewhere", "targets", "n_targets",
           "bridges", "bridge_databases", "error"]


def base(x):
    return x.split(".", 1)[0] if x and x.startswith("ENS") else x


def bridge_dbs(res):
    """The databases of the bridge steps on the best targets' paths (`transcript` for a node of a transcript)."""
    ex = res.path
    if ex is None:
        return ""
    steps, nodes = ex.steps, {n.id: n for n in ex.nodes}
    out = set()
    for cand in res.best:
        for i in cand.path:
            st = steps[i]
            if st.kind in SHARED_IDENTIFIER_STEPS:
                for nid in (st.source, st.target):
                    n = nodes.get(nid)
                    if n is not None and n.kind in ("ensembl_transcript", "ensembl_translation"):
                        out.add("transcript")
                out.update(st.databases)
    return ";".join(sorted(out))


def error_text(error):
    """`<type>: <message>` of the error that stopped a line: the package's record of it (`type` and `message`, as
    IDTrack 0.2.0's `ErrorInfo` holds them), or the exception an earlier IDTrack gave."""
    kind = getattr(error, "type", None)
    if isinstance(kind, str):
        return f"{kind}: {getattr(error, 'message', '')}"
    return f"{type(error).__name__}: {error}"


def row_of(qid, route, version, res):
    if res.error is not None:
        return dict(qid=qid, route=route, idtrack_version=version, status="error", notes="", match="", read_elsewhere="",
                    targets="", n_targets=0, bridges="", bridge_databases="", error=error_text(res.error)[:300])
    tg = sorted({base(t) for t in res.targets()})
    best = res.best
    new = hasattr(res, "note_codes")  # IDTrack 0.2.0's result; its reasons and from_release_fallback before
    return dict(qid=qid, route=route, idtrack_version=version, status=res.status,
                notes=",".join(res.note_codes() if new else (res.reasons or ())), match=res.match or "",
                read_elsewhere=int(bool(res.read_at_fallback if new else res.from_release_fallback)),
                targets=",".join(tg), n_targets=len(tg), bridges=links(res, best),
                bridge_databases=bridge_dbs(res), error="")


def switch_off(api):
    """The argument that turns inferred links off, in the loaded package's name: `inference` from IDTrack 0.2.0 on,
    `allow_bridges` before (read here, as this module imports nothing of the benchmark package)."""
    import inspect
    return "inference" if "inference" in inspect.signature(type(api).convert_many).parameters else "allow_bridges"


# The kinds of the steps of a link through a shared identifier (0.1: `bridge_near`, `bridge_far`; IDTrack 0.2.0 from
# 4ed8ba9 on: `shared_identifier`, the step that leaves a gene with the reason `shared_identifier_out`).
SHARED_IDENTIFIER_STEPS = ("bridge_near", "bridge_far", "shared_identifier")


def links(res, best):
    """The most links through a shared identifier on the best candidates' paths: their `bridges` (0.1), else counted
    from the explained path (a tree whose result has no such field)."""
    if best and hasattr(best[0], "bridges"):
        return max((c.bridges for c in best), default=0)
    steps = res.path.steps if res.path is not None else ()
    return max((sum(1 for i in list(c.path) + list(c.final_path)
                    if steps[i].kind == "shared_identifier" and steps[i].reason == "shared_identifier_out")
                for c in best), default=0)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--graph", required=True)
    ap.add_argument("--queries", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    _, imported = import_idtrack()
    from idtrack import API
    version = imported["version"]
    t0 = time.time()
    api = API.load(a.graph)
    print(f"loaded {a.graph} in {time.time() - t0:.0f} s, IDTrack {version}", file=sys.stderr, flush=True)
    by = collections.defaultdict(list)
    with open(a.queries) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            by[(int(r["from_release"]), int(r["to_release"]))].append((r["qid"], r["identifier"]))
    tmp = a.out + ".tmp"
    n = 0
    with gzip.open(tmp, "wt") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for (fr, to), qs in sorted(by.items()):
            ids = [q[1] for q in qs]
            for route, bridges in (("idtrack_recorded", False), ("idtrack_inferred", True)):
                t1 = time.time()
                res = api.convert_many(ids, from_release=fr, to_release=to, explain=True, **{switch_off(api): bridges})
                for (qid, _), r in zip(qs, res):
                    row = row_of(qid, route, version, r)
                    out.write("\t".join(str(row[c]).replace("\t", " ").replace("\n", " ") for c in COLUMNS) + "\n")
                    n += 1
                print(f"{fr}->{to} {route}: {len(qs)} in {time.time() - t1:.0f} s", file=sys.stderr, flush=True)
    os.replace(tmp, a.out)
    print(f"{n} rows; {time.time() - t0:.0f} s; maxrss {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.2f} GB",
          file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
