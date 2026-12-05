"""IDTrack's answers to the questions of the open lists (routes.py writes them), one file per list and package version.

    python -m idtrack_reproducibility.experiments.uc_models.idtrack_answers --graph <graph> [--label <v>]

Runs in IDTrack's environment with the package on the path. Each question is asked twice, with recorded links only
(inferred links off (`inference=False`; `allow_bridges=False` before IDTrack 0.2.0), route `idtrack_recorded`) and
with inferred links (`idtrack_inferred`). The mode `self` reads the list where IDTrack's own dating of its symbols
places it (`words.date`: `API.date_list`'s range, read at every release of it, a tie where they differ; the first
release of the band of `source_inference(symbols, mode="release")` on a tree that has it), stored in
`derived/answers/<label>/<list>.dating.json`; `undated` asks without a release.

Writes `derived/answers/<label>/<list>.tsv.gz` (`COLUMNS`): the question, the route, the gene ids at the target release
(unversioned, sorted), IDTrack's status and the codes of its notes. A list whose file exists is not asked again.
"""
import argparse
import csv
import glob
import gzip
import json
import os
import time

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments.uc_models import layout as LY

COLUMNS = ["list_id", "line", "query", "kind", "mode", "from_release", "to_release", "route", "ids", "status", "notes"]


def label_of():
    from importlib.metadata import PackageNotFoundError, version
    import idtrack
    try:
        return version("idtrack")
    except PackageNotFoundError:
        return getattr(idtrack, "__version__", "path")


def self_dating(api, symbols):
    """IDTrack's own dating of a list's symbols (`words.date`): the JSON of `<list>.dating.json` (the band, margin,
    identifiers found and not found, the counts at the top five releases, the release or range read) and the release
    or range the mode `self` reads at (None where no symbol counts at any release: the list is then asked undated).
    A tree with neither `date_list` nor `source_inference` raises: the mode `self` is never asked undated in silence."""
    if not symbols:
        return {}, None
    d = W.date(api, symbols)
    if d is None:
        return dict(band=[], found=0, not_found=len(symbols), read=None), None
    return dict(band=sorted(int(x) for x in d["band"]), margin=d["margin"], found=d["found"], not_found=d["not_found"],
                top=[[int(o), int(c)] for o, c in d["counts"][:5]], read=str(d["read"])), d["read"]


def answer_list(api, L, qpath, label, force=False):
    list_id = os.path.basename(qpath)[:-4]
    out = L.derived("answers", label, f"{list_id}.tsv.gz")
    if os.path.exists(out) and not force:
        return list_id, "stored"
    with open(qpath) as fh:
        qs = list(csv.DictReader(fh, delimiter="\t"))
    syms = sorted({q["query"] for q in qs if q["kind"] == "symbol"})
    dating, self_release = self_dating(api, syms)
    with open(L.derived("answers", label, f"{list_id}.dating.json"), "w") as fh:
        json.dump(dating, fh, indent=1)
    groups = {}
    for q in qs:
        fr = self_release if q["from_release"] == "self" else W.reading(q["from_release"])
        groups.setdefault((fr, int(q["to_release"])), []).append(q)
    rows = []
    t0 = time.time()
    for (fr, to), group in groups.items():
        queries = [q["query"] for q in group]
        for route, bridges in (("idtrack_recorded", False), ("idtrack_inferred", True)):
            of = W.interface_of(api)
            res = api.convert_many(queries, from_release=fr, to_release=to, **W.arguments(dict(inference=bridges), of))
            for q, r in zip(group, res):
                ids = sorted({t.split(".")[0] for t in r.targets()}) if r.status != "error" else []
                rows.append(dict(list_id=list_id, line=q["line"], query=q["query"], kind=q["kind"], mode=q["mode"],
                                 from_release="" if fr is None else fr, to_release=to, route=route, ids=" ".join(ids),
                                 status=r.status, notes=",".join(W.notes(r, of))))
    with gzip.open(out + ".tmp", "wt") as fh:
        w = csv.DictWriter(fh, COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(out + ".tmp", out)
    return list_id, f"{len(rows)} answers in {time.time() - t0:.0f} s"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    LY.add_arguments(ap, force=True)
    ap.add_argument("--graph", required=True, action="append", help="organism=path of a graph (repeatable)")
    ap.add_argument("--label", help="the package's version label (default: the installed version)")
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args(argv)
    L = LY.from_args(a)
    from idtrack import API
    label = a.label or label_of()
    graphs = dict(g.split("=", 1) for g in a.graph)
    apis = {}
    for qpath in sorted(glob.glob(L.derived("questions", "*.tsv"))):
        lid = os.path.basename(qpath)[:-4]
        if a.only and lid not in a.only:
            continue
        with open(L.derived("lists", f"{lid}.json")) as fh:
            org = json.load(fh)["organism"]
        if org not in graphs:
            print(lid, "no graph for", org, flush=True)
            continue
        if org not in apis:
            apis[org] = API.load(graphs[org])
        print(*answer_list(apis[org], L, qpath, label, a.force), flush=True)


if __name__ == "__main__":
    main()
