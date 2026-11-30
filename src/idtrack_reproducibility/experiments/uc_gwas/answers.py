"""IDTrack's answers for every question the units ask (the only step that runs IDTrack).

Usage (in an environment with IDTrack on the path):
    python -m idtrack_reproducibility.experiments.uc_gwas.answers --graph <graph .npz> [--version <label>]

Four readings of every reported string, each one call of `API.convert_many` to the graph's snapshot release (115):

- `idtrack_none`: no release given (the string read at 115, or where it names nothing there, where the graph holds it);
- `idtrack_date`: `from_release` = the release at the paper's date (IDTrack given the release);
- `idtrack_date_recorded`: the same with inferred links off (`inference=False`; `allow_bridges=False` before IDTrack
  0.2.0): Ensembl's recorded history only;
- `idtrack_self`: the release IDTrack finds for the paper's whole list of reported strings
  (`API.source_inference(strings, mode="release")`, the first origin of its band), the list read there (IDTrack dated
  by itself). A paper's list whose strings count at no release is read without a release.

Every result is stored, the sealed half's too (they are scored only when the package is frozen). Writes
`answers/<version>/answers.tsv.gz` (route, string, release, status, best: the best view's Ensembl gene ids without
version, `|`-joined; all: every candidate; bridges: the most bridges on a best candidate; match; graph_id;
from_databases; decided_by; fallback; notes: the codes of the result's notes; other_readings: their number), `answers/<version>/self_dating.tsv.gz`
(per paper: the release at its date, the band's releases, the margin, the release read) and
`answers/<version>/manifest.json` (graph file, its size, the package's version and commit, seconds).
"""
import argparse
import gzip
import json
import os
import subprocess
import time

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments.uc_gwas import paths as P

COLUMNS = ("route", "string", "release", "status", "best", "all", "bridges", "match", "graph_id", "from_databases",
           "decided_by", "fallback", "notes", "other_readings")
ROUTES = ("idtrack_none", "idtrack_date", "idtrack_date_recorded", "idtrack_self")


def base(x):
    return x.split(".")[0]


def row(route, s, rel, r, of):
    ok = r.status != "error"
    best = r.view("best") if ok else ()
    return (route, s, "" if rel is None else rel, r.status, "|".join(sorted({base(c.gene) for c in best})),
            "|".join(sorted({base(c.gene) for c in (r.view("all") if ok else ())})),
            "" if W.most_bridges(best) is None else W.most_bridges(best), r.match or "", r.graph_id or "",
            "|".join(r.from_databases or ()), r.decided_by or "", int(bool(W.fallback(r, of))),
            ",".join(W.notes(r, of)), len(r.other_readings or ()))


def _papers():
    with gzip.open(P.tables("papers.tsv.gz"), "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            d = dict(zip(head, line.rstrip("\n").split("\t")))
            d["strings"] = d["strings"].split("|")
            yield d


def _origin_release(origin):
    return int(origin[-1]) if isinstance(origin, (list, tuple)) else int(origin)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--graph", required=True)
    ap.add_argument("--version")
    a = ap.parse_args(argv)
    import idtrack
    from idtrack import API
    from idtrack.errors import UnknownIdentifierError

    version = a.version or getattr(idtrack, "__version__", "unknown")
    t0 = time.time()
    api = API.load(a.graph)
    of = W.interface_of(api)
    load_s = time.time() - t0
    papers = list(_papers())
    qs = sorted({(s, int(p["release_at_date"])) for p in papers for s in p["strings"]})
    os.makedirs(P.answers(version), exist_ok=True)
    out = P.answers(version, "answers.tsv.gz")
    secs = {}
    with gzip.open(out + ".part", "wt") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        t = time.time()
        strings = sorted({s for s, _ in qs})
        for r_, s in zip(api.convert_many(strings), strings):
            fh.write("\t".join(map(str, row("idtrack_none", s, None, r_, of))) + "\n")
        secs["idtrack_none"] = round(time.time() - t, 1)
        by_rel = {}
        for s, rel in qs:
            by_rel.setdefault(rel, []).append(s)
        for route, bridges in (("idtrack_date", True), ("idtrack_date_recorded", False)):
            t = time.time()
            for rel, syms in sorted(by_rel.items()):
                for r_, s in zip(api.convert_many(syms, **W.arguments(dict(from_release=rel, inference=bridges), of)), syms):
                    fh.write("\t".join(map(str, row(route, s, rel, r_, of))) + "\n")
            secs[route] = round(time.time() - t, 1)
        t = time.time()
        dating, by_self = [], {}
        for p in papers:
            try:
                inf = api.source_inference(p["strings"], mode="release")
                band = [_origin_release(o) for o in inf.band]
                rel, margin = band[0], inf.margin
            except UnknownIdentifierError:
                band, rel, margin = [], None, ""
            dating.append((p["pmid"], p["release_at_date"], "|".join(map(str, band)), margin, "" if rel is None else rel))
            for s in p["strings"]:
                by_self.setdefault(rel, set()).add(s)
        secs["self_dating"] = round(time.time() - t, 1)
        t = time.time()
        for rel, syms in sorted(by_self.items(), key=lambda kv: (kv[0] is None, kv[0] or 0)):
            syms = sorted(syms)
            for r_, s in zip(api.convert_many(syms, from_release=rel), syms):
                fh.write("\t".join(map(str, row("idtrack_self", s, rel, r_, of))) + "\n")
        secs["idtrack_self"] = round(time.time() - t, 1)
    os.replace(out + ".part", out)
    with gzip.open(P.answers(version, "self_dating.tsv.gz"), "wt") as fh:
        fh.write("pmid\trelease_at_date\tband\tmargin\trelease_read\n")
        for d in dating:
            fh.write("\t".join(map(str, d)) + "\n")
    pkg = os.path.dirname(os.path.dirname(os.path.abspath(idtrack.__file__)))
    commit = subprocess.run(["git", "-C", pkg, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    json.dump(dict(graph=os.path.basename(a.graph), graph_bytes=os.path.getsize(a.graph), version=version, commit=commit,
                   load_seconds=round(load_s, 1), seconds=round(time.time() - t0, 1), route_seconds=secs,
                   questions=len(qs), strings=len({s for s, _ in qs}), papers=len(papers)),
              open(P.answers(version, "manifest.json"), "w"), indent=1)
    print(len(qs), "questions", round(time.time() - t0), "s")


if __name__ == "__main__":
    main()
