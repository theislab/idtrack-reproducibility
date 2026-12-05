"""IDTrack's answers for every distinct (symbol, release at the entry's date) of the entries table.

Usage (in an environment with IDTrack on the path):
    python -m idtrack_reproducibility.experiments.knowledge.answers --graph <graph .npz> [--version <label>]

Three readings per symbol, each one call of `API.convert_many` to the graph's snapshot release (the target):

- `idtrack_none`: no release given (the symbol read at the target, or where it names nothing there at its latest
  release);
- `idtrack_date`: `from_release` = the release at the entry's date;
- `idtrack_date_recorded`: the same with inferred links off (`inference=False`; `allow_bridges=False` before IDTrack
  0.2.0): Ensembl's recorded history only.

Writes `answers/<version>/answers.tsv.gz`: route, symbol, from_release, status, best (the best view's Ensembl gene
ids without version, `|`-joined), all (every candidate), bridges (the most bridges on a best candidate,
`words.most_bridges`: on IDTrack 0.2.0, 1 where one rests on an inferred link), match,
fallback, notes (the codes of the result's notes, `,`-joined); and `answers/<version>/manifest.json` (graph file, its size, the package's version and commit,
seconds). The version label defaults to the package's version (`idtrack.__version__`, else `--version`).
"""
import argparse
import gzip
import json
import os
import subprocess
import time

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments.knowledge import paths as P

COLUMNS = ("route", "symbol", "from_release", "status", "best", "all", "bridges", "match", "fallback", "notes")
ROUTES = ("idtrack_none", "idtrack_date", "idtrack_date_recorded")


def base(x):
    return x.split(".")[0]


TABLES = ("entries.tsv.gz", "places_entries.tsv.gz")


def questions():
    """[(symbol, release)] distinct over the entries tables (the lists' and the places')."""
    out = set()
    for t in TABLES:
        if not os.path.exists(P.tables(t)):
            continue
        with gzip.open(P.tables(t), "rt") as fh:
            head = fh.readline().rstrip("\n").split("\t")
            i, j = head.index("symbol"), head.index("release_at_date")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                out.add((f[i], int(f[j])))
    return sorted(out)


def _text(x):
    return "" if x is None else x


def row(route, symbol, rel, r, of):
    best = r.view("best") if r.status != "error" else ()
    return dict(route=route, symbol=symbol, from_release=rel if rel is not None else "", status=r.status,
                best="|".join(sorted({base(c.gene) for c in best})),
                all="|".join(sorted({base(c.gene) for c in (r.view("all") if r.status != "error" else ())})),
                bridges=_text(W.most_bridges(best)), match=r.match or "",
                fallback=int(bool(W.fallback(r, of))), notes=",".join(W.notes(r, of)))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--graph", required=True)
    ap.add_argument("--version")
    a = ap.parse_args(argv)
    import idtrack
    from idtrack import API

    version = a.version or getattr(idtrack, "__version__", "unknown")
    t0 = time.time()
    api = API.load(a.graph)
    of = W.interface_of(api)
    load_s = time.time() - t0
    qs = questions()
    os.makedirs(P.answers(version), exist_ok=True)
    out = P.answers(version, "answers.tsv.gz")
    tmp = out + ".part"
    n = 0
    with gzip.open(tmp, "wt") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        symbols = sorted({s for s, _ in qs})
        for r_, s in zip(api.convert_many(symbols), symbols):
            fh.write("\t".join(str(v) for v in row("idtrack_none", s, None, r_, of).values()) + "\n")
            n += 1
        by_rel = {}
        for s, rel in qs:
            by_rel.setdefault(rel, []).append(s)
        for rel, syms in sorted(by_rel.items()):
            for route, bridges in (("idtrack_date", True), ("idtrack_date_recorded", False)):
                for r_, s in zip(api.convert_many(syms, **W.arguments(dict(from_release=rel, inference=bridges), of)), syms):
                    fh.write("\t".join(str(v) for v in row(route, s, rel, r_, of).values()) + "\n")
                    n += 1
    os.replace(tmp, out)
    pkg = os.path.dirname(os.path.dirname(os.path.abspath(idtrack.__file__)))
    try:
        commit = subprocess.run(["git", "-C", pkg, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    except OSError:
        commit = ""
    json.dump(dict(graph=os.path.basename(a.graph), graph_bytes=os.path.getsize(a.graph), version=version, commit=commit,
                   load_seconds=round(load_s, 1), seconds=round(time.time() - t0, 1), answers=n,
                   questions=len(qs)), open(P.answers(version, "manifest.json"), "w"), indent=1)
    print(n, "answers", round(time.time() - t0), "s")


if __name__ == "__main__":
    main()
