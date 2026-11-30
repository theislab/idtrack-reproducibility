"""IDTrack's answers for the expression experiment, in IDTrack's own environment (docs/experiments/expression_twice.md,
"Routes").

    python idtrack_answers.py <graph file> <folder> <release a> <release b>

Reads `<folder>/queries.tsv` (`old_row`, `query`: the earlier table's gene id as written, without GENCODE's `_PAR_Y`
suffix) and writes into `<folder>/idtrack-<version>/`:

- `idtrack_strict.tsv`: each query asked at release a for release b with `allow_bridges=False` (recorded links only);
- `idtrack.tsv`: the same with inferred links (`allow_bridges=True`, the default);

each with `old_row`, `query`, `status`, `reason`, `best` (the best answer's genes without version, `;`-joined), `all`
(every candidate's gene); and `meta.json` (the version, the graph, the time of each route). It imports only IDTrack and
the standard library, so that nothing of this package depends on IDTrack's tree.
"""
import csv
import json
import os
import subprocess
import sys
import time


def main(graph, folder, a, b):
    import idtrack
    version = getattr(idtrack, "__version__", "unknown")
    if version == "unknown":  # a checkout on the path, not installed: its tag
        src = os.path.dirname(os.path.dirname(os.path.abspath(idtrack.__file__)))
        p = subprocess.run(["git", "-C", src, "describe", "--tags", "--always"], capture_output=True, text=True)
        version = p.stdout.strip().lstrip("v") or version
    dest = os.path.join(folder, f"idtrack-{version}")
    os.makedirs(dest, exist_ok=True)
    t0 = time.time()
    api = idtrack.API.load(graph)
    meta = dict(idtrack=version, graph=os.path.basename(graph), from_release=a, to_release=b,
                load_seconds=round(time.time() - t0, 1))
    with open(os.path.join(folder, "queries.tsv")) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    queries = [r["query"] for r in rows]
    meta["queries"] = len(queries)
    for route, bridges in (("idtrack_strict", False), ("idtrack", True)):
        t0 = time.time()
        res = api.convert_many(queries, from_release=a, to_release=b, allow_bridges=bridges)
        tmp = os.path.join(dest, f"{route}.tsv.tmp")
        with open(tmp, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["old_row", "query", "status", "reason", "best", "all"])
            for r, q, x in zip(rows, queries, res):
                best = sorted({t.split(".")[0] for t in x.targets("best")})
                every = sorted({t.split(".")[0] for t in x.targets("all")})
                w.writerow([r["old_row"], q, x.status, x.reason or "", ";".join(best), ";".join(every)])
        os.replace(tmp, os.path.join(dest, f"{route}.tsv"))
        meta[f"{route}_seconds"] = round(time.time() - t0, 1)
    with open(os.path.join(dest, "meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
