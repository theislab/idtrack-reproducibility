"""IDTrack's answers for the expression experiment, in IDTrack's own environment (docs/experiments/expression_twice.md,
"Routes").

    python idtrack_answers.py <graph file> <folder> <release a> <release b> <label>

Reads `<folder>/queries.tsv` (`old_row`, `query`: the earlier table's gene id as written, without GENCODE's `_PAR_Y`
suffix) and writes into `<folder>/idtrack-<label>/`, the label being the run's version label of IDTrack (the one every
declared output of the run is named by):

- `idtrack_strict.tsv`: each query asked at release a for release b with inferred links off (`inference=False`;
  `allow_bridges=False` before IDTrack 0.2.0): recorded links only;
- `idtrack.tsv`: the same with inferred links (the default);

each with `old_row`, `query`, `status`, `notes` (the codes of the result's notes, `,`-joined), `best` (the best answer's genes without version, `;`-joined), `all`
(every candidate's gene); and `meta.json` (the label, the version the imported package reports, the graph, the time of
each route). It imports only IDTrack and
the standard library, so that nothing of this package depends on IDTrack's tree.
"""
import csv
import json
import os
import subprocess
import sys
import time


def switch_off(api):
    """The argument that turns inferred links off, in the loaded package's name: `inference` from IDTrack 0.2.0 on,
    `allow_bridges` before (read here, as this module imports nothing of the benchmark package)."""
    import inspect
    return "inference" if "inference" in inspect.signature(type(api).convert_many).parameters else "allow_bridges"


def note_codes(r):
    """The codes of a result's notes (IDTrack 0.2.0's `note_codes()`; its reasons before, the same codes)."""
    return tuple(r.note_codes()) if hasattr(r, "note_codes") else tuple(r.reasons or ())


def main(graph, folder, a, b, label):
    import idtrack
    version = getattr(idtrack, "__version__", "unknown")
    if version == "unknown":  # a checkout on the path, not installed: its tag
        src = os.path.dirname(os.path.dirname(os.path.abspath(idtrack.__file__)))
        p = subprocess.run(["git", "-C", src, "describe", "--tags", "--always"], capture_output=True, text=True)
        version = p.stdout.strip().lstrip("v") or version
    dest = os.path.join(folder, f"idtrack-{label}")
    os.makedirs(dest, exist_ok=True)
    t0 = time.time()
    api = idtrack.API.load(graph)
    meta = dict(label=label, idtrack=version, graph=os.path.basename(graph), from_release=a, to_release=b,
                load_seconds=round(time.time() - t0, 1))
    with open(os.path.join(folder, "queries.tsv")) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    queries = [r["query"] for r in rows]
    meta["queries"] = len(queries)
    for route, bridges in (("idtrack_strict", False), ("idtrack", True)):
        t0 = time.time()
        res = api.convert_many(queries, from_release=a, to_release=b, **{switch_off(api): bridges})
        tmp = os.path.join(dest, f"{route}.tsv.tmp")
        with open(tmp, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["old_row", "query", "status", "notes", "best", "all"])
            for r, q, x in zip(rows, queries, res):
                best = sorted({t.split(".")[0] for t in x.targets("best")})
                every = sorted({t.split(".")[0] for t in x.targets("all")})
                w.writerow([r["old_row"], q, x.status, ",".join(note_codes(x)), ";".join(best), ";".join(every)])
        os.replace(tmp, os.path.join(dest, f"{route}.tsv"))
        meta[f"{route}_seconds"] = round(time.time() - t0, 1)
    with open(os.path.join(dest, "meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
