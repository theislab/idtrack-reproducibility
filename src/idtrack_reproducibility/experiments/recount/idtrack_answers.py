"""IDTrack's routes for the recount experiment, in IDTrack's own environment (docs/experiments/recount.md, "Routes").

    python idtrack_answers.py <graph file> <routes folder> <release a> <release b> [<label>]

Reads `<routes folder>/a_genes.tsv` (gene id of release a, the name a matrix holds) and writes, in the same folder:

- `idtrack_strict_<label>.tsv`: each id asked at release a for release b with inferred links off (`inference=False`;
  `allow_bridges=False` before IDTrack 0.2.0): recorded links only;
- `idtrack_<label>.tsv`: the same with inferred links (`allow_bridges=True`, the default);
- `idtrack_symbol_<label>.tsv`: the name asked at release a (the default arguments otherwise);

`<label>` names the package's version (default: the tag `git describe` gives for the package's checkout, e.g.
`v0.1.3`), so that the answers of later versions are kept beside earlier ones; `idtrack_meta_<label>.json` holds the
version, the graph and the seconds of each conversion;

each with `a_gene`, `answers` (the best answer's target genes without version, `;`-joined), `status`, `all` (every
candidate's target). It imports only IDTrack and the standard library, so that it runs in a tree's environment, and
nothing of this package, so that the expensive tables never depend on IDTrack's tree.
"""
import csv
import json
import os
import sys
import time


def switch_off(api):
    """The argument that turns inferred links off, in the loaded package's name: `inference` from IDTrack 0.2.0 on,
    `allow_bridges` before (read here, as this module imports nothing of the benchmark package)."""
    import inspect
    return "inference" if "inference" in inspect.signature(type(api).convert_many).parameters else "allow_bridges"


def main(graph, folder, a, b, label=None):
    import idtrack
    t0 = time.time()
    api = idtrack.API.load(graph)
    load_seconds = round(time.time() - t0, 1)
    with open(os.path.join(folder, "a_genes.tsv")) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    ids = [r["a_gene"] for r in rows]
    names = [r["name"] for r in rows]
    import subprocess
    src = os.path.dirname(os.path.dirname(os.path.abspath(idtrack.__file__)))
    git = subprocess.run(["git", "-C", src, "describe", "--tags", "--always", "--dirty"], capture_output=True, text=True)
    label = label or git.stdout.strip() or "unknown"
    meta = dict(label=label, idtrack=getattr(idtrack, "__version__", ""), idtrack_source=git.stdout.strip() or None,
                graph=os.path.basename(graph), graph_load_seconds=load_seconds, a=a, b=b, genes=len(ids))
    for route, queries, bridges in (("idtrack_strict", ids, False), ("idtrack", ids, True),
                                    ("idtrack_symbol", names, True)):
        t0 = time.time()
        res = api.convert_many(queries, from_release=a, to_release=b, **{switch_off(api): bridges})
        with open(os.path.join(folder, f"{route}_{label}.tsv"), "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["a_gene", "answers", "status", "all"])
            for g, r in zip(ids, res):
                best = sorted({x.split(".")[0] for x in r.targets("best")})
                every = sorted({x.split(".")[0] for x in r.targets("all")})
                w.writerow([g, ";".join(best), r.status, ";".join(every)])
        meta[f"{route}_seconds"] = round(time.time() - t0, 1)
    with open(os.path.join(folder, f"idtrack_meta_{label}.json"), "w") as fh:
        json.dump(meta, fh, indent=1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5] if len(sys.argv) > 5 else None)
