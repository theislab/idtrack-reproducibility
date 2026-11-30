"""IDTrack's routes for the recount experiment, in IDTrack's own environment (docs/experiments/recount.md, "Routes").

    python -m idtrack_reproducibility.experiments.recount.idtrack_answers --graph <graph file> --routes <routes>
        --organism <organism> --label <label> [--a 93 --b 115] [--force]

For every pair of releases of the organism (`sources.pairs`), or the one given, reads `<routes>/<organism>/<a>_<b>/a_genes.tsv` (gene id of release a, the name a matrix holds) and writes, in the same folder:

- `idtrack_strict_<label>.tsv`: each id asked at release a for release b with inferred links off (`inference=False`;
  `allow_bridges=False` before IDTrack 0.2.0): recorded links only;
- `idtrack_<label>.tsv`: the same with inferred links (`allow_bridges=True`, the default);
- `idtrack_symbol_<label>.tsv`: the name asked at release a (the default arguments otherwise);

`<label>` names the package's version (default: the tag `git describe` gives for the package's checkout, e.g.
`v0.1.3`), so that the answers of later versions are kept beside earlier ones; `idtrack_meta_<label>.json` holds the
version, the graph and the seconds of each conversion;

each with `a_gene`, `answers` (the best answer's target genes without version, `;`-joined), `status`, `all` (every
candidate's target). Besides IDTrack it imports only the standard library and the experiment's list of pairs
(`sources.py`, itself of the standard library), so that it runs in a tree's environment and the expensive tables never
depend on IDTrack's tree. A pair whose answers of the label are there is skipped unless `--force`.
"""
import csv
import json
import os
import sys
import time


def switch_off(api):
    """The argument that turns inferred links off, in the loaded package's name: `inference` from IDTrack 0.2.0 on,
    `allow_bridges` before."""
    import inspect
    return "inference" if "inference" in inspect.signature(type(api).convert_many).parameters else "allow_bridges"


def answer(graph, folder, a, b, label=None, api=None, load_seconds=None):
    import idtrack
    if api is None:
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


def main(argv=None):
    import argparse
    import idtrack
    from idtrack_reproducibility.experiments.recount import sources as S
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.recount.idtrack_answers")
    ap.add_argument("--graph", required=True)
    ap.add_argument("--routes", required=True, help="the experiment's routes folder (`<experiment>/routes`)")
    ap.add_argument("--organism", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--a", type=int)
    ap.add_argument("--b", type=int)
    ap.add_argument("--force", action="store_true")
    x = ap.parse_args(argv)
    pairs = [(x.a, x.b)] if x.a and x.b else S.pairs(x.organism)
    t0 = time.time()
    api = idtrack.API.load(x.graph)
    load = round(time.time() - t0, 1)
    for a, b in pairs:
        folder = os.path.join(x.routes, x.organism, f"{a}_{b}")
        if os.path.exists(os.path.join(folder, f"idtrack_meta_{x.label}.json")) and not x.force:
            continue
        answer(x.graph, folder, a, b, x.label, api=api, load_seconds=load)


if __name__ == "__main__":
    main()
