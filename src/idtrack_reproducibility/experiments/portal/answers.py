"""IDTrack's answers for every removed id, from the old pin's release to the new pin's (docs/experiments/portal.md,
"IDTrack's answers"). Runs in the tree's environment with IDTrack importable; the only step that depends on the package.

    python -m idtrack_reproducibility.experiments.portal.answers --graph homo_sapiens=<graph.npz> \
        --graph mus_musculus=<graph.npz> [--explain <id>,<id>,...]

Each id of `<derived>/lists.tsv` is asked `convert(id, from_release=<old pin>, to_release=<new pin>)` twice: with
recorded links only (`inference=False`; `allow_bridges=False` before IDTrack 0.2.0) and with inferred links (the
default). Writes
`<derived>/answers_<label>_<organism>.tsv` (the label: IDTrack's version, or `git-<commit>` for a checkout that is
not installed) (columns `COLUMNS`); the ids named by `--explain` are asked again
with `explain=True` and their results written whole to `<derived>/explain_<label>.jsonl`.
"""
import argparse
import json
import os
import time

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments.portal import lists as L
from idtrack_reproducibility.experiments.portal import store as P

COLUMNS = ["migration", "organism", "feature_id", "from_release", "to_release", "mode", "status", "notes",
           "match", "best", "all", "best_bridges", "tie", "idtrack", "idtrack_commit", "graph", "seconds"]


def gene(x):
    return x.split(".")[0]


def ask(api, gid, a, b, bridges, explain=False):
    t0 = time.monotonic()
    of = W.interface_of(api)
    r = api.convert(gid, from_release=a, to_release=b, explain=explain, **W.arguments(dict(inference=bridges), of))
    best = [c for c in r.candidates if c.best]
    return r, dict(status=r.status, notes=",".join(W.notes(r, of)), match=r.match or "",
                   best="|".join(sorted({gene(c.target) for c in best})),
                   all="|".join(sorted({gene(c.target) for c in r.candidates})),
                   best_bridges="|".join("" if W.bridges_of(c, r.path.steps if r.path is not None else None) is None
                                         else str(W.bridges_of(c, r.path.steps if r.path is not None else None))
                                         for c in sorted(best, key=lambda c: c.target)),
                   tie=int(bool(r.tie)), seconds=round(time.monotonic() - t0, 4))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--graph", action="append", default=[], help="organism=path (repeat)")
    ap.add_argument("--explain", default="", help="ids whose results are written whole, with their paths")
    a = ap.parse_args(argv)
    from idtrack import API
    from idtrack import _version
    version, commit = _version.package_version(), _version.package_commit()
    # a checkout on the path is not an installed distribution: it is named by its commit
    label = version if version != "unknown" else f"git-{(commit or 'unknown')[:7]}"
    graphs = dict(g.split("=", 1) for g in a.graph)
    rows = L.read_tsv(os.path.join(P.derived_root(), "lists.tsv"))
    explain = {x for x in a.explain.split(",") if x}
    ex_out = []
    for org, path in graphs.items():
        before = set(os.listdir(os.path.dirname(os.path.abspath(path))))
        api = API.load(path)
        after = set(os.listdir(os.path.dirname(os.path.abspath(path))))
        print(f"{org}: loaded; files written beside the graph: {sorted(after - before)}", flush=True)
        out = []
        for r in (x for x in rows if x["organism"] == org):
            m = L.MIGRATIONS[r["migration"]]
            for mode, bridges in (("recorded", False), ("inferred", True)):
                res, d = ask(api, r["feature_id"], m["old_release"], m["new_release"], bridges)
                out.append(dict(migration=r["migration"], organism=org, feature_id=r["feature_id"],
                                from_release=m["old_release"], to_release=m["new_release"], mode=mode,
                                idtrack=version, idtrack_commit=commit, graph=os.path.basename(path), **d))
                if r["feature_id"] in explain:
                    full, _ = ask(api, r["feature_id"], m["old_release"], m["new_release"], bridges, explain=True)
                    ex_out.append(dict(migration=r["migration"], mode=mode, result=full.to_dict()))
        L.write_tsv(os.path.join(P.derived_root(), f"answers_{label}_{org}.tsv"), out, COLUMNS)
        print(org, len(out), "answers", flush=True)
    if ex_out:
        with open(os.path.join(P.derived_root(), f"explain_{label}.jsonl"), "w") as fh:
            for e in ex_out:
                fh.write(json.dumps(e, default=str) + "\n")


if __name__ == "__main__":
    main()
