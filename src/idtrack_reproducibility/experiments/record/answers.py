"""IDTrack's answers for experiments `record` and `joins`: every primary gene id of a source release converted to a
target release (docs/experiments/record.md, "IDTrack's answers"). The only step that imports `idtrack`.

Usage: python -m idtrack_reproducibility.experiments.record.answers --organism <o> --graph <graph.npz> --label <label>
           [--pairs <R:T,...|grid>] [--mode bridges|recorded|both] [--shard i/n] [--force]

`grid`: every source release to the target release 115, both modes, and every source release before each release of
`JOIN_TARGETS` to it, with inferred links (`bridges`). The ids are the GTF's (region primary) without version, read at
their release (`from_release=R`), as a list of a release is written. `recorded` is inferred links off (`inference=False`; `allow_bridges=False` before IDTrack 0.2.0: recorded
links only); `bridges` the default (inferred links allowed).

Writes `experiments/record/answers/<label>/<organism>/R<R>_T<T>_<mode>.tsv.gz` (one row per id: the status, the
release the id was read at, the best answer's genes without version, whether it is a tie, the fewest inferred links
among the best candidates) and beside it `R<R>_T<T>_<mode>.json` (the label, the package's version and checkout
commit, the graph file, seconds). An existing answer file is not made again unless `--force`.
"""
import argparse
import json
import os
import subprocess
import time

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments.record import history as HI
from idtrack_reproducibility.harness import harness_lib as H

JOIN_TARGETS = (75, 84, 93, 98, 110, HI.TARGET)
COLS = ["query", "status", "read_at", "fallback", "best", "tie", "bridges", "history_steps"]


def grid(org):
    rels = [r for r in H.gtf_releases(org) if r <= HI.TARGET]
    out = [(r, HI.TARGET, m) for r in rels if r < HI.TARGET for m in ("recorded", "bridges")]
    for t in JOIN_TARGETS:
        if t == HI.TARGET or t not in rels:
            continue
        out += [(r, t, "bridges") for r in rels if r < t]
    return out


def version_of():
    """IDTrack's version and the commit of its checkout (recorded beside the answers; the label names them)."""
    import idtrack
    src = os.path.dirname(os.path.dirname(os.path.abspath(idtrack.__file__)))
    try:
        commit = subprocess.run(["git", "-C", src, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", src, "status", "--porcelain", "--", "idtrack"], capture_output=True,
                               text=True).stdout.strip()
    except OSError:
        commit, dirty = "", ""
    return idtrack.__version__, commit, bool(dirty)


def answer(api, org, R, T, mode):
    ids = sorted(H.gtf_genes(org, R, "primary"))
    t0 = time.time()
    of = W.interface_of(api)
    res = api.convert_many(ids, from_release=R, to_release=T, **W.arguments(dict(inference=(mode == "bridges")), of))
    rows = []
    for x, r in zip(ids, res):
        best = r.view("best") if r.status in ("converted", "tie") else ()
        genes = sorted({c.target.split(".")[0] for c in best})
        links = [W.bridges_of(c) for c in best]  # None from 4ed8ba9 on: the result states no count (waits for the engine)
        rows.append((x, r.status, "" if W.read_at(r, of) is None else W.read_at(r, of), int(W.fallback(r, of)),
                     ";".join(genes), int(r.tie), "" if None in links else min(links, default=""),
                     min((c.history_steps for c in best), default="")))
    return rows, time.time() - t0


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--graph", required=True)
    ap.add_argument("--pairs", default="grid")
    ap.add_argument("--mode", default="both")
    ap.add_argument("--shard", default="1/1")
    ap.add_argument("--label", required=True, help="IDTrack's version label: names the folder of the answers")
    ap.add_argument("--force", action="store_true", help="make again the answer files that exist")
    a = ap.parse_args(argv)
    from idtrack import API
    version, commit, dirty = version_of()
    d = HI.out_dir("record", "answers", a.label, a.organism)
    if a.pairs == "grid":
        todo = grid(a.organism)
    else:
        modes = ("recorded", "bridges") if a.mode == "both" else (a.mode,)
        todo = [(int(p.split(":")[0]), int(p.split(":")[1]), m) for p in a.pairs.split(",") for m in modes]
    i, n = (int(x) for x in a.shard.split("/"))
    todo = [t for k, t in enumerate(todo) if k % n == i - 1]
    if not a.force:
        todo = [t for t in todo if not os.path.exists(os.path.join(d, f"R{t[0]}_T{t[1]}_{t[2]}.tsv.gz"))]
    if not todo:
        print("nothing to do", flush=True)
        return
    t0 = time.time()
    api = API.load(a.graph)
    load = time.time() - t0
    print(f"loaded {a.graph} in {load:.0f} s; {len(todo)} answer files to make", flush=True)
    for R, T, mode in todo:
        rows, sec = answer(api, a.organism, R, T, mode)
        base = os.path.join(d, f"R{R}_T{T}_{mode}")
        H.write_tsv_gz(base + ".tsv.gz", COLS, rows)
        with open(base + ".json.tmp", "w") as fo:
            json.dump(dict(organism=a.organism, source=R, target=T, mode=mode, ids=len(rows), seconds=round(sec, 1),
                           label=a.label, idtrack_version=version, idtrack_commit=commit, checkout_modified=dirty,
                           graph=os.path.basename(a.graph), load_seconds=round(load, 1)), fo, indent=1)
        os.replace(base + ".json.tmp", base + ".json")
        print(f"R{R} T{T} {mode}: {len(rows)} ids, {sec:.0f} s", flush=True)


if __name__ == "__main__":
    main()
