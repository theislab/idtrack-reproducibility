"""IDTrack's answers for the retired ids of the units: a step of its own, run in IDTrack's environment on a released
graph, so that the alignments and the instrument never depend on the package's tree.

Every retired id is asked from its last release to the target, twice: as IDTrack answers by default (bridges
allowed) and with Ensembl's history alone (inferred links off (`inference=False`; `allow_bridges=False` before IDTrack 0.2.0), with `explain=True`. One JSON line per (id,
mode) in `products/<scope>/<organism>/answers_<label>.jsonl.gz` (the label: IDTrack's version): the status, the
codes of the notes (`reasons`), the tie, what decided, and per candidate the gene, whether it is best, its bridges,
the number of events of Ensembl's history on its path (`words.history_steps`), what it rests on (`route`, IDTrack
0.2.0), how its target is attached (`final_confidence`), whether the identifier is the display name of its entry gene
(`display_name`, `display_rank`), the kinds of its path's steps and the history steps of its path (Ensembl's score of
each), and the bridges taken with the identifiers they went through;
`answers_<label>.json` records IDTrack's version, the graph file and its size.
"""
import gzip
import json
import os
import subprocess
import time

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments.sequence import pipeline as P
from idtrack_reproducibility.harness import harness_lib as H

TARGET = P.TARGET


def _candidate(c, steps):
    hist = [dict(source=s.source, target=s.target, old=s.old_release, new=s.new_release, weight=s.weight,
                 splits=s.splits, merges=s.merges, places=s.places) for s in (steps[i] for i in c.path)
            if s.kind == "history"]
    kinds = [steps[i].kind for i in c.path]
    # from 4ed8ba9 on the result has no `bridges` (counted here from the path) and no `bridge_gap` (None); IDTrack
    # 0.2.0 has no `history_steps` (counted here from the path) and states what the candidate rests on (`route`)
    return dict(gene=c.gene, target=c.target, best=c.best, bridges=W.bridges_of(c, steps), bridge_gap=W.bridge_gap_of(c),
                history_steps=W.history_steps(c, steps), route=getattr(c, "route", None),
                final_confidence=c.final_confidence, display_name=c.display_name, display_rank=c.display_rank,
                kinds=kinds, history=hist)


def ask(api, gid, rel, bridges):
    t0 = time.time()
    try:
        of = W.interface_of(api)
        r = api.convert(gid, from_release=rel, to_release=TARGET, explain=True, **W.arguments(dict(inference=bridges), of))
    except Exception as e:  # noqa: BLE001  (an error is an answer: recorded, never raised)
        return dict(error=f"{type(e).__name__}: {e}", seconds=round(time.time() - t0, 4))
    steps = r.path.steps if r.path is not None else ()
    taken = [dict(source=b.source, target=b.target, places=b.places, through=[list(x) for x in b.through])
             for b in W.shared_identifier_checks(r.path) if b.taken]
    return dict(status=r.status, reasons=list(W.notes(r, of)), tie=r.tie, decided_by=r.decided_by, graph_id=r.graph_id,
                from_release=W.read_at(r, of), fallback=W.fallback(r, of),
                candidates=[_candidate(c, steps) for c in r.candidates], bridges_taken=taken,
                seconds=round(time.time() - t0, 4))


def answers_path(org, label):
    return os.path.join(P.products(org), f"answers_{label}.jsonl.gz")


def run(org, graph, label):
    import idtrack

    if not graph:
        raise SystemExit("answers: --graph <IDTrack graph file of the organism>")
    q = [r for r in H.read_tsv(os.path.join(P.products(org), "queries.tsv.gz")) if "retired" in r["roles"].split(";")]
    t0 = time.time()
    api = idtrack.API.load(graph)
    load = time.time() - t0
    out = answers_path(org, label)
    n = 0
    with gzip.open(out + ".tmp", "wt") as fo:
        for r in q:
            for bridges in (True, False):
                rec = dict(gene_id=r["gene_id"], release=int(r["release"]), bridges_allowed=bridges,
                           **ask(api, r["gene_id"], int(r["release"]), bridges))
                fo.write(json.dumps(rec) + "\n")
                n += 1
    os.replace(out + ".tmp", out)
    src = os.path.dirname(os.path.dirname(os.path.abspath(idtrack.__file__)))
    commit = subprocess.run(["git", "-C", src, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    meta = dict(organism=org, idtrack=getattr(idtrack, "__version__", ""), idtrack_commit=commit,
                graph=os.path.basename(graph), graph_bytes=os.path.getsize(graph), load_seconds=round(load, 2),
                calls=n, seconds=round(time.time() - t0, 1), time=time.strftime("%Y-%m-%dT%H:%M:%S"))
    meta["label"] = label
    with open(answers_path(org, label)[: -len(".jsonl.gz")] + ".json", "w") as fo:
        json.dump(meta, fo, indent=1)
    print(json.dumps(meta), flush=True)


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.sequence.answers")
    ap.add_argument("--organism", action="append", default=[], required=True)
    ap.add_argument("--scope", default="pilot", choices=sorted(P.SCOPES))
    ap.add_argument("--graph", required=True, help="IDTrack's graph file of the organism")
    ap.add_argument("--label", required=True, help="IDTrack's version label, which names the outputs")
    a = ap.parse_args(argv)
    P.configure(a.scope, "primary")
    for org in a.organism:
        run(org, a.graph, a.label)

if __name__ == "__main__":
    main()
