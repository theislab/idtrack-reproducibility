"""IDTrack's answers for the retired ids without a gene-level successor: a step of its own, run in IDTrack's
environment on a released graph, so that the rebuilt links never depend on the package's tree.

Both halves of the fold are asked (each id with its lineage's half in `answer_queries.tsv`); the summaries of what
the answers give are written per half by `compare` and `judge`. Every such id is asked from
the old release of its step to the new release of the step and to the target release, with bridges allowed (IDTrack's
default) and with Ensembl's history alone (`inference=False`; `allow_bridges=False` before IDTrack 0.2.0),
`explain=True`. One JSON line per (id, target, mode) in `products/<organism>/answers_<version>.jsonl.gz`: the status,
the codes of the notes, the release read and whether at another than given, the best genes, every candidate
with its bridges, and the bridges taken with what they went through; `answers_<version>.json` records IDTrack's
version and commit, the graph file and its size.

    PYTHONPATH=<idtrack checkout>:$PYTHONPATH python -m idtrack_reproducibility.experiments.rebuild.answers \
        --organism homo_sapiens --graph <graph file>
"""
import argparse
import glob
import gzip
import json
import os
import subprocess
import time

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments.rebuild import step as ST
from idtrack_reproducibility.target import TARGET


def ask(api, gid, rel, to, bridges):
    t0 = time.time()
    try:
        of = W.interface_of(api)
        r = api.convert(gid, from_release=rel, to_release=to, explain=True, **W.arguments(dict(inference=bridges), of))
    except Exception as e:  # noqa: BLE001 - an error is an answer: recorded, never raised
        return dict(error=f"{type(e).__name__}: {e}", seconds=round(time.time() - t0, 4))
    taken = [dict(source=b.source, target=b.target, places=b.places, through=[list(x) for x in b.through])
             for b in W.shared_identifier_checks(r.path) if b.taken]
    return dict(status=r.status, notes=list(W.notes(r, of)), tie=r.tie, read_at=W.read_at(r, of),
                fallback=W.fallback(r, of), best=sorted({c.gene for c in r.candidates if c.best}),
                candidates=[dict(gene=c.gene, best=c.best,
                                 history_steps=W.history_steps(c, r.path.steps if r.path is not None else None),
                                 bridges=W.bridges_of(c, r.path.steps if r.path is not None else None))
                            for c in r.candidates], bridges_taken=taken, seconds=round(time.time() - t0, 4))


def export(organism):
    """Write the ids to ask (`answer_queries.tsv`), from the step tables; run in the benchmark's environment (IDTrack's
    environment reads no parquet)."""
    import pandas as pd

    parts = [pd.read_parquet(p) for p in sorted(glob.glob(os.path.join(ST.products(organism), "steps", "*.questions.parquet")))]
    q = pd.concat([p for p in parts if len(p)], ignore_index=True)
    q = q[q["tier1"].fillna("") == ""]
    q[["session", "gene_id", "old_release", "new_release", "fold"]].to_csv(
        os.path.join(ST.products(organism), "answer_queries.tsv"), sep="\t", index=False)
    print(organism, len(q), "ids to ask:", dict(q["fold"].value_counts()))


def questions(organism):
    import csv

    with open(os.path.join(ST.products(organism), "answer_queries.tsv")) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def run(organism, graph):
    import idtrack

    version = getattr(idtrack, "__version__", "") or "unknown"
    if version == "unknown":  # a checkout on the path, not installed: the version its pyproject.toml states
        import re

        src = os.path.dirname(os.path.dirname(os.path.abspath(idtrack.__file__)))
        with open(os.path.join(src, "pyproject.toml")) as fh:
            m = re.search(r'^version = "([^"]+)"', fh.read(), re.M)
        version = m.group(1) if m else version
    out = os.path.join(ST.products(organism), f"answers_{version}.jsonl.gz")
    q = questions(organism)
    t0 = time.time()
    api = idtrack.API.load(graph)
    load = time.time() - t0
    n = 0
    with gzip.open(out + ".tmp", "wt") as fo:
        for r in q:
            for to in sorted({int(r["new_release"]), TARGET}):
                for bridges in (True, False):
                    rec = dict(session=int(r["session"]), gene_id=r["gene_id"], release=int(r["old_release"]),
                               to_release=to, bridges_allowed=bridges,
                               **ask(api, r["gene_id"], int(r["old_release"]), to, bridges))
                    fo.write(json.dumps(rec) + "\n")
                    n += 1
    os.replace(out + ".tmp", out)
    src = os.path.dirname(os.path.dirname(os.path.abspath(idtrack.__file__)))
    commit = subprocess.run(["git", "-C", src, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    meta = dict(organism=organism, idtrack=version, idtrack_commit=commit, graph=os.path.basename(graph),
                graph_bytes=os.path.getsize(graph), load_seconds=round(load, 2), ids=int(len(q)), calls=n,
                seconds=round(time.time() - t0, 1), time=time.strftime("%Y-%m-%dT%H:%M:%S"))
    with open(os.path.join(ST.products(organism), f"answers_{version}.json"), "w") as fo:
        json.dump(meta, fo, indent=1)
    print(json.dumps(meta), flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--graph", default="")
    ap.add_argument("--export", action="store_true", help="only write the ids to ask (the benchmark's environment)")
    a = ap.parse_args(argv)
    if a.export:
        export(a.organism)
    else:
        run(a.organism, a.graph)


if __name__ == "__main__":
    main()
