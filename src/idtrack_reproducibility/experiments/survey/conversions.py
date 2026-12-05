"""What a list's release changes in its conversion (docs/experiments/survey.md, "What the band costs").

Usage:
    python -m idtrack_reproducibility.experiments.survey.conversions plan --label idtrack-0.1.3
    python -m idtrack_reproducibility.experiments.survey.conversions run --label idtrack-0.1.3 --organism <o>
        --graph <graph.npz> [--shard i/n]            (in the IDTrack tree's environment, its checkout on the path)

- `plan` (no IDTrack): per organism, every distinct id and symbol of the dated whole lists (`strings.json.gz`) and the
  releases to read them at: every release of any list's band, every release that is any list's best, and `none`
  (read as IDTrack reads a string without a release: at the snapshot release, or the latest at which it is active):
  `<records>/census/conversions/<label>/<organism>/plan.json`.
- `run`: each string converted from each planned release to the target release (`target.py`), as
  `API.convert_many(strings, from_release=r, to_release=TARGET)`; the answer of a string is its best targets (sorted,
  `|` between them) and its status: `<release>.json.gz` ({string: answer}), one file per release, written whole (a
  release whose file exists is done, so a run that stops goes on).

The analysis reads these tables: the share of a list's identifiers whose answer differs between the releases of its
band (`band_cost`), and the share whose answer at a release chosen from the year of deposit equals the answer at the
list's own best release (`year_reading`).
"""
import argparse
import gzip
import json
import os
import sys
import time

from idtrack_reproducibility.experiments.survey import store as S
from idtrack_reproducibility.target import TARGET

KINDS = ("ids", "symbols")
CHUNK = 20000


def folder(label, organism):
    return os.path.join(S.records_root(), "census", "conversions", label, organism)


def answer_key(result):
    targets = sorted(c.target for c in result.view("best")) if result.status != "error" else []
    return "|".join(targets) + "#" + str(result.status)


def plan(label, datings, contents):
    """datings: [dating row]; contents: sha -> content doc. Writes the plans; returns {organism: (strings, releases)}."""
    by = {}
    for d in datings:
        org = d["organism"]
        strings, releases = by.setdefault(org, (set(), set()))
        doc = contents(d["content"])
        for kind in KINDS:
            if d.get(f"{kind}_best") is None:
                continue
            strings.update(doc.get(kind) or [])
            releases.update(int(r) for r in d.get(f"{kind}_band") or [])
            releases.add(int(d[f"{kind}_best"]))
    out = {}
    for org, (strings, releases) in by.items():
        f = folder(label, org)
        os.makedirs(f, exist_ok=True)
        with gzip.open(os.path.join(f, "strings.json.gz.tmp"), "wt") as fh:
            json.dump(sorted(strings), fh)
        os.replace(os.path.join(f, "strings.json.gz.tmp"), os.path.join(f, "strings.json.gz"))
        rel = sorted(r for r in releases if r <= TARGET) + ["none"]
        with open(os.path.join(f, "plan.json"), "w") as fh:
            json.dump(dict(organism=org, strings=len(strings), releases=rel), fh)
        out[org] = (len(strings), rel)
    return out


def load_table(label, organism, release):
    p = os.path.join(folder(label, organism), f"{release}.json.gz")
    if not os.path.exists(p):
        return None
    with gzip.open(p, "rt") as fh:
        return json.load(fh)


def run(label, organism, graph, shard=None):
    from idtrack import API
    f = folder(label, organism)
    with open(os.path.join(f, "plan.json")) as fh:
        pl = json.load(fh)
    with gzip.open(os.path.join(f, "strings.json.gz"), "rt") as fh:
        strings = json.load(fh)
    api = None
    for i, rel in enumerate(pl["releases"]):
        if shard and i % shard[1] != shard[0]:
            continue
        out = os.path.join(f, f"{rel}.json.gz")
        if os.path.exists(out):
            continue
        if api is None:
            api = API.load(graph)
        t0 = time.monotonic()
        table = {}
        for j in range(0, len(strings), CHUNK):  # in chunks: the results of a chunk are dropped once keyed
            part = strings[j:j + CHUNK]
            res = api.convert_many(part, from_release=None if rel == "none" else int(rel), to_release=TARGET)
            table.update((s, answer_key(r)) for s, r in zip(part, res))
        with gzip.open(out + f".{os.getpid()}.tmp", "wt") as fh:
            json.dump(table, fh)
        os.replace(out + f".{os.getpid()}.tmp", out)
        print(f"{organism} {rel}: {len(strings)} strings in {time.monotonic() - t0:.0f} s", flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=["plan", "run"])
    ap.add_argument("--label", default="idtrack-0.1.3")
    ap.add_argument("--organism")
    ap.add_argument("--graph")
    ap.add_argument("--shard", default=None)
    a = ap.parse_args(argv)
    if a.step == "plan":
        from idtrack_reproducibility.experiments.survey import analysis as AN
        # whole lists only (the dating's claim; a partial list or a list of other features would add millions of strings)
        keep = {d["list"] for d in AN.overlap_datings() if AN.whole(d) and not AN.grch37_frozen(d)}
        print({o: (n, len(r)) for o, (n, r) in plan(a.label, [d for d in AN.datings(a.label) if d["list"] in keep],
                                                     AN.content).items()})
    else:
        run(a.label, a.organism, a.graph, tuple(int(x) for x in a.shard.split("/")) if a.shard else None)
    return 0


if __name__ == "__main__":
    sys.exit(main())
