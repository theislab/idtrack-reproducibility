"""Step `counts`: where each statement can speak and how large each contest is, with no truth and no answer of IDTrack
(both halves of the fold are counted; docs/experiments/contests.md, "The counts").

    python -m idtrack_reproducibility.experiments.contests.counts --label <label> --organism <o> [--organism ...]

Reads the reference's tables (`<experiments>/contests/<label>/reference/`) and writes `<experiments>/contests/<label>/
counts/`:

- `speaks.tsv` (C1): per organism and relation of assemblies (the assembly serving the id's last release against the
  one serving the target), the retired ids, and for each statement the ids it speaks for (names a gene) and names one
  gene; beside them the graph layer's own census of where each can speak (an upper bound: an event that leaves the id
  counts there even where the walk reaches no gene of the target);
- `patterns.tsv` (C1): the same ids by the pattern of the four statements, each silent (`0`) or speaking (`1`), with
  the census's count of the pattern;
- `sizes.tsv` (C2): per contest, class, organism, set of units and relation, the units of the class;
- `listed.tsv` (C2, C3): per organism and release read, the ids it lists read to the snapshot: the record-against-
  content classes, and the living, unchanged ids a lower statement would mark contested, by statement;
- `forks.tsv` (C5): per organism, level (gene, transcript, translation) and relation of the step, the events' groups
  of one old stable id at one release step: how many, how many name more than one new id, the largest.
"""
import argparse
import csv
import json
import os
from collections import Counter, defaultdict

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.contests import contest as CT

STATEMENTS = ("record", "content", "place", "keys")


def _read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run(label, organisms):
    base = os.path.join(CFG.get().experiments, "contests", label)
    ref = os.path.join(base, "reference")
    speaks, patterns, sizes, listed, forks = [], [], [], [], []
    for org in organisms:
        units = CT.read_reference(os.path.join(ref, f"{org}.tsv.gz"))
        with open(os.path.join(ref, f"{org}_census.json")) as f:
            census = json.load(f)["census"]["relations"]
        by_rel = defaultdict(Counter)
        pat = defaultdict(Counter)
        for u in units:
            if u["set"] != "retired":
                continue
            c = by_rel[u["relation"]]
            c["retired"] += 1
            bits = "".join("1" if u[k] else "0" for k in STATEMENTS)
            pat[u["relation"]][bits] += 1
            for k in STATEMENTS:
                if u[k]:
                    c[f"{k}_speaks"] += 1
                if len(u[k]) == 1:
                    c[f"{k}_one_gene"] += 1
            if not any(u[k] for k in STATEMENTS):
                c["none_speaks"] += 1
            if not u["place_compared"] == "1":
                c["place_not_comparable"] += 1
        for rel in sorted(set(by_rel) | set(census)):
            c = by_rel.get(rel, Counter())
            cen = census.get(rel, {"ids": 0, "patterns": {}})
            row = dict(organism=org, relation=rel, retired=c["retired"], census_retired=cen["ids"])
            for i, k in enumerate(STATEMENTS):
                row[f"{k}_speaks"] = c[f"{k}_speaks"]
                row[f"{k}_one_gene"] = c[f"{k}_one_gene"]
                row[f"{k}_share"] = round(c[f"{k}_speaks"] / c["retired"], 4) if c["retired"] else ""
                row[f"census_{k}"] = sum(n for p, n in cen["patterns"].items() if p[i] == "1")
            row["none_speaks"] = c["none_speaks"]
            row["place_not_comparable"] = c["place_not_comparable"]
            speaks.append(row)
            for p in sorted(set(pat.get(rel, {})) | set(cen["patterns"])):
                patterns.append(dict(organism=org, relation=rel, pattern=p, retired=pat.get(rel, Counter())[p],
                                     census=cen["patterns"].get(p, 0)))
        for spec in CT.CONTESTS:
            c = Counter()
            for u in units:
                found = spec.cls(u)
                for x in (found if isinstance(found, list) else [found] if found else []):
                    c[(x[0], u["set"], u["relation"])] += 1
            for (cls, kind, rel), n in sorted(c.items()):
                sizes.append(dict(contest=spec.name, cls=cls, organism=org, set=kind, relation=rel, units=n))
        listed += _read(os.path.join(ref, f"{org}_listed.tsv"))
        f = Counter()
        big = defaultdict(int)
        for r in _read(os.path.join(ref, f"{org}_forks.tsv")):
            k = (r["level"], r["relation"])
            n, size = int(r["forks"]), int(r["size"])
            f[(k, "groups")] += n
            if size > 1:
                f[(k, "forks")] += n
                f[(k, "new_ids_in_forks")] += n * size
            big[k] = max(big[k], size)
        for level in ("gene", "transcript", "translation"):
            for rel in ("same", "chain", "none"):
                k = (level, rel)
                forks.append(dict(organism=org, level=level, relation=rel, groups=f[(k, "groups")],
                                  forks=f[(k, "forks")], new_ids_in_forks=f[(k, "new_ids_in_forks")],
                                  largest=big.get(k, 0)))
    out = os.path.join(base, "counts")
    for name, rows in (("speaks", speaks), ("patterns", patterns), ("sizes", sizes), ("listed", listed),
                       ("forks", forks)):
        CT.write_tsv(os.path.join(out, f"{name}.tsv"), rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--label", required=True)
    ap.add_argument("--organism", action="append", required=True)
    a = ap.parse_args(argv)
    run(a.label, a.organism)


if __name__ == "__main__":
    main()
