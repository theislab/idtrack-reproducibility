"""The truth and the routes without IDTrack, per row of every dataset (docs/experiments/integration.md, "The truth"
and "The routes").

Usage: python -m idtrack_reproducibility.experiments.integration.rows [--target <release>]

**The truth** of a row is its own gene id (without version) judged at the target release by Ensembl's record alone,
read from the release the dataset is dated to by overlap (`datasets`): the gene-level record walked
(`record.history.History.walk`: the id itself where it lives on), else the transcript- and translation-level record
(`record.history.TierTwo.successors`); a row whose id the dated release's table does not list is walked from the
nearest release that lists it. Classes: `one` (one gene; its tier `gene` or `subgene`), `several` (the record carries
the id to several genes: one rule for every route, the row has no single gene and is set apart), `none` (no gene at
the target), `no_id` (the row carries no Ensembl gene id).

**The routes** give each row a key; two rows of two datasets are joined when their keys are equal:

- `name`: the symbol as written, made unique within the dataset in file order as the common readers do (`NAME`,
  `NAME-1`, ...); a row without a symbol takes its id;
- `id`: the gene id without version;
- `hybrid`: the careful hybrid of existing routes (experiments `joins`, `recipe`; `recount`, `hybrid_hgnchelper`):
  the id where the target release lists it, else the symbol after HGNChelper's updater (the table of experiment
  `joins`, step `updaters`; a symbol it does not know stays as written) read in the target release's names (one gene;
  a name of several genes is `several`, of none is lost);
- `release_aware`: the list read with its own release's table (the dating by overlap), joined by gene id where the
  target lists the id, else the gene-level record walked (one gene; several or none lost): the release-aware
  baseline.

A key `-` is no key (the row is lost by the route); `several` a row the route answers with several genes (lost).
Writes `<experiments>/integration/derived/rows/<accession>.tsv.gz` (row, gene_id, symbol, molecules, release, truth
class, truth tier, truth gene, and one column per route).
"""
import argparse
import collections
import csv
import gzip
import json
import os

from idtrack_reproducibility.experiments.integration import deposits as DP
from idtrack_reproducibility.experiments.integration import layout as L
from idtrack_reproducibility.experiments.joins import updaters as UP
from idtrack_reproducibility.experiments.record import history as HI
from idtrack_reproducibility.target import TARGET

ROUTES = ("name", "id", "hybrid", "release_aware")
# The sources each route reads, in the order it tries them (`experiments/composed.py`): `name` and `id` the dataset's
# own columns, `release_aware` Ensembl's tables and record; `hybrid` (the id in the target's table, else HGNChelper's
# symbol) is composed. Every number of this experiment is of the open half, so no row of it is held out.
ROUTE_SOURCES = {"name": ("dataset",), "id": ("dataset",), "hybrid": ("ensembl", "hgnchelper"),
                 "release_aware": ("ensembl",)}


def one_of(genes):
    genes = set(genes)
    if not genes:
        return "-"
    return next(iter(genes)) if len(genes) == 1 else "several"


class Truth:
    def __init__(self, org, target):
        self.h = HI.History(org, target)
        self.t2 = HI.TierTwo(self.h)
        self.T = target
        self.names_T = collections.defaultdict(set)
        for gid, g in self.h.genes[target].items():
            if g.get("gene_name"):
                self.names_T[g["gene_name"]].add(gid)

    def from_release(self, gid, r):
        pr = self.h.tr.present.get(gid)
        if not pr:
            return None
        if r in pr:
            return r
        return min(pr, key=lambda x: (abs(x - r), -x))

    def judge(self, gid, r):
        """(class, tier, gene) of a gene id read at release r."""
        if not gid:
            return "no_id", "", ""
        a = self.from_release(gid, r)
        if a is None:
            return "none", "", ""
        g1 = self.h.walk(gid, a, [self.T]).get(self.T, set())
        if g1:
            return ("one", "gene", next(iter(g1))) if len(g1) == 1 else ("several", "gene", ";".join(sorted(g1)))
        g2 = self.t2.successors(gid, a, [self.T]).get(self.T, set())
        if g2:
            return ("one", "subgene", next(iter(g2))) if len(g2) == 1 else ("several", "subgene", ";".join(sorted(g2)))
        return "none", "", ""

    def release_aware(self, gid, r):
        if not gid:
            return "-"
        if gid in self.h.genes[self.T]:
            return gid
        a = self.from_release(gid, r)
        if a is None:
            return "-"
        return one_of(self.h.walk(gid, a, [self.T]).get(self.T, set()))

    def by_name(self, name):
        return one_of(self.names_T.get(name, ()))


def read_features(acc):
    with open(L.derived("datasets", acc, "features.tsv")) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--target", type=int, default=None)
    a = ap.parse_args(argv)
    design = L.design()
    org = design["frame"]["organism"]
    T = a.target or TARGET
    with open(L.derived("datasets", "datasets.tsv")) as fh:
        metas = list(csv.DictReader(fh, delimiter="\t"))
    tr = Truth(org, T)
    upd = (UP.load(org) or {}).get("hgnchelper", {})
    os.makedirs(L.derived("rows"), exist_ok=True)
    summary = {}
    for m in metas:
        acc, r = m["series"], int(m["release"])
        feats = read_features(acc)
        names = DP.make_unique([f["symbol"] or f["gene_id"] for f in feats])
        cls = collections.Counter()
        out = L.derived("rows", f"{acc}.tsv.gz")
        with gzip.open(out + ".tmp", "wt") as fh:
            cols = ["row", "gene_id", "symbol", "molecules", "release", "truth", "tier", "gene"] + list(ROUTES)
            fh.write("\t".join(cols) + "\n")
            for f, nm in zip(feats, names):
                gid = f["gene_id"].split(".")[0] if f["gene_id"].startswith("ENSG") else ""
                c, tier, g = tr.judge(gid, r)
                cls[c] += 1
                sym = f["symbol"]
                if gid and gid in tr.h.genes[T]:
                    hyb = gid
                else:
                    us = upd.get(sym) or ((sym,) if sym else ())
                    hyb = one_of(set().union(*(tr.names_T.get(u, set()) for u in us))) if us else "-"
                row = [f["row"], f["gene_id"], sym, f["molecules"], str(r), c, tier, g, nm, gid or "-", hyb,
                       tr.release_aware(gid, r)]
                fh.write("\t".join(row) + "\n")
        os.replace(out + ".tmp", out)
        summary[acc] = dict(release=r, rows=len(feats), truth=dict(cls))
        print(acc, r, dict(cls), flush=True)
    with open(L.derived("rows", "summary.json"), "w") as fh:
        json.dump(dict(target=T, datasets=summary), fh, indent=1)


if __name__ == "__main__":
    main()
