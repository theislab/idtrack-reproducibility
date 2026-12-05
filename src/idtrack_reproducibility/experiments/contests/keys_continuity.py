"""What a key is, read from the graph alone: per database of keys, how its accessions pass between genes, and two
properties of its rows. No truth is read; nothing is decided here.

    python -m idtrack_reproducibility.experiments.contests.keys_continuity --organism <organism> --graph <graph>
        --label <label> --idtrack-path <tree>

**Passes.** An accession of a database passes from gene stable id A to gene stable id B between two consecutive
releases r and r' of the graph where A holds it at r and not at r', and B holds it at r' and not at r (every such pair
of A and B is a pass). A pass is **joined by history** where Ensembl's gene history holds an event between a version of
A and a version of B (either direction, any release), and **joined by place** where B is a gene of r' at A's identical
place at r (A's versions listed at r, its place carried by Ensembl's mapping where the assemblies differ; the keys
statement's sister, `statements.Statements.place`). Counted twice: over the holders that hold the accession as their own
(`own`) and over every holder (`all`). Per database: the accessions, those that pass at least once, the share that
never pass, the passes, and those joined by history, by place, by either.

**Two properties, counted.** The share of the database's accessions held as their own by genes of more than one stable
id at one release (`own_shared_share`), and whether its accessions are their own labels. The graph keeps a row of a
label and its record only where the label is another node than the accession (a row whose label and accession are one
node names no record apart from its label and gives no row), so the second is read as its complement: the share of the
database's accessions that a row pairs with a label of another node (`another_label_share`); where it is near 0, the
accessions repeat their labels (or carry none).

Writes `<label>/keys/<organism>.tsv`. The checkout of `--idtrack-path` must be at the commit of the installed IDTrack,
whose version is the label (`idtrack_import.py`); what was imported is printed into the step's log.
"""
import argparse
import csv
import os
import time
from collections import Counter, defaultdict

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.contests import statements as S
from idtrack_reproducibility.idtrack_import import import_idtrack

COLUMNS = ("organism", "database", "holders", "accessions", "accessions_passing", "never_pass_share", "passes",
           "passes_joined_by_history", "passes_joined_by_place", "passes_joined", "joined_share",
           "own_shared_accessions", "own_shared_share", "accessions_with_another_label", "another_label_share")


def out_path(label, organism):
    return os.path.join(CFG.get().experiments, "contests", label, "keys", f"{organism}.tsv")


def steps(holders, releases):
    """[(r, r', the ids that left, the ids that came)] of one accession, where both are non-empty: every pair of one
    that left and one that came is a pass. `holders` is {stable id: release mask}, `releases` the graph's, sorted."""
    out = []
    if len(holders) < 2:
        return out
    for r, r2 in zip(releases, releases[1:]):
        left = [s for s, m in holders.items() if m >> r & 1 and not m >> r2 & 1]
        if not left:
            continue
        came = {s for s, m in holders.items() if m >> r2 & 1 and not m >> r & 1}
        if came:
            out.append((r, r2, left, came))
    return out


def shared_own(masks):
    """Whether two of the masks share a release (an accession held as their own by two stable ids at one release)."""
    seen = dup = 0
    for m in masks:
        dup |= seen & m
        seen |= m
    return dup != 0


class Joins:
    """Whether two stable ids are joined by Ensembl's history or by an identical place, cached."""

    def __init__(self, graph, st, versions_of):
        self.g, self.st, self.versions_of = graph, st, versions_of
        self._linked, self._place = {}, {}

    def linked(self, a):
        """The stable ids an event of Ensembl's gene history joins to a version of `a`."""
        if a not in self._linked:
            found = set()
            for v in self.versions_of.get(a, ()):
                for reverse in (False, True):
                    for e in self.g.gene_events(v, reverse):
                        found.add(S.stable(e.new))
                        found.add(S.stable(e.old))
            found.discard(a)
            self._linked[a] = found
        return self._linked[a]

    def placed(self, a, r, r2):
        """The genes of r2 at the identical place of `a` at r."""
        k = (a, r, r2)
        if k not in self._place:
            vs = self.st.listed(a, r)
            self._place[k] = set(self.st.place(vs, r, r2).genes) if vs else set()
        return self._place[k]


def run(organism, graph_file, label):
    import numpy as np
    from idtrack.graph.graph import TheGraph
    from idtrack.graph.store import _words_to_masks

    from idtrack_reproducibility.experiments.contests import reference as RF

    t0 = time.time()
    graph = TheGraph.load(graph_file)
    store = graph._frozen()
    st = S.Statements(graph)
    names = store.names
    kh, kl = store.key_holders, store.key_labels
    databases = kh.databases or kl.databases
    releases = sorted(graph.releases)
    versions_of = RF.stable_ids(graph)
    joins = Joins(graph, st, versions_of)
    print(f"{organism}: {len(kh)} holder rows, {len(kl)} label rows, loaded in {time.time() - t0:.0f} s", flush=True)

    stable_of = {int(n): S.stable(names[int(n)]) for n in np.unique(kh.gene)}
    all_masks = _words_to_masks(kh.masks)
    own_masks = _words_to_masks(kh.own)
    keys, dbs, genes = kh.key.tolist(), kh.db.tolist(), kh.gene.tolist()
    c = defaultdict(Counter)

    labelled = set(zip(kl.key.tolist(), kl.db.tolist()))

    def close(group, db, key):
        name = databases[db]
        c[(name, "all")]["accessions_with_another_label"] += int((key, db) in labelled)
        for kind in ("own", "all"):
            holders = {s: m for s, m in group[kind].items() if m}
            if not holders:
                continue
            k = c[(name, kind)]
            k["accessions"] += 1
            found = steps(holders, releases)
            if found:
                k["accessions_passing"] += 1
            for r, r2, left, came in found:
                for a in left:
                    h, p = joins.linked(a) & came, joins.placed(a, r, r2) & came
                    k["passes"] += len(came)
                    k["passes_joined_by_history"] += len(h)
                    k["passes_joined_by_place"] += len(p)
                    k["passes_joined"] += len(h | p)
        if shared_own([m for m in group["own"].values() if m]):
            c[(name, "own")]["own_shared_accessions"] += 1

    current, group = None, None
    for j in range(len(keys)):
        kd = (keys[j], dbs[j])
        if kd != current:
            if current is not None:
                close(group, current[1], current[0])
            current, group = kd, {"own": defaultdict(int), "all": defaultdict(int)}
        s = stable_of[genes[j]]
        group["all"][s] |= all_masks[j]
        group["own"][s] |= own_masks[j]
    if current is not None:
        close(group, current[1], current[0])
    print(f"passes counted in {time.time() - t0:.0f} s", flush=True)

    rows = []
    for name in sorted({n for n, _ in c}):
        own_acc = c[(name, "own")]["accessions"]
        shared = c[(name, "own")]["own_shared_accessions"]
        all_acc, other = c[(name, "all")]["accessions"], c[(name, "all")]["accessions_with_another_label"]
        for kind in ("own", "all"):
            k = c[(name, kind)]
            n, p = k["accessions"], k["passes"]
            rows.append(dict(
                organism=organism, database=name, holders=kind, accessions=n,
                accessions_passing=k["accessions_passing"],
                never_pass_share=round(1 - k["accessions_passing"] / n, 4) if n else "", passes=p,
                passes_joined_by_history=k["passes_joined_by_history"],
                passes_joined_by_place=k["passes_joined_by_place"], passes_joined=k["passes_joined"],
                joined_share=round(k["passes_joined"] / p, 4) if p else "", own_shared_accessions=shared,
                own_shared_share=round(shared / own_acc, 4) if own_acc else "", accessions_with_another_label=other,
                another_label_share=round(other / all_acc, 4) if all_acc else ""))
    path = out_path(label, organism)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".part", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)
    print(f"done in {time.time() - t0:.0f} s", flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--graph", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--idtrack-path", default="", help="a checkout of IDTrack put first on the import path (empty: "
                    "the installed one); it must be at the installed IDTrack's commit")
    a = ap.parse_args(argv)
    import_idtrack(a.idtrack_path, a.label)  # the IDTrack imported is printed into the step's log
    run(a.organism, a.graph, a.label)


if __name__ == "__main__":
    main()
