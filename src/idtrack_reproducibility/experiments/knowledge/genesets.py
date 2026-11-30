"""Gene sets over versions: the sets of MSigDB 6.0 (2017) whose genes are the same in 2026.2, read today by each route.

Usage: python -m idtrack_reproducibility.experiments.knowledge.genesets [--version 0.1.3]

A set "with only the names moved" has the same name in both versions and the same genes: its 6.0 NCBI ids carried to
today's HGNC genes (NCBI's gene_history, HGNC's NCBI column) equal its 2026.2 NCBI ids carried alike, every member
carried. For these sets the knowledge is held fixed, and what a route loses or adds is due to names alone. Per route,
the 6.0 symbols are read (each member's answer in `scores/<version>/lines.tsv.gz`, collection `msigdb_6.0`) and the set
of genes obtained is compared with the 2026.2 set: the set is `kept` (equal), loses members (an answer of none, a tie,
or a wrong gene), or `gains a wrong gene`. IDTrack's routes on the open half of the fold: members of the sealed half
are removed from both sides first (a set with no open member is left out); every route is also scored so, on the
open members, for a paired comparison.

Writes `scores/<version>/genesets.tsv` (per route: sets, kept, with a member lost, with a wrong gene, members lost,
members wrong) and `scores/<version>/genesets_sets.tsv` (per set and route).
"""
import argparse
import collections

import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.knowledge import paths as P
from idtrack_reproducibility.experiments.knowledge import score as S
from idtrack_reproducibility.experiments.knowledge import tables as T


def carried(version, hg, nc):
    pairs, _ = T.msigdb_pairs(version)
    sets = collections.defaultdict(list)
    for s, sym, e in pairs:
        g, _ = nc.carry(e)
        sets[s].append((sym, e, hg.by_entrez.get(g) if g else None))
    return sets


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default="0.1.3")
    v = ap.parse_args(argv).version
    hg, nc = N.Hgnc(), N.Ncbi()
    old, new = carried("6.0", hg, nc), carried("2026.2.Hs", hg, nc)
    fixed = {}
    for s, m in old.items():
        if s in new and all(h for _, _, h in m) and all(h for _, _, h in new[s]):
            if {h for _, _, h in m} == {h for _, _, h in new[s]}:
                fixed[s] = m
    ln = pd.read_csv(P.scores(v, "lines.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
    ln = ln[ln["collection"] == "msigdb_6.0"]
    routes = [r for r in S.ROUTES if r != "committee"]
    outs = {r: dict(zip(zip(ln["symbol"], ln["second"]), ln[f"{r}_out"])) for r in routes}
    per_set, summary = [], []
    for route, half in [(r, "both") for r in routes if r not in S.IDTRACK] + [(r, "open") for r in routes]:
        tot = collections.Counter()
        for s, m in fixed.items():
            members = [(sym, e, h) for sym, e, h in m]
            if half == "open":
                members = [x for x in members if FO.fold(x[2]) == "open"]
                if not members:
                    continue
            truth = {h for _, _, h in members}
            got, lost, wrong = set(), 0, 0
            for sym, e, h in members:
                o = outs[route][(sym, f"NCBI:{e}")]
                if o == "right":
                    got.add(h)
                else:
                    lost += 1
                    wrong += int(o == "wrong")
            kept = int(lost == 0)
            tot["sets"] += 1
            tot["kept"] += kept
            tot["with_member_lost"] += int(lost > 0)
            tot["with_wrong_gene"] += int(wrong > 0)
            tot["members"] += len(truth)
            tot["members_not_right"] += lost
            tot["members_wrong"] += wrong
            per_set.append(dict(set=s, route=route, members_half=half, members=len(truth), not_right=lost, wrong=wrong, kept=kept))
        summary.append(dict(route=route, members_half=half, **tot))
    sm = pd.DataFrame(summary)
    sm["kept_share"] = sm["kept"] / sm["sets"]
    sm.to_csv(P.scores(v, "genesets.tsv"), sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(per_set).to_csv(P.scores(v, "genesets_sets.tsv"), sep="\t", index=False)
    print("sets in both versions:", sum(1 for s in old if s in new), "with only the names moved:", len(fixed))
    print(sm.to_string())


if __name__ == "__main__":
    main()
