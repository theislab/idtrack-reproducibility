"""Gene sets over versions: the sets of MSigDB 6.0 (2017) whose genes are the same in 2026.2, read today by each route.

Usage: python -m idtrack_reproducibility.experiments.knowledge.genesets --version <label>

A set "with only the names moved" has the same name in both versions and the same genes: its 6.0 NCBI ids carried to
today's HGNC genes (NCBI's gene_history, HGNC's NCBI column) equal its 2026.2 NCBI ids carried alike, every member
carried. For these sets the knowledge is held fixed, and what a route loses or adds is due to names alone. Per route,
the 6.0 symbols are read (each member's answer in `scores/<label>/lines.tsv.gz`, collection `msigdb_6.0`) and the set
of genes obtained is compared with the 2026.2 set: the set is `kept` (equal), loses members (an answer of none, a tie,
or a wrong gene), or `gains a wrong gene`. Every route is scored for each half of the fold (`fold.halves` over the
members, by their committee gene; column `members_half`: `open`, `sealed`, `both`): the members of the other half,
and the seen members, are removed from both sides first (a set with no member in the half is left out), so every
route of one half is compared on the same members. **A member undecided under any route is left out for every
route alike** (a route that answers Ensembl ids is `undecided` where the member's gene has no Ensembl id in the
committee's file of the target, `score.py`): it is removed from both sides of its set for every route, a set left
with no member is left out, and the removed members are counted in a column of their own (`members_undecided`; per
set, `undecided`), so that no route loses a member by the scoring rule rather than by its answer. `judged_units`
counts the distinct members of the half that are judged, `seen_left_out` the seen members left out.

Writes `scores/<label>/genesets.tsv` (per route and half: sets, kept, with a member lost, with a wrong gene, members
judged, members lost, members wrong, members undecided) and `scores/<label>/genesets_sets.tsv` (per set, route and
half); the sealed half and both of IDTrack's routes and of the composed `two_line`, and of every route compared with
them, lie in their sealed twins `genesets_sealed.tsv` and `genesets_sets_sealed.tsv` (`experiments/sealed_twin.py`).
"""
import argparse
import collections

import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as ST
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
    ap.add_argument("--version", required=True)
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
    sm, per_set = score_sets(fixed, outs, routes)
    S.write_halves(sm, P.scores(v, "genesets.tsv"), half="members_half")
    S.write_halves(per_set, P.scores(v, "genesets_sets.tsv"), half="members_half")
    print("sets in both versions:", sum(1 for s in old if s in new), "with only the names moved:", len(fixed))
    print(sm[sm.members_half == "open"].to_string())


def score_sets(fixed, outs, routes):
    """(summary per route and half, rows per set, route and half) of the sets with only the names moved; the halves
    by `fold.halves` over the distinct members (their committee genes). A member undecided under any route of
    `routes` is left out for every route (module docstring)."""
    units = sorted({h for m in fixed.values() for _, _, h in m})
    halves = [(h, set(rows), left) for h, rows, left in FO.halves(units, S.EXPERIMENT, str)]
    undecided = {(sym, e) for m in fixed.values() for sym, e, _ in m
                 if any(outs[r][(sym, f"NCBI:{e}")] == "undecided" for r in routes)}
    per_set, summary = [], []
    for half, in_half, left in halves:
        in_sets = {s: [x for x in m if x[2] in in_half] for s, m in fixed.items()}
        gone = {x[2] for m in in_sets.values() for x in m if x[:2] in undecided}
        judged = {x[2] for m in in_sets.values() for x in m if x[:2] not in undecided}
        for route in routes:
            tot = collections.Counter(dict.fromkeys(("sets", "kept", "with_member_lost", "with_wrong_gene", "members",
                                                     "members_not_right", "members_wrong"), 0))
            for s, m in in_sets.items():
                members = [x for x in m if x[:2] not in undecided]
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
                per_set.append(dict(set=s, route=route, members_half=half, members=len(truth), not_right=lost,
                                    wrong=wrong, kept=kept, undecided=len(m) - len(members)))
            summary.append(dict(route=route, members_half=half, judged_units=len(judged), seen_left_out=left, **tot,
                                members_undecided=len(gone)))
    sm = pd.DataFrame(summary)
    sm["kept_share"] = sm["kept"] / sm["sets"].where(sm["sets"] > 0)
    return sm, pd.DataFrame(per_set)


if __name__ == "__main__":
    main()
