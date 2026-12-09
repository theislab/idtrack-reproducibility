"""The links of the task `network` kept by each route (a table of the task's own, for one version of IDTrack).

    python -m idtrack_reproducibility.experiments.crossmodal.network.edges <label> [--score 700]

A link of the table's links file with a combined score at or above the threshold, each undirected link once, is kept
by a route when the route answers both its proteins (`scores/<label>/network/lines.tsv.gz`, the answers as scored); a
link with a protein the route leaves unanswered is `lost`, whatever that protein's truth (a protein whose sequence no
translation holds is undecided, and its link is lost all the same where it is unanswered). A kept link is kept on the
right gene (`kept_right`) when both answers are right by the truth, `undecided` when either protein's truth does not
decide, `another` otherwise (an answer on another gene, a tie, or an answer where the truth names no gene).

**The share kept on the right gene** (`kept_right_share`) is `kept_right` over the half's links (`links`). A link is a
pair of the fold's units, and one protein's unit stands in many links, so the units judged (`judged_units`) are the
distinct protein units of the half's links, the links a count beside them, and the interval (`kept_right_low`,
`kept_right_high`) is a bootstrap over those units (`kept_right_intervals`): `DRAWS` resamples of the units drawn
with replacement (`unit_bootstrap.weights`, seed `SEED`, the same draws for every route of a table and half), in each
of which a link counts as often as both its proteins are drawn (the product of its two units' draws), the share the
links so counted kept on the right gene over the links so counted; the 2.5th and 97.5th percentiles of the resampled
shares (`unit_bootstrap.ends`).

A link is a pair of units: it is of the open half when both its proteins are open, of the sealed half when either is
sealed (`fold.halves`; a link with a protein seen before the freeze is left out of the sealed half and both, and counted
in `left_out_seen`; a link with a protein the table's units do not hold is of no half). Every route is counted on the
open half, the sealed half and both (`half`), with the links judged (`judged_units`). Writes
`scores/<label>/network/edges.tsv`, and the rows of IDTrack's readings and of the composed routes (`common.sealed`) on
the sealed half and on both into its sealed twin `edges_sealed.tsv` (`common.write_halves`).
"""
import argparse

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import unit_bootstrap as UB
from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.network import fetch as F

TASK = "network"
SEED = 20261130
DRAWS = 1000
BLOCK = 10
"""Resamples weighed at once (memory: `BLOCK` times the links, four bytes each)."""


def link_unit(u1, u2, gone):
    """The unit that stands for a link of two proteins' units in `fold.halves`: a unit seen before the freeze where
    the link names one (`gone`), so that the link is left out by it; else a unit sealed as the fold was drawn where
    the link names one (`fold.drawn`), so that a link is sealed when either unit is; else the first. Always one of
    the two units, never a string made of both."""
    for u in (u1, u2):
        if u in gone:
            return u
    return u2 if FO.drawn(u1) == "open" and FO.drawn(u2) == "sealed" else u1


def link_halves(links, fold_of, unit_of):
    """[(half, its links, the units seen it leaves out)] of `fold.HALVES` (`fold.halves`): a link (two proteins) is
    open when both are open, sealed when either is sealed; a link that names a seen unit is left out by that unit. A
    link's unit in the fold is one of its proteins' units (`link_unit`)."""
    gone = FO.seen(C.NAME)
    halves = ("open", "sealed")
    known = [lk for lk in links if fold_of.get(lk[0]) in halves and fold_of.get(lk[1]) in halves]

    def unit(lk):
        return link_unit(unit_of[lk[0]], unit_of[lk[1]], gone)

    def half(lk):
        return "open" if fold_of[lk[0]] == "open" and fold_of[lk[1]] == "open" else "sealed"

    return FO.halves(known, C.NAME, unit, half)


def count(links, cls, answered):
    """({route: its counts}, {route: whether each link is kept on the right gene, in the order of `links`}) over one
    half's links: `cls` gives each route's class of a protein, `answered` whether the route answers it (a protein
    absent from either is unanswered)."""
    out, flags = {}, {}
    for r, c in cls.items():
        a = answered.get(r, {})
        x = dict(links=0, kept=0, kept_right=0, another=0, undecided=0, lost=0)
        f = np.zeros(len(links), dtype=bool)
        for i, (p1, p2) in enumerate(links):
            x["links"] += 1
            if not (a.get(p1, False) and a.get(p2, False)):
                x["lost"] += 1
                continue
            c1, c2 = c.get(p1, "undecided"), c.get(p2, "undecided")
            x["kept"] += 1
            if c1 == "right" and c2 == "right":
                x["kept_right"] += 1
                f[i] = True
            elif "undecided" in (c1, c2):
                x["undecided"] += 1
            else:
                x["another"] += 1
        out[r], flags[r] = x, f
    return out, flags


def kept_right_intervals(links, unit_of, flags):
    """({route: (low, high) of its share of `links` kept on the right gene}, the distinct protein units of the links):
    the bootstrap over the proteins' units of the module's docstring; `flags[route]` marks the links the route keeps
    on the right gene. A share with no resample that draws a link has no interval (NaN)."""
    units, at = np.unique(np.array([unit_of[p] for lk in links for p in lk], dtype=object).astype(str),
                          return_inverse=True)
    nan = (float("nan"), float("nan"))
    if not len(links) or not flags:
        return {r: nan for r in flags}, len(units)
    a, b = at[0::2], at[1::2]
    routes = list(flags)
    kept = np.column_stack([flags[r] for r in routes]).astype(np.float32)
    shares = []
    for w in UB.weights(len(units), SEED, DRAWS, BLOCK):
        w = w.astype(np.float32)
        lw = w[:, a] * w[:, b]  # each link as often as both its proteins are drawn
        den = lw.sum(axis=1, dtype=np.float64)
        with np.errstate(invalid="ignore", divide="ignore"):
            shares.append(np.where(den[:, None] > 0, (lw @ kept) / den[:, None], np.nan))
    shares = np.concatenate(shares)
    out = {}
    for j, r in enumerate(routes):
        lo, hi = UB.ends(shares[:, j])
        out[r] = nan if lo is None else (lo, hi)
    return out, len(units)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("label")
    ap.add_argument("--score", type=int, default=700)
    a = ap.parse_args(argv)
    lines = C.read_tsv(C.scores(a.label, TASK, "lines.tsv.gz"))
    tabs = C.read_tsv(C.tables(TASK, "tables.tsv"))
    out = []
    for v, org in zip(tabs["version"], tabs["organism"]):
        table = f"v{v}:{org}"
        ln = lines[lines["table"] == table]
        first = ln.drop_duplicates("row")
        fold_of, unit_of = dict(zip(first["row"], first["fold"])), dict(zip(first["row"], first["unit"]))
        cls = {r: dict(zip(d["row"], d["class"])) for r, d in ln.groupby("route")}
        answered = {r: dict(zip(d["row"], d["answer"] != "")) for r, d in ln.groupby("route")}
        roles = dict(zip(ln["route"], ln["role"]))
        links = []
        with C.open_text(C.raw(TASK, F.path(v, org, "links"))) as fh:
            next(fh)
            for line in fh:
                p1, p2, s = line.split()
                if p1 >= p2 or int(s) < a.score:
                    continue
                links.append((p1.split(".", 1)[1], p2.split(".", 1)[1]))
        for half, hl, left in link_halves(links, fold_of, unit_of):
            counts, flags = count(hl, cls, answered)
            ci, judged = kept_right_intervals(hl, unit_of, flags)
            for r, x in counts.items():
                if x["links"]:
                    lo, hi = ci[r]
                    out.append(dict(table=table, version=v, organism=org, route=r, role=roles[r], half=half, **x,
                                    kept_right_share=x["kept_right"] / x["links"], kept_right_low=lo,
                                    kept_right_high=hi, judged_units=judged, left_out_seen=left))
        print(table, flush=True)
    df = pd.DataFrame(out)
    C.write_halves(df, C.scores(a.label, TASK, "edges.tsv"),
                   C.sealed_mask(df, TASK),
                   organisms=list(df["organism"]) if len(df) else None)


if __name__ == "__main__":
    main()
