"""The mutation tables' classes by what a row carries and by the study's year, on the open half, the sealed half and
both.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.mutations.breakdown <label>

Reads `scores/<label>/mutations/lines.tsv.gz` and the units; writes `scores/<label>/mutations/breakdown.tsv`: per route
and half (`fold.halves`: the sealed half without the units seen, with `judged_units` and `left_out_seen`), on the units
the truth decides, the classes by `carries` (`id`: the row carries an NCBI gene id; `symbol`: the table left the id out,
so every route reads the symbol) and by `year` (the study's year). The rows of IDTrack's readings and of the composed
routes (`common.sealed`) on the sealed half and on both lie in its sealed twin `breakdown_sealed.tsv`
(`common.write_halves`). The rows that carry no id are where IDTrack reads the symbol, so this table says how much of
each route's result rests on each kind. A unit (the pair symbol and gene id) holds a row in every study that reports it,
so the share right carries the 95 % interval of the bootstrap over the units (`unit_bootstrap`; 1,000 draws, seed
20261130, as in `score`), every row of a unit drawn with it.
"""
import sys

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import unit_bootstrap as UB
from idtrack_reproducibility.experiments.crossmodal import common as C

TASK = "mutations"
KEEP = ("right", "tie", "another", "none")
C_HALVES = FO.HALVES
DRAWS, SEED = 1000, 20261130  # the bootstrap's draws and seed, those of `score`


def breakdown(lines, units):
    """The rows of the table: per `by` (`carries`, `year`), its value, route and half."""
    lines = lines.join(units.set_index(["table", "row"])[["id", "year"]], on=["table", "row"])
    lines["carries"] = ["id" if x else "symbol" for x in lines["id"]]
    masks, left = C.half_masks(lines)
    keep = lines["class"].isin(KEEP).to_numpy()
    rows = []
    for by in ("carries", "year"):
        for (route, role, key), g in lines.groupby(["route", "role", by]):
            cell = np.zeros(len(lines), dtype=bool)
            cell[lines.index.get_indexer(g.index)] = True
            for half in C_HALVES:
                d = lines[cell & keep & masks[half]]
                c = d["class"].value_counts()
                n = len(d)
                lo, hi = UB.share_intervals(d["unit"].astype(str), {"right": d["class"] == "right"}, n=DRAWS,
                                            seed=SEED)["right"]
                rows.append(dict(by=by, value=key, route=route, role=role, half=half, units=n,
                                 **{k: int(c.get(k, 0)) for k in KEEP},
                                 another_near=int(d.loc[d["class"] == "another", "near_flag"].astype(int).sum()),
                                 right_share=c.get("right", 0) / n if n else np.nan, right_low=lo, right_high=hi,
                                 judged_units=int(d["unit"].nunique()),
                                 left_out_seen=0 if half == "open" else C.left_out(lines, cell, left)))
    return pd.DataFrame(rows)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        sys.exit(__doc__)
    label = argv[0]
    units = C.read_tsv(C.tables(TASK, "units.tsv.gz"))
    lines = C.read_tsv(C.scores(label, TASK, "lines.tsv.gz")).reset_index(drop=True)
    out = breakdown(lines, units)
    pub, _ = C.write_halves(out, C.scores(label, TASK, "breakdown.tsv"), C.sealed_mask(out, TASK),
                            organisms=[C.organisms_of(units)["all"]] * len(out))
    print(pub[(pub["by"] == "carries") & (pub["half"] == "open")].to_string(index=False))


if __name__ == "__main__":
    main()
