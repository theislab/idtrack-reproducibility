"""The mutation tables' classes on the open half, by what a row carries and by the study's year.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.mutations.breakdown <label>

Reads `scores/<label>/mutations/lines.tsv.gz` and the units; writes `scores/<label>/mutations/breakdown.tsv`: per
route, on the open units the truth decides, the classes by `carries` (`id`: the row carries an NCBI gene id; `symbol`:
the table left the id out, so every route reads the symbol) and by `year` (the study's year). The rows that carry no
id are where IDTrack reads the symbol, so this table says how much of each route's result rests on each kind.
"""
import sys

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C

TASK = "mutations"
KEEP = ("right", "tie", "another", "none")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        sys.exit(__doc__)
    label = argv[0]
    units = C.read_tsv(C.tables(TASK, "units.tsv.gz"))
    lines = C.read_tsv(C.scores(label, TASK, "lines.tsv.gz"))
    lines = lines[(lines["fold"] == "open") & lines["class"].isin(KEEP)]
    u = units.set_index(["table", "row"])[["id", "year"]]
    lines = lines.join(u, on=["table", "row"])
    lines["carries"] = ["id" if x else "symbol" for x in lines["id"]]
    rows = []
    for by in ("carries", "year"):
        for (route, key), g in lines.groupby(["route", by]):
            c = g["class"].value_counts()
            n = len(g)
            lo, hi = C.wilson(int(c.get("right", 0)), n)
            rows.append(dict(by=by, value=key, route=route, units=n, **{k: int(c.get(k, 0)) for k in KEEP},
                             another_near=int(g.loc[g["class"] == "another", "near_flag"].astype(int).sum()),
                             right_share=c.get("right", 0) / n, right_low=lo, right_high=hi))
    out = pd.DataFrame(rows)
    C.write_tsv(out, C.scores(label, TASK, "breakdown.tsv"))
    print(out[out["by"] == "carries"].to_string(index=False))


if __name__ == "__main__":
    main()
