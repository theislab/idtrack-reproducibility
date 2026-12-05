"""The rows only IDTrack answers and the rows only the coalesced route answers, by the biotype of the answered gene.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.legacy.biotype <label>

Reads `scores/<label>/legacy/graph_only.tsv` and `coalesced_only.tsv` with their sealed twins (`graph_only_sealed.tsv`,
`coalesced_only_sealed.tsv`) and Ensembl 102's gene table; writes `scores/<label>/legacy/graph_only_biotype.tsv`: per
side, biotype of the answered gene (several genes: `several`) and half (`fold.halves`: the open half, the sealed half
without the units seen, both; with `judged_units` and `left_out_seen`), the rows and their classes. Every row is
defined by IDTrack's answer, so the rows of the sealed half and of both lie in its sealed twin
`graph_only_biotype_sealed.tsv` (`common.write_halves`). The open half's rows are the biotypes of the open half's rows
of the side (the sealed half and both, every biotype of the side), and the classes are the columns of `CLASSES`, in
its order and as integers, so that no biotype or class only the sealed half holds shows in the published file. A
pseudogene's row may correlate with its parent gene's; this table says how many of the graph's own answers are
pseudogenes and how they are judged.
"""
import os
import sys

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.crossmodal import common as C

TASK = "legacy"
RELEASE = 102
ORG = "homo_sapiens"
CLASSES = C.CLASSES + ("undecided",)
"""The classes of a row of either side (`common.CLASSES`, and `undecided` where the truth decides nothing): the
table's class columns, in this order."""


def read_side(label, name):
    """A side's lines: the published file and its sealed twin together."""
    frames = []
    for p in (C.scores(label, TASK, name), C.sealed_twin(C.scores(label, TASK, name))):
        if os.path.exists(p) and os.path.getsize(p) > 1:
            frames.append(C.read_tsv(p))
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def by_biotype(sides, bt):
    """The rows of the table from {side: (its lines, the answer's column, the class's column)}."""
    rows = []
    for side, (d, ans, cls) in sides.items():
        if d.empty:
            continue
        d = d.reset_index(drop=True)
        d["biotype"] = [bt.get(next(iter(C.split(a))), "unknown") if len(C.split(a)) == 1 else "several"
                        for a in d[ans]]
        unknown = sorted(set(d[cls]) - set(CLASSES))
        if unknown:
            raise ValueError(f"classes outside the table's columns: {unknown}")
        masks, left = C.half_masks(d)
        opened = set(d.loc[masks["open"], "biotype"])
        for b in sorted(set(d["biotype"])):
            cell = (d["biotype"] == b).to_numpy()
            for half in FO.HALVES:
                if half == "open" and b not in opened:
                    continue  # the open half's grid: its own rows' biotypes
                g = d[cell & masks[half]]
                counts = g[cls].value_counts()
                r = dict(side=side, biotype=b, half=half, rows=len(g), **{c: int(counts.get(c, 0)) for c in CLASSES})
                r.update(judged_units=int(g["unit"].nunique()),
                         left_out_seen=0 if half == "open" else C.left_out(d, cell, left))
                rows.append(r)
    return pd.DataFrame(rows, columns=["side", "biotype", "half", "rows", *CLASSES, "judged_units", "left_out_seen"])


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        sys.exit(__doc__)
    label = argv[0]
    bt = dict(zip(*[C.ensembl_genes(ORG, RELEASE, primary=False)[c] for c in ("gene_id", "gene_biotype")]))
    out = by_biotype({"only_idtrack": (read_side(label, "graph_only.tsv"), "answer", "class"),
                      "only_coalesced": (read_side(label, "coalesced_only.tsv"), "answer_co", "class_co")}, bt)
    pub, _ = C.write_halves(out, C.scores(label, TASK, "graph_only_biotype.tsv"), np.ones(len(out), dtype=bool),
                            organisms=[ORG] * len(out))
    print(pub.to_string())


if __name__ == "__main__":
    main()
