"""The rows only IDTrack answers and the rows only the coalesced route answers, by the biotype of the answered gene.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.legacy.biotype <label>

Reads `scores/<label>/legacy/graph_only.tsv` and `coalesced_only.tsv` (open half) and Ensembl 102's gene table; writes
`scores/<label>/legacy/graph_only_biotype.tsv`: per side and biotype of the answered gene (several genes: `several`),
the rows and their classes. A pseudogene's row may correlate with its parent gene's; this table says how many of the
graph's own answers are pseudogenes and how they are judged.
"""
import os
import sys

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C

TASK = "legacy"
RELEASE = 102


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        sys.exit(__doc__)
    label = argv[0]
    bt = dict(zip(*[C.ensembl_genes("homo_sapiens", RELEASE, primary=False)[c] for c in ("gene_id", "gene_biotype")]))
    rows = []
    for side, name, ans, cls in (("only_idtrack", "graph_only.tsv", "answer", "class"),
                                 ("only_coalesced", "coalesced_only.tsv", "answer_co", "class_co")):
        p = C.scores(label, TASK, name)
        d = C.read_tsv(p) if os.path.exists(p) and os.path.getsize(p) > 1 else pd.DataFrame(columns=[ans, cls])
        d["biotype"] = [bt.get(next(iter(C.split(a))), "unknown") if len(C.split(a)) == 1 else "several"
                        for a in d[ans]]
        for b, g in d.groupby("biotype"):
            r = dict(side=side, biotype=b, rows=len(g))
            r.update(g[cls].value_counts().to_dict())
            rows.append(r)
    out = pd.DataFrame(rows).fillna(0)
    C.write_tsv(out, C.scores(label, TASK, "graph_only_biotype.tsv"))
    print(out.to_string())


if __name__ == "__main__":
    main()
