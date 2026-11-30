"""Where the two annotators' tables between NCBI gene ids and Ensembl genes differ, which is right by place.

For every current NCBI GeneID of the organism (``gene_info``): the Ensembl genes NCBI pairs it with (``gene2ensembl``)
and the Ensembl genes Ensembl's table of the last release pairs it with (BioMart, ``entrez.tsv``), set against the
genes at its place (``place``'s rule, primary assembly only). Classes: the same genes in both tables; only one
table pairs it; both pair it, with different genes; neither. Where the tables differ, which agrees with place. No
answer of IDTrack is used (both halves of the fold). NCBI's annotation must be on the assembly Ensembl uses: for an
organism whose NCBI annotation is on another assembly (rhesus macaque: NCBI on T2T-MMU8v2.0, Ensembl 115 on Mmul_10)
place cannot judge without a lift between them, and the step says so.

    python -m idtrack_reproducibility.experiments.connected.annotators <organism>
"""
import bisect
import os
import sys
import tomllib

import pandas as pd

from idtrack_reproducibility.experiments.connected import common as C
from idtrack_reproducibility.experiments.connected.place import spans
from idtrack_reproducibility.experiments.connected.score import biomart_table
from idtrack_reproducibility.experiments.connected.sequence import HERE
from idtrack_reproducibility.experiments.connected.truth import read_gene2ensembl, read_gene_info


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    organism = argv[0]
    with open(os.path.join(HERE, "thresholds.toml"), "rb") as fh:
        share = tomllib.load(fh)["place"]["min_overlap_of_shorter"]
    current = read_gene_info(organism)
    ncbi = read_gene2ensembl(organism)
    ens = biomart_table(organism, "ncbi_gene")
    sp = spans(organism, set(current))
    genes = C.read_tsv(C.truth_file(organism, "gtf", f"genes_{C.LAST_RELEASE}.tsv.gz"))
    region = dict(zip(genes.gene_id, genes.region))
    prim = genes[genes.region == "primary"]
    by = {}
    for (ch, st), part in prim.groupby(["seqname", "strand"]):
        part = part.assign(s=part.start.astype(int), e=part.end.astype(int)).sort_values("s")
        by[(ch, st)] = (part.s.tolist(), part.e.tolist(), part.gene_id.tolist())
    longest = max(int(e) - int(s) for s, e in zip(prim.start, prim.end))
    rows = []
    for gid, gtype in current.items():
        a = {g for g in ncbi.get(gid, set()) if region.get(g) == "primary"}
        b = {g for g in ens.get(gid, set()) if region.get(g) == "primary"}
        hits = set()
        span = sp.get(gid)
        if span:
            ch, s, e, st = span
            ss, ee, ids = by.get((ch, st), ([], [], []))
            i = bisect.bisect_left(ss, s - longest)
            while i < len(ss) and ss[i] <= e:
                ov = min(e, ee[i]) - max(s, ss[i]) + 1
                if ov > 0 and ov >= share * min(e - s + 1, ee[i] - ss[i] + 1):
                    hits.add(ids[i])
                i += 1
        if not a and not b:
            cls = "neither"
        elif a == b:
            cls = "same"
        elif a and not b:
            cls = "ncbi_only"
        elif b and not a:
            cls = "ensembl_only"
        else:
            cls = "different"
        rows.append(dict(geneid=gid, gene_type=gtype, ncbi_genes=C.join_set(a), ensembl_genes=C.join_set(b),
                         place_genes=C.join_set(hits), has_span=bool(span), tables=cls,
                         ncbi_at_place=bool(a & hits), ensembl_at_place=bool(b & hits)))
    df = pd.DataFrame(rows)
    C.write_tsv(df, os.path.join(C.derived_dir("annotators"), f"{organism}.tsv.gz"))
    pd.set_option("display.width", 200)
    print(organism, "current GeneIDs", len(df), "with a span on the reference assembly", int(df.has_span.sum()))
    print(df.groupby("tables").size().to_string())
    d = df[df.has_span & df.tables.isin(["different", "ncbi_only", "ensembl_only"])]
    print(d.groupby(["tables", "ncbi_at_place", "ensembl_at_place"]).size().to_string())


if __name__ == "__main__":
    main()
