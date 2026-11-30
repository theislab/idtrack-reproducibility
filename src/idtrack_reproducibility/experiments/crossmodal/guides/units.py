"""The units of the task `guides` and their truth by the guides' own sequences.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.guides.units

A unit is a library's gene label (`libraries.read`: the gene id where the library carries one, else the symbol). The
truth (`arrays.labels.truth_from_groups`): the gene holding at least half of the label's guides on the primary
assembly, hits on either strand (`seqmatch.genes_of_groups`, not oriented: a guide cuts either strand); one gene
decides; several or none are undecided (`truth_class`). Writes `tables/guides/units.tsv.gz` (`common.UNIT_COLUMNS`
and `truth_class`, `guides`, `library_date`, `gene_biotype`, `refseq`) and `tables/guides/kinds.tsv`.
"""
import collections

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.arrays import labels as L
from idtrack_reproducibility.experiments.crossmodal.arrays import seqmatch as M
from idtrack_reproducibility.experiments.crossmodal.guides import libraries as LB

TASK = "guides"


def main():
    units, kinds = [], []
    cache = {}
    for lib, organism in LB.ORGANISM.items():
        if organism not in cache:
            g = C.ensembl_genes(organism, C.TARGET)
            cache[organism] = (C.Ncbi(organism), L.near_table(organism), dict(zip(g["gene_id"], g["gene_biotype"])))
        ncbi, near, biotype = cache[organism]
        g = C.read_tsv(C.tables(TASK, f"guides_{lib}.tsv.gz"))
        hits = C.read_tsv(C.tables(TASK, f"hits_{lib}.tsv.gz"))
        hits["primary"] = hits["primary"] == "True"
        size = g.groupby("label").size().to_dict()
        genes_of, _ = M.genes_of_groups(hits, dict(zip(g["guide"], g["label"])), size, share=0.5, oriented=False)
        first = g.drop_duplicates("label")
        truth = L.truth_from_groups(first["label"], genes_of)
        rows = []
        for lab, sym, gid, rs in zip(first["label"], first["symbol"], first["gene_id"], first["refseq"]):
            t, st, cls = truth[lab]
            tg = next(iter(t)) if t else ""
            idv = gid if gid else sym
            rows.append(dict(task=TASK, table=lib, row=lab, unit=idv, fold=C.fold_of(idv), cluster=lib,
                             organism=organism, target_release=str(C.TARGET), id=gid,
                             id_db="ncbi_gene" if gid else "", id_kind=C.kind(gid) if gid else "",
                             id_status=ncbi.follow(gid)[1] if gid else "", name=sym, truth=C.join(t),
                             truth_status=st, truth_by="sequence", near=C.join(near.get(tg, ())) if tg else "",
                             truth_class=cls, guides=size[lab], library_date=LB.DATES[lib],
                             gene_biotype=biotype.get(tg, ""), refseq=rs))
        u = pd.DataFrame(rows)
        units.append(u)
        kinds += [dict(task=TASK, table=lib, what="truth", value=k, count=v)
                  for k, v in collections.Counter(u["truth_class"]).items()]
        kinds += [dict(task=TASK, table=lib, what="label_kind", value=k, count=v)
                  for k, v in collections.Counter(C.kind(x) for x in u["row"]).items()]
        print(lib, len(u), "labels", dict(collections.Counter(u["truth_class"])))
    C.write_tsv(pd.concat(units, ignore_index=True), C.tables(TASK, "units.tsv.gz"), C.UNIT_COLUMNS)
    C.write_tsv(pd.DataFrame(kinds), C.tables(TASK, "kinds.tsv"))


if __name__ == "__main__":
    main()
