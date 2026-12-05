"""The negative controls: where one release's table is complete, IDTrack must answer what the table answers.

The control's truth is Ensembl's own table of the last release (BioMart, the target release, in the truth folder):
every identifier of a database studied that the table pairs with a gene, and its genes. IDTrack reads each at that
release (``from_release`` the target, ``from_database`` the database's name there; ``answers --controls``) and its best
genes are compared with the table's:

- ``identical``: the same genes;
- ``table_genes_on_alternative_loci``: IDTrack's genes are the table's genes of the primary assembly and the others
  of the table are on patches or haplotypes, which IDTrack sets aside by its documented rule (``alternative_locus_genes``);
- ``one_of_several``: the table pairs the identifier with several genes and IDTrack answers a part of them;
- ``tie_beyond_table``: IDTrack answers the table's genes and others;
- ``other_gene``: IDTrack answers genes the table does not pair it with, and not all of the table's;
- ``unanswered``: IDTrack answers no gene; ``not_in_graph``: the graph does not hold the identifier at all.

Every difference is listed (``derived/controls/<version>/differences_<organism>.tsv.gz``) and counted on the open half
(IDTrack's answers are read on the open half only: ``derived/controls/<version>/counts_<organism>.tsv``).

    python -m idtrack_reproducibility.experiments.connected.controls <organism> <idtrack version>
"""
import os
import sys

import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.connected import common as C
from idtrack_reproducibility.experiments.connected.score import biomart_table


def compare(table_genes, best, alt):
    t, b, a = C.split_set(table_genes), C.split_set(best), C.split_set(alt)
    if b == t:
        return "identical"
    if not b:
        return "unanswered"
    if b < t and (t - b) <= a:
        return "table_genes_on_alternative_loci"
    if b < t:
        return "one_of_several"
    if t < b:
        return "tie_beyond_table"
    return "other_gene"


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    organism, version = argv[0], argv[1]
    ans = C.read_tsv(os.path.join(C.derived_dir("answers"), version, f"controls_{organism}.tsv.gz"))
    rows = []
    for fam in C.FAMILIES:
        table = biomart_table(organism, fam)
        part = ans[ans.family == fam]
        for mode in ("inferred", "recorded"):
            a = part[part["mode"] == mode]
            # the graph writes RefSeq accessions with their version and UniProt's without; the table without
            by_id = {}
            for r in a.itertuples():
                by_id.setdefault(r.identifier.split(".")[0], r)
            for ident, genes in table.items():
                r = by_id.get(ident)
                if r is None:
                    cl, best, alt, status = "not_in_graph", "", "", ""
                else:
                    best, alt, status = r.best_genes, r.alternative_locus_genes, r.status
                    cl = compare(C.join_set(genes), best, alt)
                rows.append(dict(organism=organism, family=fam, identifier=ident, mode=mode,
                                 table_genes=C.join_set(genes), idtrack_best=best, idtrack_alt_locus=alt,
                                 idtrack_status=status, control_class=cl, fold=FO.fold(ident)))
    df = pd.DataFrame(rows)
    out = os.path.join(C.derived_dir("controls"), version)
    os.makedirs(out, exist_ok=True)
    C.write_tsv(df[df.control_class != "identical"], os.path.join(out, f"differences_{organism}.tsv.gz"))
    op = df[df.fold == "open"]
    counts = op.groupby(["family", "mode", "control_class"]).size().unstack(fill_value=0)
    counts["total"] = counts.sum(axis=1)
    C.write_tsv(counts.reset_index(), os.path.join(out, f"counts_{organism}.tsv"))
    pd.set_option("display.width", 250)
    print(organism, "open half")
    print(counts.to_string())


if __name__ == "__main__":
    main()
