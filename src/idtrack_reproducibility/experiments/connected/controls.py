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

A control's unit is the identifier string as the table writes it (a RefSeq accession without its version, which the
graph writes with it): the fold is drawn by that string and the list of what was seen is read for it, so a unit is
drawn and left out as seen by one string.

Every difference is listed (``derived/controls/<version>/differences_<organism>.tsv.gz``) and counted for the open half,
the sealed half and both (``fold.halves``; column ``fold``, with the judged units and the units left out as seen):
``derived/controls/<version>/counts_<organism>.tsv`` holds the open half, its sealed twin
``counts_<organism>_sealed.tsv`` the sealed half and both (every count is of IDTrack's answers). The counts have a
column for every class (``CLASSES``), in a fixed order, so that the classes the sealed half holds do not show in the
open half's columns.

    python -m idtrack_reproducibility.experiments.connected.controls <organism> <idtrack version>
"""
import os
import sys

import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as ST
from idtrack_reproducibility.experiments.connected import common as C
from idtrack_reproducibility.experiments.connected.score import EXPERIMENT, biomart_table

CLASSES = ("identical", "table_genes_on_alternative_loci", "one_of_several", "tie_beyond_table", "other_gene",
           "unanswered", "not_in_graph")
"""Every class of a control (the module's text), in the order of the counts' columns: `compare`'s six and
`not_in_graph`."""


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
    counts = count_halves(df, organism)
    ST.write_pair(counts, os.path.join(out, f"counts_{organism}.tsv"), True, C.write_tsv, half="fold",
                  organism="organism")
    pd.set_option("display.width", 250)
    print(organism, "open half")
    print(counts[counts.fold == "open"].to_string(index=False))


def count_halves(df, organism):
    """Per database, mode and half (``fold.halves``): the units of each class (a column for every class of
    ``CLASSES``, in its order, whatever classes the rows hold), their total, the judged units and the units left out as
    seen."""
    rows = []
    for (fam, mode), whole in df.groupby(["family", "mode"]):
        for half, part, left in ST.frame_halves(whole, EXPERIMENT, "identifier", "fold"):
            row = dict(organism=organism, family=fam, mode=mode, fold=half)
            row.update({c: int((part.control_class == c).sum()) for c in CLASSES})
            row.update(total=len(part), judged_units=ST.judged(part, "identifier"), seen_left_out=left)
            rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    main()
