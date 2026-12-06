"""The routes without IDTrack for the mutation tables' units, and the questions to IDTrack.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.mutations.routes

Each route gives a set of genes of the target release per unit (`symbol|gene id` of a study): `symbol_exact` (the
symbol as a gene name of the target release's primary assembly), `ncbi_record` (NCBI's `gene_history` to the current
id, then `gene2ensembl`), `ensembl_release` (the target release's own NCBI gene cross-references), `committee` (HGNC's
checker), and the coalesced routes in the orders of `design.tsv`. IDTrack is asked, as a user asks it, the table's
identifier column: the NCBI gene id where the row carries one (`from_database` the NCBI gene database), else the symbol
(a row whose table left the id out is a row of symbols); undated, dated by the study's own list, with recorded links
only; and from the symbol, undated.
"""
import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.target import TARGET

TASK = "mutations"
ORG = "homo_sapiens"


def target_genes(organism=ORG):
    """The task's own set of target genes: the genes of the target release's primary assembly. Every route's answer, IDTrack's included, is cut to it before it
    is judged (`score.lines_of`)."""
    return C.primary_genes(organism)


def sources(syms, gids):
    names = C.ensembl_names(ORG, TARGET)
    tg = target_genes(ORG)
    ncbi = C.Ncbi(ORG)
    ens = C.ensembl_xref(ORG, TARGET, ("EntrezGene",), genes=tg)
    com = C.Committee(ORG)
    cut = lambda s: frozenset(s) & tg  # noqa: E731
    return {
        "symbol_exact": [cut(names.get(s, ())) for s in syms],
        "ncbi_record": [cut(ncbi.record(g)) if g else frozenset() for g in gids],
        "ensembl_release": [cut(ens.get(g, ())) if g else frozenset() for g in gids],
        "committee": [cut(com.checker(s)) for s in syms],
    }


def main(argv=None):
    units = C.read_tsv(C.tables(TASK, "units.tsv.gz"))
    src = sources(list(units["name"]), list(units["id"]))
    frames = []
    for table, idx in units.groupby("table").groups.items():
        rows = list(units.loc[idx, "row"])
        sub = {k: [v[i] for i in idx] for k, v in src.items()}
        frames += [C.route_rows(TASK, table, rows, r, a) for r, a in sub.items()]
        for route, role in C.roles(TASK).items():
            if role in ("coalesced", "coalesced_other"):
                a, via = C.coalesce(sub, C.order(TASK, route))
                frames.append(C.route_rows(TASK, table, rows, route, a, via))
    C.write_tsv(pd.concat(frames, ignore_index=True), C.routes_file(TASK), C.ROUTE_COLUMNS)
    q = []
    for table, row, gid, sym in zip(units["table"], units["row"], units["id"], units["name"]):
        s, db = (gid, "EntrezGene") if gid else (sym, "")
        for reading, string, fr, d, br in (("idtrack", s, "", db, "1"), ("idtrack_dated", s, "self", db, "1"),
                                           ("idtrack_recorded", s, "", db, "0"), ("idtrack_name", sym, "", "", "1")):
            q.append(dict(task=TASK, table=table, row=row, reading=reading, organism=ORG, string=string,
                          from_release=fr, to_release=str(TARGET), from_database=d, bridges=br))
    C.write_tsv(pd.DataFrame(q), C.queries_file(TASK), C.QUERY_COLUMNS)
    print(len(units), "units;", {r: sum(1 for x in a if x) for r, a in src.items()})


if __name__ == "__main__":
    main()
