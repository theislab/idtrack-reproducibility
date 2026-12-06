"""The routes without IDTrack for the legacy rows, and the questions to IDTrack (docs/experiments/crossmodal.md).

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.legacy.routes

Each route gives a set of genes of the harmonized matrix (GENCODE 36's gene ids, without version) per legacy row
`SYMBOL|NCBI gene id`: `symbol_exact` (the symbol as a gene name of the matrix's gene map), `ncbi_record` (NCBI's
`gene_history` to the current id, then `gene2ensembl`), `ensembl_release` (Ensembl 102's own NCBI gene
cross-references), `committee` (HGNC's checker), and the coalesced routes in the orders of `design.tsv`. Writes
`routes/legacy.tsv.gz` and `queries/legacy.tsv.gz` (IDTrack from the id column, to release 102: undated, dated by the
matrix's own ids, recorded links only; and from the symbol, undated).
"""
import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.legacy import fetch as F

TASK = "legacy"
TABLE = "TCGA legacy RSEM (2016-01-28 run)"
ORG = "homo_sapiens"
TARGET = 102


def targets():
    """(GENCODE 36's gene map of the harmonized matrices, the task's target genes: its ids without version)."""
    pm = C.read_tsv(F.probemap())
    return pm, frozenset(C.base(i) for i in pm["id"])


def target_genes(organism=ORG):
    """The task's own set of target genes: the harmonized matrices' genes (GENCODE 36's gene map, ids without version). Every route's answer, IDTrack's included, is cut to it before it
    is judged (`score.lines_of`)."""
    return targets()[1]


def sources(keys):
    pm, tg = targets()
    by_name = {}
    for i, g in zip(pm["id"], pm["gene"]):
        by_name.setdefault(g, set()).add(C.base(i))
    ncbi = C.Ncbi(ORG)
    ens = C.ensembl_xref(ORG, TARGET, ("EntrezGene",))
    com = C.Committee(ORG)
    syms = [k.split("|", 1)[0] for k in keys]
    gids = [k.split("|", 1)[1] for k in keys]
    cut = lambda s: frozenset(s) & tg  # noqa: E731
    return {
        "symbol_exact": [cut(by_name.get(s, ())) if s != "?" else frozenset() for s in syms],
        "ncbi_record": [cut(ncbi.record(g)) for g in gids],
        "ensembl_release": [cut(ens.get(g, ())) for g in gids],
        "committee": [cut(com.checker(s)) if s != "?" else frozenset() for s in syms],
    }


def main(argv=None):
    units = C.read_tsv(C.tables(TASK, "units.tsv.gz"))
    keys = list(units["row"])
    src = sources(keys)
    frames = [C.route_rows(TASK, TABLE, keys, r, a) for r, a in src.items()]
    for route, role in C.roles(TASK).items():
        if role in ("coalesced", "coalesced_other"):
            a, via = C.coalesce(src, C.order(TASK, route))
            frames.append(C.route_rows(TASK, TABLE, keys, route, a, via))
    C.write_tsv(pd.concat(frames, ignore_index=True), C.routes_file(TASK), C.ROUTE_COLUMNS)
    q = []
    for k, gid, sym in zip(keys, units["id"], units["name"]):
        for reading, string, fr, db, br in (("idtrack", gid, "", "EntrezGene", "1"),
                                            ("idtrack_dated", gid, "self", "EntrezGene", "1"),
                                            ("idtrack_recorded", gid, "", "EntrezGene", "0"),
                                            ("idtrack_name", sym, "", "", "1")):
            q.append(dict(task=TASK, table=TABLE, row=k, reading=reading, organism=ORG, string=string,
                          from_release=fr, to_release=str(TARGET), from_database=db, bridges=br))
    C.write_tsv(pd.DataFrame(q), C.queries_file(TASK), C.QUERY_COLUMNS)
    print(len(keys), "rows;", {r: sum(1 for x in a if x) for r, a in src.items()})


if __name__ == "__main__":
    main()
