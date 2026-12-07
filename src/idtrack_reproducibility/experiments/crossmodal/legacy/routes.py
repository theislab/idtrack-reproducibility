"""The routes without IDTrack for the legacy rows, and the questions to IDTrack (docs/experiments/crossmodal.md).

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.legacy.routes

Each route gives a set of genes of the harmonized matrix (GENCODE 36's gene ids, without version) per legacy row
`SYMBOL|NCBI gene id`: `symbol_exact` (the symbol as a gene name of the matrix's gene map), `ncbi_record` (NCBI's
`gene_history` to the current id, then `gene2ensembl`), `ensembl_release` (Ensembl 102's own NCBI gene
cross-references), `committee` (HGNC's checker), and the coalesced routes in the orders of `design.tsv`. Writes
`routes/legacy.tsv.gz` and `queries/legacy.tsv.gz` (IDTrack from the id column, to release 102: undated, dated by the
matrix's own ids, recorded links only; and from the symbol, undated).

Why `ncbi_record` stops (`ncbi_stop`): it answers a row where NCBI pairs the row's id, or the live id NCBI's history
follows it to, with a gene of the matrix (`answered`); else NCBI's record does not hold the id (`unknown`), NCBI
withdrew it with no live successor (`withdrawn`), NCBI pairs it with no Ensembl gene (`no_gene`), with a gene that
Ensembl first lists after the matrix's release (`later_gene`: absent from release 102's gene table, every region, and
listed by a later release's up to the target release: `later_genes`), or only with genes the matrix lacks otherwise
(`other_gene`). Writes the count of rows by reason, every reason of `REASONS` in its order,
`tables/legacy/ncbi_stops.tsv` (columns `reason`, `rows`; every row of the task, both halves: it holds no answer of
IDTrack).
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


REASONS = ("answered", "unknown", "withdrawn", "no_gene", "later_gene", "other_gene")
"""Why the route that follows NCBI's record answers a row or stops (module docstring), in the table's order."""


def later_genes(organism=ORG, release=TARGET, until=C.TARGET):
    """The genes Ensembl first lists after `release`: listed by the gene table of a release after it, up to `until`,
    and not by its own (every region of each table)."""
    at = {C.base(g) for g in C.ensembl_genes(organism, release, primary=False)["gene_id"]}
    later = set()
    for r in range(release + 1, until + 1):
        later.update(C.base(g) for g in C.ensembl_genes(organism, r, primary=False)["gene_id"])
    return frozenset(later - at)


def ncbi_stop(gid, ncbi, matrix, later):
    """Why `ncbi_record` answers the NCBI gene id `gid` or stops (`REASONS`): NCBI's record (`common.Ncbi`), the
    matrix's genes and the genes Ensembl first lists after the matrix's release (`later_genes`)."""
    cur, status = ncbi.follow(gid)
    if cur is None:
        return status
    pairs = ncbi.g2e.get(cur, frozenset())
    if pairs & matrix:
        return "answered"
    if not pairs:
        return "no_gene"
    return "later_gene" if pairs & later else "other_gene"


def ncbi_stops(reasons):
    """The count of rows by reason, every reason of `REASONS` in its order."""
    return pd.DataFrame({"reason": list(REASONS), "rows": [sum(1 for r in reasons if r == x) for x in REASONS]})


def sources(keys, ncbi=None):
    pm, tg = targets()
    by_name = {}
    for i, g in zip(pm["id"], pm["gene"]):
        by_name.setdefault(g, set()).add(C.base(i))
    ncbi = ncbi or C.Ncbi(ORG)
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
    ncbi = C.Ncbi(ORG)
    src = sources(keys, ncbi)
    later, matrix = later_genes(), targets()[1]
    stops = [ncbi_stop(k.split("|", 1)[1], ncbi, matrix, later) for k in keys]
    C.write_tsv(ncbi_stops(stops), C.tables(TASK, "ncbi_stops.tsv"))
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
