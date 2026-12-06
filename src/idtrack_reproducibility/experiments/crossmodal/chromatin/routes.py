"""The routes of the task `chromatin` that read no IDTrack, and its questions to IDTrack.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.chromatin.routes

Every route's answer is cut to the RNA reference's genes (the join's own universe: a gene score joins only an RNA
feature). Routes (`design.tsv`): `symbol_exact` (the annotation's symbol as a feature name of the RNA, the tool's
documented join), `ncbi_record` (the NCBI gene id through NCBI's `gene_history`, then `gene2ensembl`),
`ensembl_release` (the id through Ensembl 98's own EntrezGene cross-references: the RNA's release), `committee` (the
symbol through the committee's checker: HGNC for human, MGI for mouse), the coalesced routes in their orders, and
`place` (the annotation's own coordinates: the truth's own instrument, so the ceiling, right wherever the truth
decides). Questions to IDTrack: the NCBI gene id column (`from_database` EntrezGene, to release 98) undated, at the
release IDTrack finds for the annotation's ids, with recorded links only; and the symbol column undated.
"""
import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.chromatin import units as U

TASK = U.TASK


def target_genes(organism):
    """The task's own set of target genes: the RNA reference's genes of the organism (a gene score joins only an RNA feature). Every route's answer, IDTrack's included, is cut to it before it
    is judged (`score.lines_of`)."""
    return frozenset(C.read_tsv(U.rna_table(organism))["id"])


def routes_of(organism, units):
    rna = C.read_tsv(U.rna_table(organism))
    ids = target_genes(organism)
    by_name = {k: frozenset(v) for k, v in rna.groupby("name")["id"].agg(set).items()}
    ncbi, com = C.Ncbi(organism), C.Committee(organism)
    xref = C.ensembl_xref(organism, U.TARGET, ["EntrezGene"], genes=ids)
    table = units["table"].iloc[0]
    src = {
        "symbol_exact": [by_name.get(s, frozenset()) for s in units["name"]],
        "ncbi_record": [ncbi.record(g) & ids if g else frozenset() for g in units["id"]],
        "ensembl_release": [xref.get(g, frozenset()) for g in units["id"]],
        "committee": [com.checker(s) & ids if s else frozenset() for s in units["name"]],
        "place": [C.split(t) if s == "decided" else frozenset() for t, s in zip(units["truth"],
                                                                               units["truth_status"])],
    }
    out = [C.route_rows(TASK, table, units["row"], k, v) for k, v in src.items()]
    for route, role in C.roles(TASK).items():
        if role in ("coalesced", "coalesced_other"):
            a, via = C.coalesce(src, C.order(TASK, route))
            out.append(C.route_rows(TASK, table, units["row"], route, a, via))
    return pd.concat(out, ignore_index=True)


def queries_of(organism, units):
    q = []
    for reading, col, fr, db, br in (("idtrack", "id", "", "EntrezGene", "1"),
                                     ("idtrack_dated", "id", "self", "EntrezGene", "1"),
                                     ("idtrack_recorded", "id", "", "EntrezGene", "0"),
                                     ("idtrack_name", "name", "", "", "1")):
        q.append(pd.DataFrame({"task": TASK, "table": units["table"], "row": units["row"], "reading": reading,
                               "organism": organism, "string": units[col], "from_release": fr,
                               "to_release": str(U.TARGET), "from_database": db, "bridges": br}))
    return pd.concat(q, ignore_index=True)


def main(argv=None):
    units = C.read_tsv(C.tables(TASK, "units.tsv.gz"))
    r, q = [], []
    for org, u in units.groupby("organism"):
        r.append(routes_of(org, u))
        q.append(queries_of(org, u))
    C.write_tsv(pd.concat(r, ignore_index=True), C.routes_file(TASK), C.ROUTE_COLUMNS)
    C.write_tsv(pd.concat(q, ignore_index=True), C.queries_file(TASK), C.QUERY_COLUMNS)
    print(pd.concat(r).assign(has=lambda d: d["answer"] != "").groupby(["table", "route"])["has"].sum())


if __name__ == "__main__":
    main()
