"""The routes of the task `proteomes` that read no IDTrack, and its questions to IDTrack.

    python -m idtrack_reproducibility.experiments.crossmodal.proteomes.routes

Every route answers genes of the target release's primary assembly (`design.tsv` for what each is). A route that reads
the group's members takes the first member, in the group's order, that it answers. Writes `routes/proteomes.tsv.gz` and
`queries/proteomes.tsv.gz`: per group, every member as written (`idtrack`, `idtrack_dated` at the release IDTrack
finds for the table's own strings, `idtrack_recorded`), every member with the suffix removed and a header read
(`idtrack_workaround`, the labelled work-around), and the first gene name (`idtrack_name`).
"""
import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.proteomes import groups as G
from idtrack_reproducibility.experiments.crossmodal.proteomes import sequence as SQ

TASK = "proteomes"
ENSEMBL_UNIPROT = ("Uniprot/SWISSPROT", "Uniprot/SPTREMBL")


def target_genes(organism):
    """The task's own set of target genes: the genes of the target release's primary assembly. Every route's answer, IDTrack's included, is cut to it before it
    is judged (`score.lines_of`)."""
    return C.primary_genes(organism)


def first(members, f):
    for m in members:
        a = f(m)
        if a:
            return a
    return frozenset()


def main(argv=None):
    units = C.read_tsv(C.tables(TASK, "units.tsv.gz"))
    routes, queries = [], []
    for org, d in units.groupby("organism"):
        prim = target_genes(org)
        keep = lambda s: frozenset(s) & prim  # noqa: E731
        members = [m.split(";") for m in d["members"]]
        wanted = {SQ.entry(m) for ms in members for m in ms}
        up = SQ.Uniprot(org, wanted, SQ.uniprot_current_file(TASK, org), G.unisave_dirs())
        ens = C.ensembl_xref(org, C.TARGET, ENSEMBL_UNIPROT, genes=prim)
        ncbi = C.Ncbi(org)
        names = C.ensembl_names(org, C.TARGET)
        com = C.Committee(org)
        src = {
            "name_exact": [keep(names.get(n, ())) if n else frozenset() for n in d["name"]],
            "uniprot_today_first": [keep(up.xref.get(ms[0], ())) for ms in members],
            "uniprot_today": [first(ms, lambda m: keep(up.xref.get(SQ.entry(m), ()))) for ms in members],
            "uniprot_record": [first(ms, lambda m: keep(up.record(m))) for ms in members],
            "ensembl_release": [first(ms, lambda m: keep(ens.get(SQ.entry(m), ()))) for ms in members],
            "uniprot_geneid": [first(ms, lambda m: keep(frozenset().union(*[ncbi.g2e.get(g, frozenset()) for g in
                                                                              up.record_geneid(m)])))
                               for ms in members],
            "committee": [keep(com.checker(n)) if n else frozenset() for n in d["name"]],
        }
        for route in ("coalesced", "coalesced_ensembl_first"):
            src[route], via = C.coalesce(src, C.order(TASK, route))
            routes.append(C.route_rows(TASK, "", d["row"], route, src[route], via).assign(table=list(d["table"])))
        for route in ("name_exact", "uniprot_today_first", "uniprot_today", "uniprot_record", "ensembl_release",
                      "uniprot_geneid", "committee"):
            routes.append(C.route_rows(TASK, "", d["row"], route, src[route]).assign(table=list(d["table"])))
        for table, row, ms, name in zip(d["table"], d["row"], members, d["name"]):
            base = dict(task=TASK, table=table, row=row, organism=org, to_release=str(C.TARGET), from_database="")
            for i, m in enumerate(ms):
                for reading, string, fr, br in (("idtrack", m, "", "1"), ("idtrack_dated", m, "self", "1"),
                                                ("idtrack_recorded", m, "", "0"),
                                                ("idtrack_workaround", SQ.entry(m), "", "1")):
                    queries.append(dict(base, reading=reading, string=string, from_release=fr, bridges=br,
                                        member=str(i)))
            if name:
                queries.append(dict(base, reading="idtrack_name", string=name, from_release="", bridges="1",
                                    member="0"))
    C.write_tsv(pd.concat(routes, ignore_index=True), C.routes_file(TASK), C.ROUTE_COLUMNS)
    C.write_tsv(pd.DataFrame(queries), C.queries_file(TASK), C.QUERY_COLUMNS + ("member",))
    print(len(units), "units", sum(len(r) for r in routes), "route rows", len(queries), "questions")


if __name__ == "__main__":
    main()
