"""The routes of the task `antibodies` that read no IDTrack, and its questions to IDTrack.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.antibodies.routes

Each route reads the name a user looks up (`units.py`) and answers genes of the target release's primary assembly
(`design.tsv`): `name_exact` (the name as a gene name of the target), `committee` (the committee's checker: approved
symbol, else the one record with it as a previous symbol, else the one record with it as an alias; with letter case
ignored where the name as written finds none, as the committee's own checker matches), `ncbi_synonym` (NCBI's gene
table: the one gene with it as official symbol, else the one gene with it as a synonym, letter case likewise; then
NCBI's `gene2ensembl`), the coalesced routes in their orders. Questions to IDTrack: the name, undated, and with
recorded links only.
"""
import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.antibodies import units as U

TASK = U.TASK


def target_genes(organism=U.ORG):
    """The task's own set of target genes: the genes of the target release's primary assembly. Every route's answer, IDTrack's included, is cut to it before it
    is judged (`score.lines_of`)."""
    return C.primary_genes(organism)


def ncbi_synonym(ncbi, name, folded=None):
    """NCBI's gene table: the one gene with the name as official symbol, else the one gene with it as a synonym; the
    same with letter case ignored where the name as written finds none (`folded`: `fold(ncbi)`)."""
    for tables in ((ncbi.by_symbol, ncbi.by_synonym),) + ((folded,) if folded else ()):
        key = name if tables[0] is ncbi.by_symbol else name.upper()
        for d in tables:
            ids = d.get(key, set())
            if len(ids) == 1:
                return ncbi.g2e.get(next(iter(ids)), frozenset())
            if ids:
                return frozenset()
    return frozenset()


def fold(ncbi):
    """NCBI's symbol and synonym tables keyed by the upper-case name."""
    out = []
    for d in (ncbi.by_symbol, ncbi.by_synonym):
        f = {}
        for k, v in d.items():
            f.setdefault(k.upper(), set()).update(v)
        out.append(f)
    return tuple(out)


def committee(com, name, folded):
    """The committee's checker on the name as written, else with letter case ignored (as the committee's own
    multi-symbol checker matches): approved, else the one record with it as a previous symbol, else as an alias."""
    got = com.checker(name)
    if got or name in com.approved:
        return got
    appr, prev, alias = folded
    u = name.upper()
    if len(appr.get(u, ())) == 1:
        return next(iter(appr[u]))
    for d in (prev, alias):
        if len(d.get(u, ())) == 1:
            e = next(iter(d[u]))
            return frozenset([e]) if e else frozenset()
    return frozenset()


def fold_committee(com):
    appr, prev, alias = {}, {}, {}
    for k, v in com.approved.items():
        appr.setdefault(k.upper(), []).append(v)
    for src, dst in ((com.prev, prev), (com.alias, alias)):
        for k, v in src.items():
            dst.setdefault(k.upper(), set()).update(v)
    return ({k: v for k, v in appr.items()}, prev, alias)


def main(argv=None):
    units = C.read_tsv(C.tables(TASK, "units.tsv.gz"))
    genes = target_genes(U.ORG)
    names = C.ensembl_names(U.ORG, U.TARGET)
    ncbi, com = C.Ncbi(U.ORG), C.Committee(U.ORG)
    fc, fn = fold_committee(com), fold(ncbi)
    src = {
        "name_exact": [names.get(s, frozenset()) & genes for s in units["id"]],
        "committee": [committee(com, s, fc) & genes for s in units["id"]],
        "ncbi_synonym": [ncbi_synonym(ncbi, s, fn) & genes for s in units["id"]],
    }
    out = [C.route_rows(TASK, U.TABLE, units["row"], k, v) for k, v in src.items()]
    for route, role in C.roles(TASK).items():
        if role in ("coalesced", "coalesced_other"):
            a, via = C.coalesce(src, C.order(TASK, route))
            out.append(C.route_rows(TASK, U.TABLE, units["row"], route, a, via))
    C.write_tsv(pd.concat(out, ignore_index=True), C.routes_file(TASK), C.ROUTE_COLUMNS)
    q = [pd.DataFrame({"task": TASK, "table": U.TABLE, "row": units["row"], "reading": reading, "organism": U.ORG,
                       "string": units["id"], "from_release": "", "to_release": str(U.TARGET), "from_database": "",
                       "bridges": br}) for reading, br in (("idtrack", "1"), ("idtrack_recorded", "0"))]
    C.write_tsv(pd.concat(q, ignore_index=True), C.queries_file(TASK), C.QUERY_COLUMNS)
    print({k: sum(bool(x) for x in v) for k, v in src.items()})


if __name__ == "__main__":
    main()
