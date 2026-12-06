"""The routes of the task `pqtl` that read no IDTrack, and its questions to IDTrack.

    python -m idtrack_reproducibility.experiments.crossmodal.pqtl.routes

Writes `routes/pqtl.tsv.gz` (`design.tsv`) and `queries/pqtl.tsv.gz`: the target's accession (`idtrack`,
`idtrack_dated`, `idtrack_recorded`) and the label (`idtrack_name`).
"""
import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.proteomes import groups as G
from idtrack_reproducibility.experiments.crossmodal.proteomes import sequence as SQ

TASK, ORG = "pqtl", "homo_sapiens"


def target_genes(organism=ORG):
    """The task's own set of target genes: the genes of the target release's primary assembly. Every route's answer, IDTrack's included, is cut to it before it
    is judged (`score.lines_of`)."""
    return C.primary_genes(organism)


def main(argv=None):
    u = C.read_tsv(C.tables(TASK, "units.tsv.gz"))
    prim = target_genes(ORG)
    up = SQ.Uniprot(ORG, {SQ.entry(a) for a in u["id"]}, SQ.uniprot_current_file(TASK, ORG), G.unisave_dirs())
    ens = C.ensembl_xref(ORG, C.TARGET, ("Uniprot/SWISSPROT", "Uniprot/SPTREMBL"), genes=prim)
    names = C.ensembl_names(ORG, C.TARGET)
    com = C.Committee(ORG)
    src = {"label_exact": [frozenset(names.get(n, ())) & prim for n in u["name"]],
           "uniprot_record": [up.record(a) & prim for a in u["id"]],
           "ensembl_release": [ens.get(SQ.entry(a), frozenset()) for a in u["id"]],
           "committee": [com.checker(n) & prim for n in u["name"]]}
    rows = [C.route_rows(TASK, t, u["row"], r, a) for r, a in src.items() for t in [u["table"].iloc[0]]]
    for route in ("coalesced", "coalesced_ensembl_first"):
        ans, via = C.coalesce(src, C.order(TASK, route))
        rows.append(C.route_rows(TASK, u["table"].iloc[0], u["row"], route, ans, via))
    C.write_tsv(pd.concat(rows, ignore_index=True), C.routes_file(TASK), C.ROUTE_COLUMNS)
    q = []
    for table, row, a, n in zip(u["table"], u["row"], u["id"], u["name"]):
        base = dict(task=TASK, table=table, row=row, organism=ORG, to_release=str(C.TARGET), from_database="")
        q += [dict(base, reading="idtrack", string=a, from_release="", bridges="1"),
              dict(base, reading="idtrack_dated", string=a, from_release="self", bridges="1"),
              dict(base, reading="idtrack_recorded", string=a, from_release="", bridges="0"),
              dict(base, reading="idtrack_name", string=n, from_release="", bridges="1")]
    C.write_tsv(pd.DataFrame(q), C.queries_file(TASK), C.QUERY_COLUMNS)
    print(len(u), "units", len(q), "questions")


if __name__ == "__main__":
    main()
