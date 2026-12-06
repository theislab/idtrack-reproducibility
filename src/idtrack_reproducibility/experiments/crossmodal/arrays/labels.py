"""What the tasks `arrays` and `guides` share: the truth by sequence from exact hits, the genes at the truth's place,
and the routes of a row that carries a symbol and (where the table has one) an NCBI gene id.

**Routes** (design.tsv), every answer cut to the genes of the target release's primary assembly: `symbol_exact` (the
symbol as a gene name of the target release), `ncbi_record` (the gene id through NCBI's `gene_history` to its current
id, then `gene2ensembl`), `ensembl_release` (the gene id in the target release's own NCBI gene cross-references),
`committee` (the symbol through the committee's checker), the coalesced routes in the orders of `design.tsv`, and the
ceiling (the truth's own genes where it decides). **Questions to IDTrack**: the row's identifier column (the gene id,
named `EntrezGene`, where the table has one; else the symbol) undated (`idtrack`), dated by the table's own list
(`idtrack_dated`), with recorded links only (`idtrack_recorded`), and the symbol undated where the table also has an
id (`idtrack_name`).
"""
import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C

TARGET = C.TARGET
NCBI_DB = "EntrezGene"


def truth_from_groups(groups, genes_of):
    """(truth genes, status, class) of each group: one gene decides it; several or none leave it undecided."""
    out = {}
    for g in groups:
        s = genes_of.get(g, frozenset())
        out[g] = (s, "decided", "one_gene") if len(s) == 1 else (frozenset(), "undecided",
                                                                  "several" if s else "no_gene")
    return out


def near_table(organism):
    """{gene: genes of the target release's primary assembly whose span overlaps its span, itself included}."""
    g = C.ensembl_genes(organism, TARGET)
    g = g.assign(start=g["start"].astype(int), end=g["end"].astype(int))
    out = {}
    for _, d in g.groupby("seqname"):
        d = d.sort_values("start")
        ids, st, en = d["gene_id"].to_numpy(), d["start"].to_numpy(), d["end"].to_numpy()
        order_end = np.maximum.accumulate(en)
        for i in range(len(d)):
            j = np.searchsorted(st, en[i], side="right")
            lo = np.searchsorted(order_end, st[i], side="left")
            cand = [k for k in range(lo, j) if st[k] <= en[i] and en[k] >= st[i]]
            out[ids[i]] = frozenset(ids[cand])
    return out


def target_genes(organism):
    """The task's own set of target genes: the genes of the target release's primary assembly. Every route's answer, IDTrack's included, is cut to it before it
    is judged (`score.lines_of`)."""
    return C.primary_genes(organism)


class Sources:
    """The sources of one organism, loaded once."""

    def __init__(self, organism):
        self.organism = organism
        self.primary = target_genes(organism)
        self.names = C.ensembl_names(organism, TARGET)
        self.ncbi = C.Ncbi(organism)
        self.xref = C.ensembl_xref(organism, TARGET, [NCBI_DB], genes=self.primary)
        self.committee = C.Committee(organism)

    def cut(self, genes):
        return frozenset(g for g in genes if g in self.primary)

    def status(self, gid):
        return self.ncbi.follow(gid)[1] if gid else ""

    def answers(self, symbol, gid):
        return {"symbol_exact": self.cut(self.names.get(symbol, ())) if symbol else frozenset(),
                "ncbi_record": self.cut(self.ncbi.record(gid)) if gid else frozenset(),
                "ensembl_release": self.cut(self.xref.get(gid, ())) if gid else frozenset(),
                "committee": self.cut(self.committee.checker(symbol)) if symbol else frozenset()}


def routes_and_queries(task, units, sources, ceiling):
    """The routes table and the questions to IDTrack of a task's units (columns `id`, `name`, `truth`, ...)."""
    roles = C.roles(task)
    frames, queries = [], []
    for (table, organism), u in units.groupby(["table", "organism"], sort=True):
        src = sources[organism]
        per = [src.answers(n, i) for n, i in zip(u["name"], u["id"])]
        cols = {k: [p[k] for p in per] for k in ("symbol_exact", "ncbi_record", "ensembl_release", "committee")}
        for k, v in cols.items():
            frames.append(C.route_rows(task, table, u["row"], k, v))
        for route, role in roles.items():
            if role in ("coalesced", "coalesced_other"):
                ans, via = C.coalesce(cols, C.order(task, route))
                frames.append(C.route_rows(task, table, u["row"], route, ans, via))
        frames.append(C.route_rows(task, table, u["row"], ceiling,
                                   [C.split(t) if s == "decided" else frozenset()
                                    for t, s in zip(u["truth"], u["truth_status"])]))
        has_id = (u["id"] != "").any()
        col = u["id"] if has_id else u["name"]
        db = NCBI_DB if has_id else ""
        for reading, fr, br, strings, d in (("idtrack", "", "1", col, db), ("idtrack_dated", "self", "1", col, db),
                                            ("idtrack_recorded", "", "0", col, db),
                                            ("idtrack_name", "", "1", u["name"] if has_id else None, "")):
            if strings is None or reading not in roles:
                continue
            queries.append(pd.DataFrame({"task": task, "table": table, "row": u["row"].values, "reading": reading,
                                         "organism": organism, "string": strings.values, "from_release": fr,
                                         "to_release": str(TARGET), "from_database": d, "bridges": br}))
    return pd.concat(frames, ignore_index=True), pd.concat(queries, ignore_index=True)
