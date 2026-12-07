"""The control: a constraint table of an older assembly joined to current genes, where an id route is safe.

Usage:
    python -m idtrack_reproducibility.experiments.uc_gwas.control routes
    python -m idtrack_reproducibility.experiments.uc_gwas.control answers --graph <graph .npz> [--version <label>]
    python -m idtrack_reproducibility.experiments.uc_gwas.control score --version <label>

gnomAD v2.1.1's gene constraint (GRCh37; GENCODE v19, Ensembl 75: symbol, gene id and canonical transcript per row)
is joined to the genes of the target release. The truth is gnomAD's own: v4.1's constraint table (GRCh38) assigns each
transcript it scores to a gene; the v2 row's canonical transcript (unversioned) is looked up there, and the v4.1
gene, where it is a gene of the target, is the row's truth (rows whose transcript v4.1 does not hold are counted
apart). A second check that uses no truth of identity: the agreement (Spearman) of v2's LOEUF with v4.1's LOEUF of the
gene each route chose.

The unit is a v2 row, its fold by its GENCODE v19 gene id (unversioned). Routes: `symbol_exact` (the committee's
approved symbol today), `symbol_committee` (its checker), `id_same` (the v19 id is a gene of the target), `id_record`
(the id walked through Ensembl's record from 75 to the target in three tiers, `routes.Record`), `id_then_committee`
(the id where it is a gene of the target, else the symbol by the checker: the two-line recipe), `idtrack_id` and
`idtrack_symbol` (IDTrack from release 75, from the id and from the symbol; `answers`, the only step that runs
IDTrack).

Writes `control/rows.tsv.gz` (the rows, truth and every non-IDTrack route), `answers/<label>/control.tsv.gz`, and
`scores/<label>/control.tsv` (per route, stratum and half: right, wrong, tie, none, and the LOEUF agreement; every
route for the open half, the sealed half and both, by `fold.halves` over the rows' gene ids, with the judged units and
the units left out as seen); the rows of IDTrack's routes and of the composed `id_then_committee`
(`ROUTE_SOURCES`), with those of every route compared with them, on the sealed half and both lie in its sealed twin
`control_sealed.tsv`.
"""
import argparse
import gzip
import os

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as ST
from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.uc_gwas import paths as P
from idtrack_reproducibility.experiments.uc_gwas import routes as R
from idtrack_reproducibility.harness import harness_lib as H

V2 = "gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz"
V4 = "gnomad.v4.1.constraint_metrics.tsv"
FROM = 75
ROUTES = ("symbol_exact", "symbol_committee", "id_same", "id_record", "id_then_committee")
IDTRACK = ("idtrack_id", "idtrack_symbol")
ROUTE_SOURCES = {"symbol_exact": ("committee",), "symbol_committee": ("committee",), "id_same": ("ensembl",),
                 "id_record": ("ensembl",), "id_then_committee": ("ensembl", "committee"),
                 "idtrack_id": ("idtrack",), "idtrack_symbol": ("idtrack",)}
"""The sources each route draws its answers from (`experiments/composed.py`): `id_then_committee` is composed."""


def read_v2():
    return pd.read_csv(P.raw(V2), sep="\t", compression="gzip", dtype=str, keep_default_na=False,
                       usecols=["gene", "transcript", "gene_id", "oe_lof_upper", "oe_lof_upper_bin"])


def read_v4():
    v4 = pd.read_csv(P.raw(V4), sep="\t", dtype=str, keep_default_na=False,
                     usecols=["gene", "gene_id", "transcript", "canonical", "lof.oe_ci.upper"])
    return v4[v4["transcript"].str.startswith("ENST")].assign(tx=lambda d: d["transcript"].str.split(".").str[0])


def routes():
    v2, v4 = read_v2(), read_v4()
    at_target = set(H.gtf_genes(P.ORG, P.TARGET) or {})
    com = R.Committee(at_target)
    tx2gene = v4.groupby("tx")["gene_id"].agg(lambda s: sorted({g for g in s if g in at_target}))
    rec = R.Record([])
    rec.prepare([])
    pending = set()
    for gid in v2["gene_id"]:
        if gid and not rec.gene_walk(gid, FROM):
            pending.add(gid)
    if pending:  # the lower tiers for the ids whose own record ends
        ids = rec._ids_at(FROM)
        for g in pending:
            t, p = ids.get(g, (set(), set()))
            got = rec._walk_ids(t, "transcript", FROM)
            rec.lower[(g, FROM)] = (got, "transcript") if got else (rec._walk_ids(p, "translation", FROM), "translation")
    rows = []
    for r in v2.itertuples(index=False):
        tx = r.transcript.split(".")[0]
        truth = tx2gene.get(tx)
        row = dict(gene=r.gene, gene_id=r.gene_id, transcript=tx, loeuf_v2=r.oe_lof_upper, bin=r.oe_lof_upper_bin,
                   truth="|".join(truth) if truth else "", truth_how="in_v4" if tx in tx2gene.index else "absent_in_v4",
                   fold=FO.fold(r.gene_id))
        c, _ = com.read(r.gene)
        row["symbol_exact"] = "|".join(sorted(com.exact(r.gene)))
        row["symbol_committee"] = "|".join(sorted(c))
        row["id_same"] = r.gene_id if r.gene_id in at_target else ""
        got, tier = rec.walk(r.gene_id, FROM)
        row["id_record"], row["id_record_tier"] = "|".join(sorted(got)), tier
        row["id_then_committee"] = row["id_same"] or row["symbol_committee"]
        rows.append(row)
    os.makedirs(P.store("control"), exist_ok=True)
    pd.DataFrame(rows).to_csv(P.store("control", "rows.tsv.gz"), sep="\t", index=False)
    print(len(rows), "rows")


def answers(graph, version):
    import idtrack
    from idtrack import API

    version = version or getattr(idtrack, "__version__", "unknown")
    api = API.load(graph)
    d = pd.read_csv(P.store("control", "rows.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
    out = {}
    for route, col in (("idtrack_id", "gene_id"), ("idtrack_symbol", "gene")):
        res = api.convert_many(list(d[col]), from_release=FROM)
        out[route] = ["|".join(sorted({c.gene.split(".")[0] for c in x.view("best")})) if x.status != "error" else ""
                      for x in res]
        out[f"{route}_status"] = [x.status for x in res]
    os.makedirs(P.answers(version), exist_ok=True)
    pd.DataFrame(dict(gene_id=d["gene_id"], gene=d["gene"], **out)).to_csv(P.answers(version, "control.tsv.gz"),
                                                                          sep="\t", index=False)


def outcome(a, t):
    if not t:
        return "unjudged"
    if not a:
        return "none"
    if "|" in a:
        return "tie"
    return "right" if a == t else "wrong"


def score(version):
    d = pd.read_csv(P.store("control", "rows.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
    i = pd.read_csv(P.answers(version, "control.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
    for r in IDTRACK:
        d[r] = i[r].to_numpy()
    v4 = read_v4()
    can = v4[v4["canonical"] == "true"].drop_duplicates("gene_id").set_index("gene_id")["lof.oe_ci.upper"]
    hg = N.Hgnc()
    strata = {"all_judged": d["truth"] != "", "first_decile": (d["truth"] != "") & (d["bin"] == "0"),
              "id_not_truth": (d["truth"] != "") & (d["gene_id"] != d["truth"]),
              "symbol_not_approved_today": (d["truth"] != "") & ~d["gene"].isin(hg.approved.keys()),
              "no_truth": d["truth"] == ""}
    rows = control_rows(d, strata, can)
    os.makedirs(P.scores(version), exist_ok=True)
    pub = ST.write_pair(rows, P.scores(version, "control.tsv"), rows.route.map(sealed).astype(bool),
                        lambda t, p: t.to_csv(p, sep="\t", index=False, float_format="%.4g"), half="fold",
                        organism=P.ORG)
    print(pub[pub.fold == "open"].to_string())


def sealed(route):
    """Whether the control's rows of `route` on held-out units lie in the sealed twin: IDTrack's routes and the
    composed `id_then_committee` (`experiments/composed.py`)."""
    return CO.sealed(ROUTE_SOURCES, route)


def control_rows(d, strata, can):
    """Per stratum, half (`fold.halves` over the rows' gene ids) and route: the outcomes against gnomAD's truth and the
    LOEUF agreement of the route's genes."""
    rows = []
    for name, m in strata.items():
        for half, x, left in ST.frame_halves(d[m], "uc_gwas", "gene_id", "fold"):
            for route in ROUTES + IDTRACK:
                o = [outcome(a, t) for a, t in zip(x[route], x["truth"])]
                uniq = x[(x[route] != "") & ~x[route].str.contains("|", regex=False)]
                l4 = uniq[route].map(can)
                ok = (uniq["loeuf_v2"] != "NA") & l4.notna() & (l4 != "NA")
                rho = (pd.Series(uniq.loc[ok, "loeuf_v2"].astype(float)).corr(l4[ok].astype(float), method="spearman")
                       if ok.sum() > 10 else np.nan)
                rows.append(dict(stratum=name, route=route, fold=half, rows=len(x),
                                 judged_units=ST.judged(x[x["truth"] != ""], "gene_id"), seen_left_out=left,
                                 right=o.count("right"), wrong=o.count("wrong"), tie=o.count("tie"),
                                 none=o.count("none"),
                                 answered_unjudged=int(((x[route] != "") & (x["truth"] == "")).sum()),
                                 loeuf_rho=rho, loeuf_pairs=int(ok.sum())))
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("routes")
    a2 = sub.add_parser("answers")
    a2.add_argument("--graph", required=True)
    a2.add_argument("--version")
    s3 = sub.add_parser("score")
    s3.add_argument("--version", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "routes":
        routes()
    elif a.cmd == "answers":
        answers(a.graph, a.version)
    else:
        score(a.version)


if __name__ == "__main__":
    main()
