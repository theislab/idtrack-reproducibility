"""The tables a reader of a list asks for: its red rows, each entry with the gene it was written for, the gene each route
gives, and where each sits on the genome.

Usage: python -m idtrack_reproducibility.experiments.knowledge.report [--version 0.1.3]

Writes into `scores/<version>/tables/`:

- `red_rows_<collection>.tsv`: every unit of a dangerous class (`another_gene`, `renamed_other`, `renamed_shared`) or
  that some route answers with another gene: the entry, its class, its gene (symbol today, HGNC id, cytogenetic band,
  the target release's span), and per route the gene given with its band and span;
- `markers_another_gene.tsv`: every marker entry (CellMarker 2.0, PanglaoDB) that today names another gene;
- `census_changed_by_updaters.tsv`: every approved symbol of today that an updater turns into another gene's symbol.

The step reads IDTrack's answers, and which units a table lists can carry them, so each table publishes the units of
the open half alone (column `fold`); the units held out (`fold.held_out`) lie in its sealed twin
`<name>_sealed.tsv`, every route's columns filled. A red row is a unit of a dangerous class or one that some route,
IDTrack's included, answers with another gene.
"""
import argparse
import os

import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.knowledge import paths as P
from idtrack_reproducibility.experiments.knowledge import score as S
from idtrack_reproducibility.harness import harness_lib as H
from idtrack_reproducibility.target import TARGET


def write_twins(rows, path):
    """`rows` (dicts with `fold`) into `path`, the units not held out, and its sealed twin `<name>_sealed.tsv`, the
    units held out (`fold.held_out` of the unit's half, human), in the same columns."""
    t = pd.DataFrame(rows)
    held = t["fold"].map(lambda f: FO.held_out(f, "homo_sapiens")) if len(t) else pd.Series([], dtype=bool)
    t[~held].to_csv(path, sep="\t", index=False)
    t[held].to_csv(path[:-len(".tsv")] + "_sealed.tsv", sep="\t", index=False)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default="0.1.3")
    v = ap.parse_args(argv).version
    hg, h_target = N.Hgnc(), S.hgnc_target()
    g_target = H.gtf_genes("homo_sapiens", TARGET, "primary")

    def where_hgnc(h):
        e = h_target.ensembl.get(h)
        r = g_target.get(e) if e else None
        span = f"chr{r['seqname']}:{r['start']}-{r['end']}" if r else ""
        return f"{hg.symbol.get(h, h)} ({h}; {hg.location.get(h, '')}; {span})"

    def where_ens(e):
        r = g_target.get(e)
        h = h_target.by_ensembl.get(e)
        span = f"chr{r['seqname']}:{r['start']}-{r['end']}" if r else "no span at the target"
        return f"{hg.symbol.get(h, '') if h else ''} ({e}; {span})"

    d = pd.read_csv(P.scores(v, "lines.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
    out = P.scores(v, "tables")
    os.makedirs(out, exist_ok=True)
    routes = [r for r in S.ROUTES if r not in ("upper",)]
    wrong_any = d[[f"{r}_out" for r in routes]].eq("wrong").any(axis=1)
    red = d[d["cls"].isin(N.DANGEROUS) | wrong_any]
    for coll, g in red.groupby("collection"):
        rows = []
        for u in g.itertuples(index=False):
            u = u._asdict()
            row = dict(entry=u["symbol"], second=u["second"], date=u["date"], cls=u["cls"], pubs=u["pubs"],
                       fold=u["fold"], gene_written_for=where_hgnc(u["truth"]) if u["truth"] else "")
            for r in routes:
                ans = [x for x in u[f"{r}_answer"].split("|") if x]
                if r in S.ENSEMBL_ROUTES:
                    row[r] = "; ".join(where_ens(x) for x in ans)
                else:
                    row[r] = "; ".join(where_hgnc(hg.approved[x]) if x in hg.approved else f"{x} (not approved today)" for x in ans)
                row[f"{r}_out"] = u[f"{r}_out"]
            rows.append(row)
        write_twins(rows, os.path.join(out, f"red_rows_{coll}.tsv"))
    m = d[d["collection"].isin(["cellmarker2", "panglaodb"]) & (d["cls"] == "another_gene")]
    write_twins([dict(collection=u.collection, entry=u.symbol, second=u.second, date=u.date, n_lists=u.n_lists,
                      fold=u.fold, written_for=where_hgnc(u.truth), today_names=where_hgnc(hg.approved[u.symbol]))
                 for u in m.itertuples(index=False)], os.path.join(out, "markers_another_gene.tsv"))
    c = d[d["collection"] == "census_hgnc"]
    rows = []
    for r in ("seurat_today", "seurat_2019", "limma_table", "hgnchelper"):
        for u in c[c[f"{r}_out"] == "wrong"].itertuples(index=False):
            u = u._asdict()
            ans = [x for x in u[f"{r}_answer"].split("|") if x]
            rows.append(dict(updater=r, approved_symbol=u["symbol"], fold=u["fold"], its_gene=where_hgnc(u["truth"]),
                             pubs=u["pubs"],
                             returned="; ".join(where_hgnc(hg.approved[x]) for x in ans if x in hg.approved)))
    write_twins(rows, os.path.join(out, "census_changed_by_updaters.tsv"))
    print("red rows:", red.groupby("collection").size().to_dict())


if __name__ == "__main__":
    main()
