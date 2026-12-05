"""The tables a reader of a list asks for: its red rows, each entry with the gene it was written for, the gene each route
gives, and where each sits on the genome.

Usage: python -m idtrack_reproducibility.experiments.knowledge.report [--version 0.1.3]

Writes into `scores/<version>/tables/`:

- `red_rows_<collection>.tsv`: every unit of a dangerous class (`another_gene`, `renamed_other`, `renamed_shared`) or
  that some route answers with another gene: the entry, its class, its gene (symbol today, HGNC id, cytogenetic band,
  the target release's span), and per route the gene given with its band and span; IDTrack's columns are filled on the
  open half of the fold only (`sealed` otherwise);
- `markers_another_gene.tsv`: every marker entry (CellMarker 2.0, PanglaoDB) that today names another gene;
- `census_changed_by_updaters.tsv`: every approved symbol of today that an updater turns into another gene's symbol.
"""
import argparse
import os

import pandas as pd

from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.knowledge import paths as P
from idtrack_reproducibility.experiments.knowledge import score as S
from idtrack_reproducibility.harness import harness_lib as H
from idtrack_reproducibility.target import TARGET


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
    wrong_any = d[[f"{r}_out" for r in routes if r not in S.IDTRACK]].eq("wrong").any(axis=1)
    wrong_any |= (d["fold"] == "open") & d[[f"{r}_out" for r in S.IDTRACK]].eq("wrong").any(axis=1)
    red = d[d["cls"].isin(N.DANGEROUS) | wrong_any]
    for coll, g in red.groupby("collection"):
        rows = []
        for u in g.itertuples(index=False):
            u = u._asdict()
            row = dict(entry=u["symbol"], second=u["second"], date=u["date"], cls=u["cls"], pubs=u["pubs"],
                       fold=u["fold"], gene_written_for=where_hgnc(u["truth"]) if u["truth"] else "")
            for r in routes:
                if r in S.IDTRACK and u["fold"] != "open":
                    row[r] = "sealed"
                    continue
                ans = [x for x in u[f"{r}_answer"].split("|") if x]
                if r in S.ENSEMBL_ROUTES:
                    row[r] = "; ".join(where_ens(x) for x in ans)
                else:
                    row[r] = "; ".join(where_hgnc(hg.approved[x]) if x in hg.approved else f"{x} (not approved today)" for x in ans)
                row[f"{r}_out"] = u[f"{r}_out"]
            rows.append(row)
        pd.DataFrame(rows).to_csv(os.path.join(out, f"red_rows_{coll}.tsv"), sep="\t", index=False)
    m = d[d["collection"].isin(["cellmarker2", "panglaodb"]) & (d["cls"] == "another_gene")]
    pd.DataFrame([dict(collection=u.collection, entry=u.symbol, second=u.second, date=u.date, n_lists=u.n_lists,
                       written_for=where_hgnc(u.truth), today_names=where_hgnc(hg.approved[u.symbol]))
                  for u in m.itertuples(index=False)]).to_csv(os.path.join(out, "markers_another_gene.tsv"), sep="\t", index=False)
    c = d[d["collection"] == "census_hgnc"]
    rows = []
    for r in ("seurat_today", "seurat_2019", "limma_table", "hgnchelper"):
        for u in c[c[f"{r}_out"] == "wrong"].itertuples(index=False):
            u = u._asdict()
            ans = [x for x in u[f"{r}_answer"].split("|") if x]
            rows.append(dict(updater=r, approved_symbol=u["symbol"], its_gene=where_hgnc(u["truth"]), pubs=u["pubs"],
                             returned="; ".join(where_hgnc(hg.approved[x]) for x in ans if x in hg.approved)))
    pd.DataFrame(rows).to_csv(os.path.join(out, "census_changed_by_updaters.tsv"), sep="\t", index=False)
    print("red rows:", red.groupby("collection").size().to_dict())


if __name__ == "__main__":
    main()
