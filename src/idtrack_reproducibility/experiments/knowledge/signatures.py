"""PAM50 subtype calls on genefu's two public cohorts, with only the join of the signature to the data varied.

Usage: python -m idtrack_reproducibility.experiments.knowledge.signatures [--version 0.1.3]

The data: genefu's `nkis` and `vdxs` (150 patients each; probes with NCBI gene ids), each gene labelled as today's data
label it: the probe's NCBI id carried to today's gene (NCBI's gene_history) and written by today's approved symbol;
several probes of one gene: the one of largest variance (genefu's rule for its mapping). The signature: genefu's
`pam50.robust` (its centroids under the published symbols, with its NCBI ids). The classifier, held fixed: genefu's
`intrinsic.cluster.predict` as its code states it for this model (each gene rescaled across patients to [-1, 1]
between its 2.5 % and 97.5 % quantiles, `std = "robust"`, `rescale.q = 0.05`; each patient's Spearman correlation with
each centroid over the genes joined; the subtype of the largest), reimplemented here so that one thing varies: which
data gene each centroid symbol is joined to.

The truth: genefu's own route (the signature's NCBI ids against the data's NCBI ids, both carried to today). Every
other route joins the centroid symbol to the data's symbol through its answer in `scores/<version>/lines.tsv.gz`
(collection `signature_pam50`). Per route: the genes joined, wrongly joined and lost, and per cohort the patients
whose call differs from the truth's call (Wilson interval) and Cohen's kappa. IDTrack's routes are scored on the
open half of the fold only where a gene's fold is sealed the gene is still joined (the classifier needs every gene),
and the report says how many of the joined genes are sealed.

Writes `scores/<version>/pam50_calls.tsv` (patient, cohort, route, call) and `scores/<version>/pam50_summary.tsv`.
"""
import argparse
import collections
import os

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.knowledge import paths as P
from idtrack_reproducibility.experiments.knowledge import score as S
from idtrack_reproducibility.harness.harness_lib import wilson

COHORTS = ("nkis", "vdxs")


def _rescale(x, q=0.05):
    lo, hi = np.nanquantile(x, q / 2, axis=0), np.nanquantile(x, 1 - q / 2, axis=0)
    return ((x - lo) / (hi - lo) - 0.5) * 2


def classify(data, centroids):
    """data: patients x genes (DataFrame), centroids: genes x subtypes; genes already joined (same index)."""
    x = _rescale(data.to_numpy(float))
    c = centroids.to_numpy(float)
    out = []
    for row in x:
        ok = np.isfinite(row)  # genefu: use="complete.obs"
        if ok.sum() <= 3:
            out.append("")
            continue
        rx = pd.Series(row[ok]).rank().to_numpy()
        rc = pd.DataFrame(c[ok]).rank().to_numpy()
        cor = [np.corrcoef(rx, rc[:, j])[0, 1] for j in range(rc.shape[1])]
        out.append(centroids.columns[int(np.nanargmax(cor))])
    return out


def kappa(a, b):
    a, b = np.asarray(a), np.asarray(b)
    po = (a == b).mean()
    labels = sorted(set(a) | set(b))
    pe = sum((a == lab).mean() * (b == lab).mean() for lab in labels)
    return (po - pe) / (1 - pe) if pe < 1 else 1.0


def cohort(name, hg, nc):
    a = pd.read_csv(P.tables("genefu", f"{name}_annot.tsv"), sep="\t", dtype=str, keep_default_na=False)
    d = pd.read_csv(P.tables("genefu", f"{name}_data.tsv"), sep="\t", index_col=0)
    probe_gene = {}
    for p, e in zip(a["probe"], a["EntrezGene.ID"]):
        g, _ = nc.carry(e) if e else (None, "")
        h = hg.by_entrez.get(g) if g else None
        if h:
            probe_gene[p] = h
    var = d.var(axis=0)
    best = {}
    for p, h in probe_gene.items():
        if p in d.columns and (h not in best or var[p] > var[best[h]]):
            best[h] = p
    return d, best  # best: hgnc id -> probe


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default="0.1.3")
    v = ap.parse_args(argv).version
    hg, nc = N.Hgnc(), N.Ncbi()
    cen = pd.read_csv(P.tables("genefu", "pam50.robust_centroids.tsv"), sep="\t", index_col=0)
    mp = pd.read_csv(P.tables("genefu", "pam50.robust_map.tsv"), sep="\t", dtype=str)
    truth = {}
    for s, e in zip(mp["probe.centroids"], mp["EntrezGene.ID"]):
        g, _ = nc.carry(e)
        truth[s] = hg.by_entrez.get(g) if g else None
    ln = pd.read_csv(P.scores(v, "lines.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
    ln = ln[ln["collection"] == "signature_pam50"].set_index("symbol")
    routes = ["truth"] + [r for r in S.ROUTES if r != "committee"]
    calls, summary = [], []
    for c in COHORTS:
        d, best = cohort(c, hg, nc)
        per_route = {}
        for route in routes:
            join = {}
            for s in cen.index:
                if route == "truth":
                    h = {truth[s]} if truth.get(s) else set()
                else:
                    ans = [x for x in ln.at[s, f"{route}_answer"].split("|") if x]
                    if route in S.ENSEMBL_ROUTES:
                        h = {hg.by_ensembl[x] for x in ans if x in hg.by_ensembl}
                    else:
                        h = S.to_hgnc_symbols(ans, hg)
                if len(h) == 1 and next(iter(h)) in best:
                    join[s] = next(iter(h))
            genes = sorted(join)
            data = d[[best[join[s]] for s in genes]]
            per_route[route] = (classify(data, cen.loc[genes]), join)
        t_calls, t_join = per_route["truth"]
        for route, (cl, join) in per_route.items():
            n = len(cl)
            k = sum(a != b for a, b in zip(cl, t_calls))
            lo, hi = wilson(k, n)
            wrong = sorted(s for s in join if truth.get(s) != join[s])
            lost = sorted(s for s in t_join if s not in join)
            sealed = sum(FO.fold(join[s]) == "sealed" for s in join)
            summary.append(dict(cohort=c, route=route, genes_joined=len(join), genes_in_truth=len(t_join),
                                lost="|".join(lost), wrongly_joined="|".join(wrong), sealed_genes_joined=sealed,
                                patients=n, reassigned=k, reassigned_share=k / n, lo=lo, hi=hi,
                                kappa=kappa(cl, t_calls)))
            calls += [dict(patient=p, cohort=c, route=route, call=x) for p, x in zip(d.index, cl)]
    pd.DataFrame(calls).to_csv(P.scores(v, "pam50_calls.tsv"), sep="\t", index=False)
    s = pd.DataFrame(summary)
    s.to_csv(P.scores(v, "pam50_summary.tsv"), sep="\t", index=False, float_format="%.4g")
    print(s.to_string())


if __name__ == "__main__":
    main()
