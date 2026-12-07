"""PAM50 subtype calls on genefu's two public cohorts, with only the join of the signature to the data varied.

Usage: python -m idtrack_reproducibility.experiments.knowledge.signatures --version <label>

The data: genefu's `nkis` and `vdxs` (150 patients each; probes with NCBI gene ids), each gene labelled as today's data
label it: the probe's NCBI id carried to today's gene (NCBI's gene_history) and written by today's approved symbol;
several probes of one gene: the one of largest variance (genefu's rule for its mapping). The signature: genefu's
`pam50.robust` (its centroids under the published symbols, with its NCBI ids). The classifier, held fixed: genefu's
`intrinsic.cluster.predict` as its code states it for this model (each gene rescaled across patients to [-1, 1]
between its 2.5 % and 97.5 % quantiles, `std = "robust"`, `rescale.q = 0.05`; each patient's Spearman correlation with
each centroid over the genes joined; the subtype of the largest), reimplemented here so that one thing varies: which
data gene each centroid symbol is joined to.

The truth: genefu's own route (the signature's NCBI ids against the data's NCBI ids, both carried to today). Every
other route joins the centroid symbol to the data's symbol through its answer in `scores/<label>/lines.tsv.gz`
(collection `signature_pam50`), read as `score` reads it: a returned symbol through today's approved symbols, an
Ensembl gene id through the committee's Ensembl column of its file dated first after the target release
(`score.hgnc_target`), never through today's file, which names some genes by ids made after the target. Per route:
the genes joined, wrongly joined and lost, and per cohort the patients whose call differs from the truth's call
(Wilson interval) and Cohen's kappa.

**The fold** (the unit's, as `score` writes it in `lines.tsv.gz`): the classifier needs every gene, so each route is
run for each half of the fold (`fold.halves` over the centroid genes: the open half, the sealed half without the genes
seen, both): on the genes of the half a route joins by its own answer, and every other centroid gene (of the other
half, or seen) it joins as the truth joins it, unread (`joined_as_truth`). So a half's calls differ from the truth's
by what the route does on that half's genes alone, and every route of one half is compared on the same genes.
`genes_in_half` and `seen_left_out` count the half's centroid genes and the seen genes left out.

Writes `scores/<label>/pam50_calls.tsv` (patient, cohort, route, half, call) and `scores/<label>/pam50_summary.tsv`
(per cohort, route and half); their sealed twins `pam50_calls_sealed.tsv` and `pam50_summary_sealed.tsv` hold the
sealed half and both of IDTrack's routes and of the composed `two_line`, and of every route compared with them
(`experiments/sealed_twin.py`).
"""
import argparse
import collections
import os

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as ST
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


def route_join(route, symbols, ln, truth, best, hg, h_target, own=None):
    """({centroid symbol: the data's gene (HGNC id) it is joined to}, the genes joined as the truth joins them) of one
    route: the truth's NCBI id, or the route's answer where it names one gene the data holds; a symbol is read through
    today's committee file `hg`, an Ensembl id through the target's, `h_target` (module docstring). A gene outside
    `own` (the genes of the half read; default every gene) is joined as the truth joins it."""
    join, as_truth = {}, 0
    for s in symbols:
        if route == "truth" or (own is not None and s not in own):
            h = {truth[s]} if truth.get(s) else set()
            as_truth += route != "truth"
        else:
            ans = [x for x in ln.at[s, f"{route}_answer"].split("|") if x]
            if route in S.ENSEMBL_ROUTES:
                h = {h_target.by_ensembl[x] for x in ans if x in h_target.by_ensembl}
            else:
                h = S.to_hgnc_symbols(ans, hg)
        if len(h) == 1 and next(iter(h)) in best:
            join[s] = next(iter(h))
    return join, as_truth


def gene_halves(symbols, ln):
    """[(half, its centroid symbols, seen genes left out)] by `fold.halves` over the centroid genes the lines hold,
    each by its unit (the truth's committee identifier, else the second identifier)."""
    held = [x for x in symbols if x in ln.index]
    unit = {x: (ln.at[x, "truth"] or ln.at[x, "second"]) for x in held}
    return [(h, set(rows), left) for h, rows, left in FO.halves(held, S.EXPERIMENT, unit.get,
                                                                 lambda x: ln.at[x, "fold"])]


def run(cen, ln, truth, cohorts, hg, h_target):
    """(calls, summary) of every route and half on each cohort ({name: (data, best)}); `hg` today's committee file,
    `h_target` the target's (`route_join`)."""
    routes = ["truth"] + [r for r in S.ROUTES if r != "committee"]
    halves = gene_halves(cen.index, ln)
    calls, summary = [], []
    for c, (d, best) in cohorts.items():
        t_join, _ = route_join("truth", cen.index, ln, truth, best, hg, h_target)
        t_genes = sorted(t_join)
        t_calls = classify(d[[best[t_join[s]] for s in t_genes]], cen.loc[t_genes])
        for half, own, left in halves:
            for route in routes:
                join, as_truth = route_join(route, cen.index, ln, truth, best, hg, h_target, own)
                genes = sorted(join)
                cl = classify(d[[best[join[s]] for s in genes]], cen.loc[genes])
                n = len(cl)
                k = sum(a != b for a, b in zip(cl, t_calls))
                lo, hi = wilson(k, n)
                wrong = sorted(s for s in join if truth.get(s) != join[s])
                lost = sorted(s for s in t_join if s not in join)
                summary.append(dict(cohort=c, route=route, fold=half, genes_in_half=len(own), seen_left_out=left,
                                    genes_joined=len(join), genes_in_truth=len(t_join), lost="|".join(lost),
                                    wrongly_joined="|".join(wrong), joined_as_truth=as_truth, patients=n,
                                    reassigned=k, reassigned_share=k / n if n else float("nan"), lo=lo, hi=hi,
                                    kappa=kappa(cl, t_calls)))
                calls += [dict(patient=p, cohort=c, route=route, fold=half, call=x) for p, x in zip(d.index, cl)]
    return pd.DataFrame(calls), pd.DataFrame(summary)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", required=True)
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
    calls, summary = run(cen, ln, truth, {c: cohort(c, hg, nc) for c in COHORTS}, hg, S.hgnc_target())
    S.write_halves(calls, P.scores(v, "pam50_calls.tsv"), "%.4g")
    published = S.write_halves(summary, P.scores(v, "pam50_summary.tsv"), "%.4g")
    print(published[published.fold == "open"].to_string())


if __name__ == "__main__":
    main()
