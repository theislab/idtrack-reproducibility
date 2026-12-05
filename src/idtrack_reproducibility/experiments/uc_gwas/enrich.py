"""The end-to-end demonstration: a trait gene-set library made from the catalogue's reported genes, used as published,
and the same library with its genes read right.

Usage: python -m idtrack_reproducibility.experiments.uc_gwas.enrich [--version 0.1.3]

Enrichr's library `GWAS_Catalog_2019` (fetched once, `raw/enrichr_GWAS_Catalog_2019.txt`) holds one gene set per
trait of the catalogue, its members the reported genes as the catalogue writes them, in upper case. A user asks it
with a list of today's symbols; a member that is no symbol of today is never hit. The experiment

1. maps each member of a trait's set to the catalogue's units of that trait (the trait's name, letter case ignored;
   the member as the unit's string in upper case): a member mapped to a unit carries that unit's lead variants (the
   truth of place) and each route's answer;
2. builds four versions of the library: `published` (the members as written), and the members re-read by
   `committee`, `composite` and `idtrack_date`, each answer written as today's approved symbol of its gene (through the
   committee's Ensembl column; an answered gene without a symbol keeps its Ensembl id, which no symbol query hits). A
   member is re-read only where a route gives one gene for it; a tie or no answer keeps it as written. **Only units
   that are not held out are read again**: a member that maps only to held-out units is kept as written in every
   version, so that no answer of IDTrack on the sealed half is used;
3. asks every version with the same queries, the gene sets of today's MSigDB (2026.2: the hallmark and Reactome
   collections, today's symbols), by the library's own test (Fisher's exact test of over-representation, one-sided;
   Benjamini-Hochberg over the terms that share a gene with the query, the terms the tool lists; a pair significant
   at q < 0.05 with at least two genes shared;
   the universe: every gene of any version or query);
4. counts the (query, trait) pairs each version finds, gained and lost against the published library and against the
   composite, and judges every gained pair by the re-read members the query hits: `gained_by_nearest` (one of them is
   on or nearest to its lead variant), `gained_by_within_1mb`, `gained_by_far` (they are all far from it, or have no
   place), `gained_without_reread_hit` (the query hits no re-read member: the pair is gained through the set's size or
   through the correction for the other traits).

Writes `scores/<version>/enrich/members.tsv.gz` (per member: its trait, its units, each version's gene and its place),
`terms.tsv` (per trait: members, members no symbol of today, members re-read by each version), `pairs.tsv.gz` (every
pair significant in some version: overlap, p and q per version) and `summary.tsv`.
"""
import argparse
import collections
import os

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.special import gammaln
from scipy.stats import hypergeom

from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.uc_gwas import paths as P

LIBRARY = "enrichr_GWAS_Catalog_2019.txt"
MSIGDB = "msigdb.v2026.2.Hs.symbols.gmt"  # the knowledge store's copy
QUERY_PREFIXES = ("HALLMARK_", "REACTOME_")
VERSIONS = ("published", "committee", "composite", "idtrack_date")
Q_MAX, MIN_OVERLAP = 0.05, 2


def library(path=None):
    terms = {}
    for line in open(path or P.raw(LIBRARY)):
        f = line.rstrip("\n").split("\t")
        terms[f[0]] = list(dict.fromkeys(x.strip().upper() for x in f[2:] if x.strip()))
    return terms


def queries(path=None):
    out = {}
    for line in open(path or P.knowledge_raw(MSIGDB)):
        f = line.rstrip("\n").split("\t")
        if f[0].startswith(QUERY_PREFIXES):
            out[f[0]] = sorted({x.upper() for x in f[2:] if x})
    return out


def symbols_of(hg, h_target):
    """Ensembl gene id of the target -> today's approved symbol (upper case), by the committee's Ensembl column."""
    out = {}
    for t in (hg, h_target):
        for e, h in t.by_ensembl.items():
            if e not in out and h in hg.symbol:
                out[e] = hg.symbol[h].upper()
    return out


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1.0)
    return out


def test(lib, qs, universe):
    """{(query, term): (overlap, p, q)} of the pairs with an overlap of at least MIN_OVERLAP."""
    genes = {g: i for i, g in enumerate(sorted(universe))}
    tn, qn = list(lib), list(qs)

    def mat(sets):
        rows, cols = [], []
        for i, s in enumerate(sets):
            for g in s:
                rows.append(i)
                cols.append(genes[g])
        return sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(sets), len(genes)))

    L = mat([lib[t] for t in tn])
    Q = mat([qs[q] for q in qn])
    ov = (Q @ L.T).toarray()
    K = np.asarray(L.sum(1)).ravel()
    n = np.asarray(Q.sum(1)).ravel()
    M = len(genes)
    out = {}
    for i, q in enumerate(qn):
        hit = np.nonzero(ov[i] >= 1)[0]  # the terms a query shares a gene with: the terms the tool lists
        if not len(hit):
            continue
        p = np.ones(len(hit))
        one = ov[i, hit] == 1  # P(X >= 1) = 1 - P(X = 0), in closed form
        Kh = K[hit]
        p[one] = -np.expm1(gammaln(M - Kh[one] + 1) - gammaln(M - Kh[one] - n[i] + 1) - gammaln(M + 1)
                           + gammaln(M - n[i] + 1))
        many = ~one
        if many.any():
            p[many] = hypergeom.sf(ov[i, hit[many]] - 1, M, Kh[many], n[i])
        qq = bh(p)
        for k, j in enumerate(hit):
            if ov[i, j] >= MIN_OVERLAP:
                out[(q, tn[j])] = (int(ov[i, j]), float(p[k]), float(qq[k]))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default="0.1.3")
    a = ap.parse_args(argv)
    hg, h_target = N.Hgnc(), N.Hgnc(P.hgnc_target())
    sym = symbols_of(hg, h_target)
    lines = pd.read_csv(P.scores(a.version, "lines.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
    lines = lines[lines["held_out"] == "0"]
    by_trait = collections.defaultdict(list)
    for r in lines.itertuples(index=False):
        for t in r.traits.split("|"):
            by_trait[(t.lower(), r.string.upper())].append(r)
    lib = library()
    today = {x.upper() for x in hg.approved}
    rows, versions = [], {v: {} for v in VERSIONS}
    for term, members in lib.items():
        for v in VERSIONS:
            versions[v][term] = []
        for m in members:
            us = by_trait.get((term.lower(), m), [])
            rec = dict(term=term, member=m, units=len(us), pmids="|".join(sorted({u.pmid for u in us})),
                       today=int(m in today))
            versions["published"][term].append(m)
            for v in VERSIONS[1:]:
                ans = {x for u in us for x in getattr(u, v).split("|") if x}
                places = {getattr(u, f"{v}_place") for u in us}
                if len(ans) == 1:
                    e = next(iter(ans))
                    g = sym.get(e, e)
                    best = "on" if "on" in places else "nearest" if "nearest" in places else "near" if "near" in places else "far" if "far" in places else "no_place"
                else:
                    g, best = m, ("tie" if ans else "none")
                versions[v][term].append(g)
                rec[v], rec[f"{v}_place"], rec[f"{v}_changed"] = g, best, int(g != m)
            rows.append(rec)
    out = P.scores(a.version, "enrich")
    os.makedirs(out, exist_ok=True)
    mem = pd.DataFrame(rows)
    mem.to_csv(os.path.join(out, "members.tsv.gz"), sep="\t", index=False)
    terms = []
    for term, d in mem.groupby("term", sort=False):
        rec = dict(term=term, members=len(d), not_a_symbol_today=int((d["today"] == 0).sum()))
        for v in VERSIONS[1:]:
            rec[f"reread_{v}"] = int(d[f"{v}_changed"].sum())
        terms.append(rec)
    pd.DataFrame(terms).to_csv(os.path.join(out, "terms.tsv"), sep="\t", index=False)
    qs = queries()
    for v in VERSIONS:
        versions[v] = {t: sorted(set(g)) for t, g in versions[v].items()}
    universe = set().union(*(set(q) for q in qs.values()), *(set(g) for v in VERSIONS for g in versions[v].values()))
    res = {v: test(versions[v], qs, universe) for v in VERSIONS}
    keys = set().union(*({k for k, x in res[v].items() if x[2] < Q_MAX} for v in VERSIONS))
    pr = []
    for q, t in sorted(keys):
        rec = dict(query=q, term=t)
        for v in VERSIONS:
            ov, p, qq = res[v].get((q, t), (0, 1.0, 1.0))
            rec[f"{v}_overlap"], rec[f"{v}_p"], rec[f"{v}_q"], rec[f"{v}_sig"] = ov, p, qq, int(qq < Q_MAX)
        pr.append(rec)
    pairs = pd.DataFrame(pr)
    pairs.to_csv(os.path.join(out, "pairs.tsv.gz"), sep="\t", index=False, float_format="%.6g")
    # judge each gained pair by the members that the version re-read and that the query hits
    qset = {q: set(g) for q, g in qs.items()}
    mem_by_term = {t: d for t, d in mem.groupby("term", sort=False)}
    summ = []
    for v in VERSIONS[1:]:
        for ref in ("published", "composite"):
            if v == ref:
                continue
            g = pairs[(pairs[f"{v}_sig"] == 1) & (pairs[f"{ref}_sig"] == 0)]
            lost = pairs[(pairs[f"{v}_sig"] == 0) & (pairs[f"{ref}_sig"] == 1)]
            support = collections.Counter()
            for q, t in zip(g["query"], g["term"]):
                d = mem_by_term[t]
                was = d["member"] if ref == "published" else d[ref]
                hit = d[(d[v] != was) & d[v].isin(qset[q])]
                cls = set(hit[f"{v}_place"])
                support["nearest" if cls & {"on", "nearest"} else "within_1mb" if "near" in cls else
                        "far" if "far" in cls else "no_reread_hit"] += 1
            summ.append(dict(version=v, against=ref, significant=int(pairs[f"{v}_sig"].sum()),
                             significant_against=int(pairs[f"{ref}_sig"].sum()), gained=len(g), lost=len(lost),
                             gained_terms=g["term"].nunique(), lost_terms=lost["term"].nunique(),
                             gained_by_nearest=support["nearest"], gained_by_within_1mb=support["within_1mb"],
                             gained_by_far=support["far"], gained_without_reread_hit=support["no_reread_hit"]))
    pd.DataFrame(summ).to_csv(os.path.join(out, "summary.tsv"), sep="\t", index=False)
    print(pd.DataFrame(summ).to_string())


if __name__ == "__main__":
    main()
