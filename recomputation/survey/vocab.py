"""Independent recomputation of the vocabularies experiment's dating and validation from the lists' tokens and the
truth store's gene tables (docs/experiments/vocabularies.md, "What it measures" 2 and 3; design.toml's rules).

Usage: python vocab.py
Reads (data root): experiments/vocabularies/derived/lists/<list_id>.tsv.gz and truth/<organism>/gtf/{genes,tx}_<release>.tsv.gz;
(repository) results/experiments/vocabularies/derived/scores/table.tsv and
src/idtrack_reproducibility/experiments/vocabularies/roster.tsv.
Writes out/vocab_dating.tsv in the output folder (one row per list: its dating on the kind and basis the experiment's
table names) and out/vocab_dating_bases.tsv (every list read by gene id dated on both bases the document defines:
`all`, every sequence, and `primary`, the primary assembly only), and prints each list's dating.
"""
import collections
import csv
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd

from common import DATA, REPO, out_folder

R = str(DATA)
V = R + "/experiments/vocabularies/derived"
OUT = str(out_folder("survey") / "out")
REPO = str(REPO)
CLONE = [re.compile(r"^[A-Z]{1,2}\d{5,6}\.\d+$"),
         re.compile(r"^(RP\d+|CT[ABCD]|CTC|CTD|XX|LL\d+NC\d+|GS1|KB|AC\d+|RP\d+)-[0-9A-Z.]+$")]
TOL, NEAR, DATED = 0.001, 0.995, 3


def presence(org):
    folder = f"{R}/truth/{org}/gtf"
    rels = sorted(int(f[6:-7]) for f in os.listdir(folder) if f.startswith("genes_") and int(f[6:-7]) <= 116)
    P = {k: collections.defaultdict(set) for k in ("gene_id", "gene_id_p", "vid", "vid_p", "symbol", "protein_id")}
    for r in rels:
        with gzip.open(f"{folder}/genes_{r}.tsv.gz", "rt") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                g = row["gene_id"]
                P["gene_id"][g].add(r)
                v = f"{g}.{row['gene_version']}" if row["gene_version"] else None
                if v:
                    P["vid"][v].add(r)
                sq = row["seqname"]
                prim = bool(re.match(r"^(\d+|X|Y|MT)$", sq)) or sq.startswith(("GL", "KI", "JH")) or "_random" in sq \
                    or "Un" in sq
                if prim:
                    P["gene_id_p"][g].add(r)
                    if v:
                        P["vid_p"][v].add(r)
                if row["gene_name"]:
                    P["symbol"][row["gene_name"]].add(r)
        tx = f"{folder}/tx_{r}.tsv.gz"
        if os.path.exists(tx):
            with gzip.open(tx, "rt") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    if row.get("protein_id"):
                        P["protein_id"][row["protein_id"]].add(r)
    return rels, P


def date(tokens, pres, rels):
    toks = list(dict.fromkeys(tokens))
    n = len(toks)
    sets = [pres.get(t, set()) for t in toks]
    found = [s for s in sets if s]
    counts = {r: 0 for r in rels}
    for s in found:
        for r in s:
            if r in counts:
                counts[r] += 1
    best = max(counts.values()) if counts else 0
    best_rels = [r for r in rels if counts[r] == best]
    rng = [r for r in rels if counts[r] >= best * (1 - TOL)]
    nf = len(found)
    # union of two releases
    ri = {r: i for i, r in enumerate(rels)}
    M = np.zeros((nf, len(rels)), dtype=bool)
    for i, s in enumerate(found):
        for r in s:
            if r in ri:
                M[i, ri[r]] = True
    u2, u2_rels = 0, []
    if nf:
        for a in range(len(rels)):
            col = M[:, a]
            per = (M | col[:, None]).sum(axis=0)
            u = int(per.max())
            if u > u2:
                u2, u2_rels = u, [rels[a], rels[int(per.argmax())]]
    if nf and best == nf:
        fit = "whole"
    elif nf and best >= NEAR * nf:
        fit = "near"
    elif nf and u2 >= NEAR * nf:
        fit = "no_single"
    else:
        fit = "spread"
    return dict(n=n, found=nf, best=best, best_share=best / n if n else None, best_releases=best_rels,
                range=(min(rng), max(rng)) if rng else None, width=len(rng), fit=fit, union2=u2,
                union2_releases=sorted(set(u2_rels)), dated=len(rng) <= DATED)


def main():
    os.makedirs(OUT, exist_ok=True)
    table = pd.read_csv(f"{REPO}/results/experiments/vocabularies/derived/scores/table.tsv", sep="\t")
    roster = pd.read_csv(f"{REPO}/src/idtrack_reproducibility/experiments/vocabularies/roster.tsv", sep="\t")
    pres = {}
    rows = []
    bases = []
    for _, t in table.iterrows():
        lid = t["list_id"]
        path = f"{V}/lists/{lid}.tsv.gz"
        if not os.path.exists(path) or pd.isna(t["dated_kind"]):
            rows.append(dict(list_id=lid, status="no list"))
            continue
        tok = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        org = tok["organism"].mode()[0]
        if org not in pres:
            pres[org] = presence(org)
        rels, P = pres[org]
        kind, basis = t["dated_kind"], t["dated_basis"]
        if kind == "gene_id":
            vals = tok.loc[tok.kind == "gene_id", "token"].tolist()
            pmap = P["gene_id_p"] if basis == "primary" else P["gene_id"]
        elif kind == "gene_id_unversioned":
            vals = [x.split(".")[0] for x in tok.loc[tok.kind == "versioned_gene_id", "token"]]
            pmap = P["gene_id_p"] if basis == "primary" else P["gene_id"]
        elif kind == "symbol":
            vals = tok.loc[tok.kind == "symbol", "token"].tolist()
            if basis == "named":
                vals = [x for x in vals if not any(c.match(x) for c in CLONE)]
            pmap = P["symbol"]
        elif kind == "protein_id":
            vals = [x.split(".")[0] for x in tok.loc[tok.kind == "protein_id", "token"]]
            pmap = P["protein_id"]
        else:
            rows.append(dict(list_id=lid, status=f"kind {kind}"))
            continue
        if kind in ("gene_id", "gene_id_unversioned"):
            for b, pm in (("all", P["gene_id"]), ("primary", P["gene_id_p"])):
                e = date(vals, pm, rels)
                bases.append(dict(list_id=lid, kind=kind, basis=b, n=e["n"], found=e["found"], best=e["best"],
                                  best_share=e["best_share"], best_releases=" ".join(map(str, e["best_releases"])),
                                  range=f"{e['range'][0]}-{e['range'][1]}" if e["range"] else "", width=e["width"],
                                  fit=e["fit"], union2=e["union2"], union2_releases=" ".join(map(str, e["union2_releases"]))))
        d = date(vals, pmap, rels)
        rows.append(dict(list_id=lid, status="dated", kind=kind, basis=basis, n=d["n"], found=d["found"],
                         best=d["best"], best_releases=" ".join(map(str, d["best_releases"])),
                         range=f"{d['range'][0]}-{d['range'][1]}" if d["range"] else "", width=d["width"],
                         fit=d["fit"], dated=d["dated"], union2=d["union2"], newest=d["range"][1] if d["range"] else None,
                         stored_range=t["dated_range"], stored_fit=t["fit"]))
        print(rows[-1], flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT}/vocab_dating.tsv", sep="\t", index=False)
    pd.DataFrame(bases).to_csv(f"{OUT}/vocab_dating_bases.tsv", sep="\t", index=False)


if __name__ == "__main__":
    sys.exit(main())
