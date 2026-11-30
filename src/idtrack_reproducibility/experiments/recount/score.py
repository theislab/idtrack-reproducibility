"""Every route scored against the truth table, molecule by molecule (docs/experiments/recount.md, "Endpoints").

For a gene g of release a and a route's answer for it, each molecule that a assigns to g is, at b:

- `right`: the route answers one gene and b assigns the molecule to that gene;
- `another_gene`: the route answers one gene and b assigns the molecule to a different single gene;
- `placed_no_gene`: the route answers one gene and b assigns the molecule to several genes or to none (no
  relabelling can place it);
- `dropped_had_gene`: the route answers no gene, or several (`ambiguous`), and b assigns the molecule to one gene;
- `dropped_no_gene`: the route answers no gene, or several, and b assigns the molecule to several genes or none.

The endpoints are the molecule-weighted shares `right` and `another_gene` over all molecules a assigns to one gene
(of the called cells); co-primary with them, the genes detected in a tenth of cells (`DETECTED`) by their verdict:
the route's single answer is the ceiling's gene (`right`), another gene (`misplaced`), none or several (`lost`), or b
gives the gene's molecules to no single gene (`no_gene_at_b`). One rule scores every route: one answer is placed, none
or several is dropped. IDTrack's routes (`IDTRACK_PREFIX`) are scored on the open half of the genes only
(`truth.fold`); the others on the open half and on both. `paired.tsv`: each route against each baseline
(`BASELINES`: the release-aware baseline, the two-line recipe, the exact joins), the paired difference on the open
half with a 95 % interval from a bootstrap over genes. The ceiling (`oracle`) answers, for each gene of a, the gene of b that receives most of its
molecules: no relabelling of a's matrix places more molecules right. Outputs in the truth folder: `scores.tsv` (one
row per route: molecules in each fate, the shares, genes in each fate, genes the route answers with several genes and
whether the right one is among them), `beyond_relabelling.tsv` (the genes only counting again repairs) and
`genes_<route>.tsv` (per gene of a: its molecules in each fate, the answer,
b's top gene and the class), the rows a reader looks at for the largest disagreements.
"""
import glob
import os

import numpy as np
import pandas as pd

DETECTED = 0.1  # "detected in a tenth of cells": the co-primary endpoint counts these genes
# Routes that are IDTrack's answers: scored on the open half of the genes only until the package is frozen
# (`truth.fold`); every other route, the instrument's own controls and baselines, on both halves.
IDTRACK_PREFIX = "idtrack"
FOLDS = ("open", "both")
FATES = ["right", "another_gene", "placed_no_gene", "dropped_had_gene", "dropped_no_gene"]


def oracle(t):
    g = t[~t["b"].isin(["several", "none"])].sort_values(["a_gene", "molecules", "b"], ascending=[True, False, True],
                                                         kind="mergesort")
    top = g.groupby("a_gene").head(1).set_index("a_gene")["b"]
    return {a: [top[a]] if a in top.index else [] for a in t["a_gene"].unique()}


def score_route(t, answers, classes=None):
    """Per gene of a (every gene with molecules): its molecules in each fate under the route's answers."""
    tot = t.groupby("a_gene")["molecules"].sum()
    single = t[~t["b"].isin(["several", "none"])]
    nogene = t[t["b"].isin(["several", "none"])].groupby("a_gene")["molecules"].sum().reindex(tot.index).fillna(0)
    hasgene = single.groupby("a_gene")["molecules"].sum().reindex(tot.index).fillna(0)
    ans = pd.Series({g: answers.get(g, []) for g in tot.index}, dtype=object)
    one = ans.map(len) == 1
    target = ans.map(lambda v: v[0] if len(v) == 1 else None)
    hit = single.assign(target=single["a_gene"].map(target))
    right = hit[hit["b"] == hit["target"]].groupby("a_gene")["molecules"].sum().reindex(tot.index).fillna(0)
    df = pd.DataFrame(index=tot.index)
    df["molecules"] = tot
    df["answers"] = ans.map(";".join)
    df["n_answers"] = ans.map(len)
    df["right"] = np.where(one, right, 0)
    df["another_gene"] = np.where(one, hasgene - right, 0)
    df["placed_no_gene"] = np.where(one, nogene, 0)
    df["dropped_had_gene"] = np.where(one, 0, hasgene)
    df["dropped_no_gene"] = np.where(one, 0, nogene)
    if (ans.map(len) > 1).any():
        top = oracle(t)
        df["ambiguous_has_top"] = [len(v) > 1 and bool(top.get(g)) and top[g][0] in v for g, v in ans.items()]
    else:
        df["ambiguous_has_top"] = False
    if classes is not None:
        c = classes.set_index("a_gene")
        for col in ("top_gene", "class", "cell_fraction", "fold"):
            if col in c:
                df[col] = c[col].reindex(df.index)
    if "fold" not in df:
        from idtrack_reproducibility.experiments.recount import truth as TR
        df["fold"] = [TR.fold(g) for g in df.index]
    # the gene-level verdict: the route's single answer is the ceiling's gene (`right`), another gene (`misplaced`),
    # or none or several (`lost`); `no_gene_at_b` where b gives the gene's molecules to no single gene at all
    top = df["top_gene"] if "top_gene" in df else pd.Series(oracle(t)).map(lambda v: v[0] if v else "")
    top = top.fillna("").astype(str)
    v = np.where(top == "", "no_gene_at_b", np.where(~one, "lost", np.where(df["answers"] == top, "right", "misplaced")))
    df["gene_verdict"] = v
    return df.reset_index()


def summarize(route, df):
    n = df["molecules"].sum()
    row = dict(route=route, molecules=int(n), genes=int(len(df)))
    for f in FATES:
        row[f] = int(df[f].sum())
        row[f"{f}_share"] = float(df[f].sum() / n) if n else 0.0
    row["genes_answered_one"] = int((df["n_answers"] == 1).sum())
    row["genes_answered_none"] = int((df["n_answers"] == 0).sum())
    row["genes_answered_several"] = int((df["n_answers"] > 1).sum())
    row["genes_several_with_top"] = int(df["ambiguous_has_top"].sum())
    row["genes_with_another_gene"] = int((df["another_gene"] > 0).sum())
    row["genes_mostly_another_gene"] = int((df["another_gene"] > df["right"]).sum())
    if "cell_fraction" in df:
        d = df[df["cell_fraction"].fillna(0) >= DETECTED]
        row["detected_genes"] = int(len(d))
        for k in ("right", "lost", "misplaced", "no_gene_at_b"):
            row[f"detected_{k}"] = int((d["gene_verdict"] == k).sum())
    if "class" in df:
        j = df[df["class"].fillna("") != ""]
        row["judged_genes"] = int(len(j))
        row["judged_right_gene"] = int(((j["n_answers"] == 1) & (j["answers"] == j["top_gene"]) &
                                        (j["class"] == "one_gene")).sum())
        row["judged_one_gene"] = int((j["class"] == "one_gene").sum())
    return row


def read_answers(path):
    r = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    return {g: [x for x in a.split(";") if x] for g, a in zip(r["a_gene"], r["answers"])}


def write(truth_dir, routes_dir):
    t = pd.read_parquet(os.path.join(truth_dir, "table.parquet"))
    classes = pd.read_csv(os.path.join(truth_dir, "classes.tsv"), sep="\t", keep_default_na=False)
    classes["class"] = classes["class"].astype(str)
    routes = {}
    for p in sorted(glob.glob(os.path.join(routes_dir, "*.tsv"))):
        name = os.path.basename(p)[:-4]
        if name != "a_genes":
            routes[name] = read_answers(p)
    routes["oracle"] = oracle(t)
    rows, per_gene = [], {}
    for name, ans in routes.items():
        df = score_route(t, ans, classes)
        if name.startswith(IDTRACK_PREFIX):
            df = df[df["fold"] == "open"]
        df.to_csv(os.path.join(truth_dir, f"genes_{name}.tsv"), sep="\t", index=False)
        per_gene[name] = df
        for f in FOLDS:
            if f == "both" and name.startswith(IDTRACK_PREFIX):
                continue
            row = summarize(name, df if f == "both" else df[df["fold"] == "open"])
            rows.append(dict(fold=f, **row))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(truth_dir, "scores.tsv"), sep="\t", index=False)
    paired(per_gene).to_csv(os.path.join(truth_dir, "paired.tsv"), sep="\t", index=False)
    beyond(truth_dir)
    return out


BASELINES = ("release_aware", "release_aware_tiers", "hybrid_hgnchelper", "hybrid_limma", "hybrid_exact_symbol",
             "exact_id", "exact_symbol")


def paired(per_gene, n_boot=2000, seed=20261130):
    """Paired differences on the open half: each route against each baseline, in the share of molecules placed right
    and placed on another gene, with a 95 % interval from a bootstrap over genes (the cluster within one library)."""
    rng = np.random.default_rng(seed)
    rows = []
    names = [n for n in per_gene if n not in BASELINES]
    for base in BASELINES:
        if base not in per_gene:
            continue
        b = per_gene[base]
        b = b[b["fold"] == "open"].set_index("a_gene")
        idx = None
        for name in names + [x for x in BASELINES if x != base and x in per_gene]:
            r = per_gene[name]
            r = r[r["fold"] == "open"].set_index("a_gene").reindex(b.index)
            m = b["molecules"].to_numpy(dtype=float)
            if idx is None:
                idx = rng.integers(0, len(m), size=(n_boot, len(m)))
            for k in ("right", "another_gene"):
                d = r[k].fillna(0).to_numpy(dtype=float) - b[k].to_numpy(dtype=float)
                est = d.sum() / m.sum()
                boot = d[idx].sum(axis=1) / m[idx].sum(axis=1)
                lo, hi = np.percentile(boot, [2.5, 97.5])
                rows.append(dict(route=name, baseline=base, endpoint=k, difference=est, low=lo, high=hi,
                                 genes_differing=int((d != 0).sum()), genes=int(len(d))))
    return pd.DataFrame(rows)


def beyond(truth_dir):
    """`beyond_relabelling.tsv`: the genes whose molecules no relabelling of a's matrix places right (the ceiling's
    misses: molecules that b gives to another gene than the ceiling's, to several genes or to none), most first. Only
    counting again repairs them: the gene model changed, not only its name."""
    o = pd.read_csv(os.path.join(truth_dir, "genes_oracle.tsv"), sep="\t", keep_default_na=False)
    o["beyond"] = o["molecules"] - o["right"]
    o = o[o["beyond"] > 0].sort_values("beyond", ascending=False)
    o[["a_gene", "molecules", "right", "beyond", "another_gene", "placed_no_gene", "dropped_no_gene", "answers",
       "class"]].to_csv(os.path.join(truth_dir, "beyond_relabelling.tsv"), sep="\t", index=False)
    return o
