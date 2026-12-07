"""Every route scored against the truth table, molecule by molecule (docs/experiments/recount.md, "Endpoints").

For a gene g of release a and a route's answer for it, each molecule that a assigns to g is, at b:

- `right`: the route answers one gene and b assigns the molecule to that gene;
- `another_gene`: the route answers one gene and b assigns the molecule to a different single gene;
- `placed_no_gene`: the route answers one gene and b assigns the molecule to several genes or to none (no
  relabelling can place it);
- `dropped_had_gene`: the route answers no gene, or several (`ambiguous`), and b assigns the molecule to one gene;
- `dropped_no_gene`: the route answers no gene, or several, and b assigns the molecule to several genes or none.

The endpoints are the molecule-weighted shares `right` and `another_gene` over all molecules a assigns to one gene (of
the called cells); co-primary with them, the genes detected in a tenth of cells (`DETECTED`) by their verdict: the
route's single answer is the ceiling's gene (`right`), another gene (`misplaced`), none or several (`lost`), or b gives
the gene's molecules to no single gene (`no_gene_at_b`). One rule scores every route: one answer is placed, none or
several is dropped. Every route is scored on the open half of the genes, the sealed half and both (`FOLDS`,
`fold.halves`: the sealed half leaves out the genes on the list of what was seen, and each row counts its judged genes,
`judged_units`, and the genes it left out, `left_out_seen`). `paired.tsv`: each route against each baseline
(`BASELINES`: the release-aware baseline, the two-line recipe, the exact joins), the paired difference on each half with
a 95 % interval from a bootstrap over genes. The rows of IDTrack's routes (`IDTRACK_PREFIX`) and of the composed routes
(`sealed`: the hybrids of an updater), and the pairs with either as route or baseline, on the sealed half and on both
lie in the sealed twins (`scores_<label>_sealed.tsv`, `paired_<label>_sealed.tsv`), and their genes' table of the sealed
half in `genes_<route>_sealed.tsv`; the published tables and `genes_<route>.tsv` hold their open half and every other
route on every half. The ceiling (`oracle`) answers, for each gene of a, the gene of b that receives most of its
molecules: no relabelling of a's matrix places more molecules right. Outputs in the truth folder: `scores.tsv` (one row
per route: molecules in each fate, the shares, genes in each fate, genes the route answers with several genes and
whether the right one is among them; per fold and part, `PARTS`; with a version label `scores_<label>.tsv`),
`kept_id_moved.tsv` (the class of ids kept while their molecules moved, with every route's verdict), `markers.tsv` (the
markers scored; the header alone where the vendor's analysis names none), `beyond_relabelling.tsv` (the genes only
counting again repairs) and `genes_<route>.tsv` (per gene of a: its molecules in each fate, the answer, b's top gene
and the class), the rows a reader looks at for the largest disagreements.
"""
import glob
import os

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.recount import routes as RO

DETECTED = 0.1  # "detected in a tenth of cells": the co-primary endpoint counts these genes
# Routes that are IDTrack's answers, and the routes the authors composed (`routes.ROUTE_SOURCES`: the hybrids of an
# updater): their rows of the held-out halves (`fold.held_out`) lie in the sealed twins; every other route, the
# instrument's own controls and baselines that read one source, is published on every half (`sealed`).
IDTRACK_PREFIX = "idtrack"
EXPERIMENT = "recount"  # the fold's list of what was seen (`fold.seen`) is read for this experiment's units
FOLDS = FO.HALVES
NO_GENE = ("several", "none", "unaligned")
# Rows of `scores.tsv` per part of the genes: `main` (the headline: genes outside the pseudoautosomal regions), `par`
# (the pseudoautosomal genes, rows of their own), `kept_id_moved` (genes whose id b keeps while their molecules moved
# to another id), `markers` (the vendor's cluster markers of the library).
PARTS = ("main", "par", "kept_id_moved", "markers")
FATES = ["right", "another_gene", "placed_no_gene", "dropped_had_gene", "dropped_no_gene"]


def oracle(t):
    g = t[~t["b"].isin(NO_GENE)].sort_values(["a_gene", "molecules", "b"], ascending=[True, False, True],
                                                         kind="mergesort")
    top = g.groupby("a_gene").head(1).set_index("a_gene")["b"]
    return {a: [top[a]] if a in top.index else [] for a in t["a_gene"].unique()}


def score_route(t, answers, classes=None):
    """Per gene of a (every gene with molecules): its molecules in each fate under the route's answers."""
    tot = t.groupby("a_gene")["molecules"].sum()
    single = t[~t["b"].isin(NO_GENE)]
    nogene = t[t["b"].isin(NO_GENE)].groupby("a_gene")["molecules"].sum().reindex(tot.index).fillna(0)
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
        for col in ("top_gene", "class", "cell_fraction", "fold", "region", "kept_id_moved"):
            if col in c:
                df[col] = c[col].reindex(df.index)
    if "fold" not in df:
        df["fold"] = [FO.fold(g) for g in df.index]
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
    for k in ("right", "lost", "misplaced", "no_gene_at_b"):
        row[f"verdict_{k}"] = int((df["gene_verdict"] == k).sum())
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


def part(df, name, markers=()):
    if name == "main":
        return df[df["region"].fillna("main") != "PAR"] if "region" in df else df
    if name == "par":
        return df[df["region"].fillna("main") == "PAR"] if "region" in df else df.iloc[:0]
    if name == "kept_id_moved":
        return df[df["kept_id_moved"].astype(str) == "True"] if "kept_id_moved" in df else df.iloc[:0]
    return df[df["a_gene"].isin(set(markers))]


def halves(df):
    """[(half, its rows, genes left out)] of a per-gene table (`fold.halves`; the unit is the gene of a)."""
    genes, folds = df["a_gene"].tolist(), df["fold"].tolist()
    out = FO.halves(range(len(df)), EXPERIMENT, lambda i: genes[i], lambda i: folds[i])
    return [(h, df.iloc[list(i)], n) for h, i, n in out]


def is_idtrack(route):
    return str(route).startswith(IDTRACK_PREFIX)


def sealed(route):
    """Whether a route's rows on a half held out lie in the sealed twins: IDTrack's or composed
    (`experiments/composed.py`, `routes.ROUTE_SOURCES`)."""
    return CO.sealed(RO.ROUTE_SOURCES, route)


def held(t, organism=None, col="fold", route="route"):
    """The rows of `t` that lie in the sealed twin: a sealed route (`sealed`; in a paired table, the route or its
    baseline) on a half held out (`fold.held_out`); `organism` is one organism, or a sequence of the rows' organisms."""
    if not len(t):
        return pd.Series(False, index=t.index, dtype=bool)
    orgs = [organism] * len(t) if organism is None or isinstance(organism, str) else list(organism)
    bases = t["baseline"] if "baseline" in t.columns else [""] * len(t)
    out = [CO.sealed_any(RO.ROUTE_SOURCES, r, b) and FO.held_out(h, o)
           for r, b, h, o in zip(t[route], bases, t[col], orgs)]
    return pd.Series(out, index=t.index, dtype=bool)


def write_twins(t, path, organism=None, col="fold", route="route"):
    """`t` into `path` (the open half of the sealed routes and every other route on every half) and its sealed twin
    beside it, `<name>_sealed.tsv` (the sealed routes on the halves held out, `held`), in the same columns."""
    h = held(t, organism, col, route)
    t[~h].to_csv(path, sep="\t", index=False)
    t[h].to_csv(path[:-4] + "_sealed.tsv", sep="\t", index=False)


def write(truth_dir, routes_dir, markers=None, label=None, organism=None):
    """Score every route of a pair; with `label`, IDTrack's routes of that version only, and the tables that hold them
    named by it (`scores_<label>.tsv`, `paired_<label>.tsv`, `kept_id_moved_<label>.tsv`), each summary beside its
    sealed twin. Returns every row of the scores, the twin's included."""
    sfx = f"_{label}" if label else ""
    t = pd.read_parquet(os.path.join(truth_dir, "table.parquet"))
    classes = pd.read_csv(os.path.join(truth_dir, "classes.tsv"), sep="\t", keep_default_na=False)
    classes["class"] = classes["class"].astype(str)
    routes = {}
    for p in sorted(glob.glob(os.path.join(routes_dir, "*.tsv"))):
        name = os.path.basename(p)[:-4]
        if name == "a_genes" or (label and is_idtrack(name) and not name.endswith(f"_{label}")):
            continue
        routes[name] = read_answers(p)
    routes["oracle"] = oracle(t)
    rows, per_gene = [], {}
    for name, ans in routes.items():
        df = score_route(t, ans, classes)
        per_gene[name] = df
        if sealed(name):
            # the genes' table of IDTrack's or a composed route's answers: the open half, the sealed half in its twin
            df[df["fold"] == "open"].to_csv(os.path.join(truth_dir, f"genes_{name}.tsv"), sep="\t", index=False)
            df[df["fold"] != "open"].to_csv(os.path.join(truth_dir, f"genes_{name}_sealed.tsv"), sep="\t",
                                            index=False)
        else:
            df.to_csv(os.path.join(truth_dir, f"genes_{name}.tsv"), sep="\t", index=False)
        for pt in PARTS:
            y = part(df, pt, markers or ())
            if not len(y) and pt != "main":
                continue
            for f, x, left in halves(y):
                rows.append(dict(fold=f, part=pt, **summarize(name, x), judged_units=FO.judged_units(
                    x["a_gene"], str), left_out_seen=left))
    out = pd.DataFrame(rows)
    write_twins(out, os.path.join(truth_dir, f"scores{sfx}.tsv"), organism)
    write_twins(paired({k: part(v, "main") for k, v in per_gene.items()}),
                os.path.join(truth_dir, f"paired{sfx}.tsv"), organism)
    # the class's table names each route's verdict: a sealed route's on the open half only (a case is of the open half)
    kept_moved(truth_dir, classes, {k: v[v["fold"] == "open"] if sealed(k) else v for k, v in per_gene.items()},
               t, sfx)
    # the markers scored, for every pair: none (the header alone) where the vendor's analysis names none
    pd.DataFrame([(g, ",".join(c)) for g, c in sorted((markers or {}).items())], columns=["gene", "clusters"]).to_csv(
        os.path.join(truth_dir, "markers.tsv"), sep="\t", index=False)
    beyond(truth_dir)
    return out


BASELINES = ("release_aware", "release_aware_tiers", "hybrid_hgnchelper", "hybrid_limma", "hybrid_exact_symbol",
             "exact_id", "exact_symbol")


def paired(per_gene, n_boot=2000, seed=20261130):
    """Paired differences on each half (`fold`: open, sealed, both): each route against each baseline, in the share of
    molecules placed right and placed on another gene, with a 95 % interval from a bootstrap over genes (the cluster
    within one library); each row counts its genes (`genes`, its judged units) and the genes left out as seen."""
    rng = np.random.default_rng(seed)
    rows = []
    names = [n for n in per_gene if n not in BASELINES]
    for f in FOLDS:
        for base in BASELINES:
            if base not in per_gene:
                continue
            b, left = {h: (x, n) for h, x, n in halves(per_gene[base])}[f]
            b = b.set_index("a_gene")
            idx = None
            for name in names + [x for x in BASELINES if x != base and x in per_gene]:
                r = per_gene[name].set_index("a_gene").reindex(b.index)
                m = b["molecules"].to_numpy(dtype=float)
                if not len(m) or m.sum() == 0:
                    continue
                if idx is None:
                    idx = rng.integers(0, len(m), size=(n_boot, len(m)))
                for k in ("right", "another_gene"):
                    d = r[k].fillna(0).to_numpy(dtype=float) - b[k].to_numpy(dtype=float)
                    est = d.sum() / m.sum()
                    boot = d[idx].sum(axis=1) / m[idx].sum(axis=1)
                    lo, hi = np.percentile(boot, [2.5, 97.5])
                    rows.append((f, name, base, k, est, lo, hi, int((d != 0).sum()), int(len(d)), int(len(d)), left))
    return pd.DataFrame(rows, columns=PAIRED_COLUMNS)


PAIRED_COLUMNS = ["fold", "route", "baseline", "endpoint", "difference", "low", "high", "genes_differing", "genes",
                  "judged_units", "left_out_seen"]


def kept_moved(truth_dir, classes, per_gene, t=None, sfx=""):
    """`kept_id_moved.tsv`: every gene of the class (its id is listed at b, its molecules went to another id), with the
    molecules' evidence (its molecules, the successor's share, the share its own id keeps) and each route's answer
    and verdict (a sealed route's on the open half only), most counted first."""
    if "kept_id_moved" not in classes:
        return None
    c = classes[classes["kept_id_moved"].astype(str) == "True"].set_index("a_gene")
    cols = [x for x in ("molecules", "cell_fraction", "top_gene", "top_share", "own_id_share", "a_biotype",
                        "top_biotype", "region", "fold") if x in c]
    out = c[cols].copy()
    out["successor_molecules"] = (out["molecules"] * out["top_share"]).round().astype(int)
    if t is not None:
        own = t[t["a_gene"] == t["b"]].set_index("a_gene")["molecules"]
        out["own_id_molecules"] = out.index.map(own).fillna(0).astype(int)
    for name, df in per_gene.items():
        d = df.set_index("a_gene").reindex(out.index)
        out[f"{name}_answer"] = d["answers"]
        out[f"{name}_verdict"] = d["gene_verdict"]
    out.sort_values("molecules", ascending=False).to_csv(os.path.join(truth_dir, f"kept_id_moved{sfx}.tsv"), sep="\t")
    return out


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
