"""The truth table between two releases, from their molecule tables, and the classes of the older release's genes.

The molecules of the two releases are the same (one alignment); joined on the molecule, the molecules that release a
assigns to one gene g are counted by what release b assigns them to: one gene h, `several` genes, or `none`. The
table (`table.parquet`, long form): `a_gene`, `b` (a gene id, `several` or `none`), `molecules`. Only the molecules of
the called cells (`molecules.call_cells`) count, unless `cells` is None.

Classes (`classes.tsv`), for each gene of a with at least `min_molecules` molecules, by the thresholds of
`thresholds.toml` (published with its sha256 before any full run):

- `one_gene`: at least `one_gene_share` of its molecules go to one gene of b (that gene is the successor);
- `split`: two or more genes of b get at least `split_share` each;
- `nowhere`: at least `nowhere_share` are assigned to no gene at b;
- `mixed`: anything else.

A gene of b receives a molecule only when b assigns the molecule to that gene alone (`several` counts for no gene).
Each gene of a also carries `cells_detected` and `cell_fraction` (the called cells holding at least one of its
molecules: "detected in a tenth of cells" is `cell_fraction >= 0.1`), its biotype at a and its successor's at b
(where the gene tables are given), and its `fold` (`fold`): the sealed half of the genes is not used to judge IDTrack
until the package is frozen.
`summary.json`: the molecules of a by their fate at b (kept on the same gene id, another gene, several, none; and a's
own `several` and `none` molecules), the genes of a by molecules and by class.
"""
import hashlib
import json
import os
import tomllib

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from idtrack_reproducibility.experiments.recount import barcodes as BC

THRESHOLDS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "thresholds.toml")


FOLD_SALT = "idtrack-fold-2026-11-30:"


def fold(unit):
    """`open` or `sealed`: the half of the development data a unit (here the unversioned gene id of the older
    release) belongs to, by a salted hash fixed before any answer of IDTrack was scored on this experiment."""
    return "sealed" if int(hashlib.sha256((FOLD_SALT + unit).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"


def thresholds(path=THRESHOLDS):
    with open(path, "rb") as fh:
        t = tomllib.load(fh)["classes"]
    return t, hashlib.sha256(open(path, "rb").read()).hexdigest()


def _outcome(status, genes):
    return np.where(status == "one", genes, np.where(status == "several", "several", "none"))


def join(mol_a, mol_b, cell_index=None):
    """The molecules of the two tables, joined (they hold the same keys), with a's and b's outcome."""
    a = pq.read_table(mol_a, columns=["key", "status", "genes"]).to_pandas()
    b = pq.read_table(mol_b, columns=["key", "status", "genes"]).to_pandas()
    if len(a) != len(b):
        raise SystemExit(f"{mol_a} and {mol_b} hold {len(a)} and {len(b)} molecules: not of one alignment")
    m = a.merge(b, on="key", suffixes=("_a", "_b"), validate="one_to_one")
    if len(m) != len(a):
        raise SystemExit("the two molecule tables do not hold the same molecules")
    if cell_index is not None:
        cb, _ = BC.split_key(m["key"].to_numpy())
        m = m[np.isin(cb, cell_index)]
    m["a"] = _outcome(m["status_a"].to_numpy(), m["genes_a"].to_numpy())
    m["b"] = _outcome(m["status_b"].to_numpy(), m["genes_b"].to_numpy())
    return m


def table(m):
    """The long truth table: (a_gene, b, molecules) for the molecules a assigns to one gene."""
    one = m[m["status_a"] == "one"]
    t = one.groupby(["a", "b"], sort=True).size().rename("molecules").reset_index().rename(columns={"a": "a_gene"})
    return t


def detection(m):
    """Per gene of a: the cells holding at least one of its molecules, and their share of the cells of `m`."""
    one = m[m["status_a"] == "one"]
    cb, _ = BC.split_key(one["key"].to_numpy())
    n_cells = len(np.unique(BC.split_key(m["key"].to_numpy())[0]))
    det = pd.DataFrame({"a": one["a"].to_numpy(), "cb": cb}).drop_duplicates().groupby("a").size()
    return det.rename("cells_detected"), n_cells


def classes(t, th):
    """One row per gene of a: molecules, the top gene of b and its share, the shares of `several` and `none`, the
    number of genes of b at or above the split share, the class (empty below the floor)."""
    total = t.groupby("a_gene")["molecules"].sum().rename("molecules")
    genes = t[~t["b"].isin(["several", "none"])].copy()
    genes["share"] = genes["molecules"] / genes["a_gene"].map(total)
    genes = genes.sort_values(["a_gene", "molecules", "b"], ascending=[True, False, True], kind="mergesort")
    top = genes.groupby("a_gene").head(1).set_index("a_gene")
    second = genes.groupby("a_gene").nth(1).set_index("a_gene")
    out = pd.DataFrame(total)
    out["top_gene"] = top["b"]
    out["top_share"] = top["share"]
    out["second_gene"] = second["b"]
    out["second_share"] = second["share"]
    for k in ("several", "none"):
        s = t[t["b"] == k].set_index("a_gene")["molecules"]
        out[f"{k}_share"] = (s / total).reindex(out.index).fillna(0.0)
    out["top_share"] = out["top_share"].fillna(0.0)
    out["second_share"] = out["second_share"].fillna(0.0)
    out["n_split_genes"] = genes[genes["share"] >= th["split_share"]].groupby("a_gene").size().reindex(
        out.index).fillna(0).astype(int)
    cls = np.full(len(out), "", dtype=object)
    judged = out["molecules"].to_numpy() >= th["min_molecules"]
    cls[judged] = "mixed"
    cls[judged & (out["n_split_genes"].to_numpy() >= 2)] = "split"
    cls[judged & (out["none_share"].to_numpy() >= th["nowhere_share"])] = "nowhere"
    cls[judged & (out["top_share"].to_numpy() >= th["one_gene_share"])] = "one_gene"
    out["class"] = cls
    out["same_id"] = out["top_gene"] == out.index
    return out.reset_index()


def summary(m, t, cl, th, sha):
    one = m["status_a"] == "one"
    n = int(one.sum())
    fate = dict(
        kept_same_id=int((one & (m["b"] == m["a"])).sum()),
        another_gene=int((one & (m["status_b"] == "one") & (m["b"] != m["a"])).sum()),
        several=int((one & (m["status_b"] == "several")).sum()),
        none=int((one & (m["status_b"] == "none")).sum()))
    judged = cl[cl["class"] != ""]
    return dict(
        molecules=int(len(m)), molecules_a_one=n, molecules_a_several=int((m["status_a"] == "several").sum()),
        molecules_a_none=int((m["status_a"] == "none").sum()),
        fate_of_a_one=fate, fate_share={k: (v / n if n else 0.0) for k, v in fate.items()},
        genes_a_with_molecules=int(len(cl)), genes_a_judged=int(len(judged)),
        classes={k: int(v) for k, v in judged["class"].value_counts().items()},
        one_gene_same_id=int(((judged["class"] == "one_gene") & judged["same_id"]).sum()),
        one_gene_other_id=int(((judged["class"] == "one_gene") & ~judged["same_id"]).sum()),
        thresholds=th, thresholds_sha256=sha)


def write(mol_a, mol_b, cells_tsv, out, th_path=THRESHOLDS, genes_a=None, genes_b=None):
    th, sha = thresholds(th_path)
    cells = pd.read_csv(cells_tsv, sep="\t")["barcode_index"].to_numpy() if cells_tsv else None
    m = join(mol_a, mol_b, cells)
    t = table(m)
    cl = classes(t, th)
    det, n_cells = detection(m)
    cl["cells_detected"] = cl["a_gene"].map(det).fillna(0).astype(int)
    cl["cell_fraction"] = cl["cells_detected"] / max(n_cells, 1)
    if genes_a is not None:
        cl["a_biotype"] = cl["a_gene"].map(genes_a.set_index("gene_id")["gene_biotype"])
    if genes_b is not None:
        cl["top_biotype"] = cl["top_gene"].map(genes_b.set_index("gene_id")["gene_biotype"])
        cl["a_id_at_b"] = cl["a_gene"].isin(set(genes_b["gene_id"]))
    cl["fold"] = cl["a_gene"].map(fold)
    t["fold"] = t["a_gene"].map(fold)
    os.makedirs(out, exist_ok=True)
    t.to_parquet(os.path.join(out, "table.parquet"), index=False)
    cl.to_csv(os.path.join(out, "classes.tsv"), sep="\t", index=False)
    s = summary(m, t, cl, th, sha)
    s["cells"] = None if cells is None else int(len(cells))
    s["cells_with_molecules"] = int(n_cells)
    s["genes_detected_in_a_tenth_of_cells"] = int((cl["cell_fraction"] >= 0.1).sum())
    s["genes_a_by_fold"] = {k: int(v) for k, v in cl["fold"].value_counts().items()}
    with open(os.path.join(out, "summary.json"), "w") as fh:
        json.dump(s, fh, indent=1)
    return out
