"""The truth table between two releases, from their molecule tables, and the classes of the older release's genes.

Within one assembly the molecules of the two releases are the same (one alignment). Across a change of assembly they
come from two alignments of the same reads: a molecule is a barcode and a molecular identifier, so the two tables are
joined on it with no coordinate mapping, and a molecule of a that the newer assembly's alignment does not hold is
`unaligned` at b. Joined on the molecule, the molecules that release a assigns to one gene g are counted by what
release b assigns them to: one gene h, `several` genes, `none`, or `unaligned`. The table (`table.parquet`, long form):
`a_gene`, `b` (a gene id, `several`, `none` or `unaligned`), `molecules`. Only the molecules of the called cells of
a's alignment (`molecules.call_cells`) count, unless `cells` is None. The join runs per range of barcodes
(`CELLS_PER_CHUNK` cells at a time), so that no table is held whole.

Classes (`classes.tsv`), for each gene of a with at least `min_molecules` molecules, by the thresholds of
`thresholds.toml` (published with its sha256 before any full run):

- `one_gene`: at least `one_gene_share` of its molecules go to one gene of b (that gene is the successor);
- `split`: two or more genes of b get at least `split_share` each;
- `nowhere`: at least `nowhere_share` are assigned to no gene at b (none, or not aligned at b);
- `mixed`: anything else.

A gene of b receives a molecule only when b assigns the molecule to that gene alone (`several` counts for no gene).
Each gene of a also carries `cells_detected` and `cell_fraction` (the called cells holding at least one of its
molecules: "detected in a tenth of cells" is `cell_fraction >= 0.1`), its biotype at a and its successor's at b
(where the gene tables are given), and its `fold` (`experiments/fold.py`): the sealed half of the genes is not used to judge IDTrack
until the package is frozen.
A gene whose id release b still lists while its molecules went to another gene (`one_gene`, successor not its own id)
is `kept_id_moved`, a class of its own: every identifier route that keeps an id puts its counts on the wrong gene.
`summary.json`: the molecules of a by their fate at b (kept on the same gene id, another gene, several, none,
unaligned; and a's own `several` and `none` molecules), the genes of a by molecules and by class.
"""
import hashlib
import json
import os
import tomllib

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.recount import barcodes as BC

THRESHOLDS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "thresholds.toml")


def thresholds(path=THRESHOLDS):
    with open(path, "rb") as fh:
        t = tomllib.load(fh)["classes"]
    return t, hashlib.sha256(open(path, "rb").read()).hexdigest()


NO_GENE = ("several", "none", "unaligned")  # outcomes at b that give a molecule to no single gene
CELLS_PER_CHUNK = 400


def _outcome(status, genes):
    return np.where(status == "one", genes, np.where(status == "several", "several", "none"))


def _read(path, lo, hi):
    import pyarrow.dataset as ds
    f = (ds.field("key") >= (int(lo) << BC.UMI_BITS)) & (ds.field("key") < (int(hi) << BC.UMI_BITS))
    return ds.dataset(path).to_table(columns=["key", "status", "genes"], filter=f).to_pandas()


def join(a, b, same_alignment=True):
    """Two molecule tables (pandas, the same barcodes) joined on the molecule, with a's and b's outcome; a molecule
    of a absent from b is `unaligned` at b, which within one alignment cannot happen."""
    m = a.merge(b, on="key", how="left", suffixes=("_a", "_b"), validate="one_to_one")
    missing = m["status_b"].isna().to_numpy()
    if same_alignment and missing.any():
        raise SystemExit("the two molecule tables do not hold the same molecules: not of one alignment")
    m["a"] = _outcome(m["status_a"].to_numpy(), m["genes_a"].to_numpy())
    bo = _outcome(m["status_b"].fillna("").to_numpy(), m["genes_b"].fillna("").to_numpy())
    m["b"] = np.where(missing, "unaligned", bo)
    m["status_b"] = m["status_b"].fillna("unaligned")
    return m


def table(m):
    """The long truth table: (a_gene, b, molecules) for the molecules a assigns to one gene."""
    one = m[m["status_a"] == "one"]
    t = one.groupby(["a", "b"], sort=True).size().rename("molecules").reset_index().rename(columns={"a": "a_gene"})
    return t


def detection(m):
    """Per gene of a: the cells holding at least one of its molecules (within one range of barcodes; the ranges'
    counts add), and the number of cells with molecules."""
    one = m[m["status_a"] == "one"]
    cb, _ = BC.split_key(one["key"].to_numpy())
    n_cells = len(np.unique(BC.split_key(m["key"].to_numpy())[0]))
    det = pd.DataFrame({"a": one["a"].to_numpy(), "cb": cb}).drop_duplicates().groupby("a").size()
    return det.rename("cells_detected"), n_cells


def fates(m):
    one = m["status_a"] == "one"
    return dict(
        molecules=int(len(m)), molecules_a_one=int(one.sum()),
        molecules_a_several=int((m["status_a"] == "several").sum()),
        molecules_a_none=int((m["status_a"] == "none").sum()),
        kept_same_id=int((one & (m["b"] == m["a"])).sum()),
        another_gene=int((one & (m["status_b"] == "one") & (m["b"] != m["a"])).sum()),
        several=int((one & (m["status_b"] == "several")).sum()),
        none=int((one & (m["status_b"] == "none")).sum()),
        unaligned=int((one & (m["status_b"] == "unaligned")).sum()))


def joined_chunks(mol_a, mol_b, cell_index, same_alignment=True, per_chunk=CELLS_PER_CHUNK):
    """The joined molecules of the cells, one range of barcodes at a time."""
    cells = np.sort(np.asarray(cell_index))
    for i in range(0, len(cells), per_chunk):
        part = cells[i:i + per_chunk]
        lo, hi = part[0], part[-1] + 1
        a = _read(mol_a, lo, hi)
        a = a[np.isin(BC.split_key(a["key"].to_numpy())[0], part)]
        b = _read(mol_b, lo, hi)
        yield join(a, b, same_alignment)


def classes(t, th):
    """One row per gene of a: molecules, the top gene of b and its share, the shares of `several` and `none`, the
    number of genes of b at or above the split share, the class (empty below the floor)."""
    total = t.groupby("a_gene")["molecules"].sum().rename("molecules")
    genes = t[~t["b"].isin(NO_GENE)].copy()
    genes["share"] = genes["molecules"] / genes["a_gene"].map(total)
    genes = genes.sort_values(["a_gene", "molecules", "b"], ascending=[True, False, True], kind="mergesort")
    top = genes.groupby("a_gene").head(1).set_index("a_gene")
    second = genes.groupby("a_gene").nth(1).set_index("a_gene")
    out = pd.DataFrame(total)
    out["top_gene"] = top["b"]
    out["top_share"] = top["share"]
    out["second_gene"] = second["b"]
    out["second_share"] = second["share"]
    for k in NO_GENE:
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
    nowhere = out["none_share"].to_numpy() + out["unaligned_share"].to_numpy()
    cls[judged & (nowhere >= th["nowhere_share"])] = "nowhere"
    cls[judged & (out["top_share"].to_numpy() >= th["one_gene_share"])] = "one_gene"
    out["class"] = cls
    out["same_id"] = out["top_gene"] == out.index
    return out.reset_index()


def summary(f, cl, th, sha):
    n = f["molecules_a_one"]
    fate = {k: f[k] for k in ("kept_same_id", "another_gene", "several", "none", "unaligned")}
    judged = cl[cl["class"] != ""]
    return dict(
        molecules=f["molecules"], molecules_a_one=n, molecules_a_several=f["molecules_a_several"],
        molecules_a_none=f["molecules_a_none"],
        fate_of_a_one=fate, fate_share={k: (v / n if n else 0.0) for k, v in fate.items()},
        genes_a_with_molecules=int(len(cl)), genes_a_judged=int(len(judged)),
        classes={k: int(v) for k, v in judged["class"].value_counts().items()},
        one_gene_same_id=int(((judged["class"] == "one_gene") & judged["same_id"]).sum()),
        one_gene_other_id=int(((judged["class"] == "one_gene") & ~judged["same_id"]).sum()),
        kept_id_moved=int(judged["kept_id_moved"].sum()) if "kept_id_moved" in judged else None,
        thresholds=th, thresholds_sha256=sha)


def write(mol_a, mol_b, cells_tsv, out, th_path=THRESHOLDS, genes_a=None, genes_b=None, same_alignment=True):
    th, sha = thresholds(th_path)
    if cells_tsv:
        cells = pd.read_csv(cells_tsv, sep="\t")["barcode_index"].to_numpy()
    else:
        import pyarrow.dataset as ds
        k = ds.dataset(mol_a).to_table(columns=["key"]).column("key").to_numpy()
        cells = np.unique(BC.split_key(k)[0])
    parts, dets, f, n_cells = [], [], None, 0
    for m in joined_chunks(mol_a, mol_b, cells, same_alignment):
        parts.append(table(m))
        d, n = detection(m)
        dets.append(d)
        n_cells += n
        x = fates(m)
        f = x if f is None else {k: f[k] + x[k] for k in f}
    t = pd.concat(parts).groupby(["a_gene", "b"], sort=True)["molecules"].sum().reset_index()
    det = pd.concat(dets).groupby(level=0).sum()
    cl = classes(t, th)
    cl["cells_detected"] = cl["a_gene"].map(det).fillna(0).astype(int)
    cl["cell_fraction"] = cl["cells_detected"] / max(n_cells, 1)
    if genes_a is not None:
        ga = genes_a.set_index("gene_id")
        cl["a_biotype"] = cl["a_gene"].map(ga["gene_biotype"])
        if "region" in ga:
            cl["region"] = cl["a_gene"].map(ga["region"]).fillna("main")
    if genes_b is not None:
        cl["top_biotype"] = cl["top_gene"].map(genes_b.set_index("gene_id")["gene_biotype"])
        cl["a_id_at_b"] = cl["a_gene"].isin(set(genes_b["gene_id"]))
        cl["kept_id_moved"] = (cl["class"] == "one_gene") & cl["a_id_at_b"] & ~cl["same_id"]
        own = t[t["a_gene"] == t["b"]].set_index("a_gene")["molecules"]
        cl["own_id_share"] = (cl["a_gene"].map(own).fillna(0) / cl["molecules"]).where(cl["a_id_at_b"], np.nan)
    if "region" not in cl:
        cl["region"] = "main"
    cl["fold"] = cl["a_gene"].map(FO.fold)
    t["fold"] = t["a_gene"].map(FO.fold)
    os.makedirs(out, exist_ok=True)
    t.to_parquet(os.path.join(out, "table.parquet"), index=False)
    cl.to_csv(os.path.join(out, "classes.tsv"), sep="\t", index=False)
    s = summary(f, cl, th, sha)
    s["same_alignment"] = bool(same_alignment)
    s["cells"] = int(len(cells))
    s["cells_with_molecules"] = int(n_cells)
    s["genes_detected_in_a_tenth_of_cells"] = int((cl["cell_fraction"] >= 0.1).sum())
    s["genes_a_by_fold"] = {k: int(v) for k, v in cl["fold"].value_counts().items()}
    s["genes_a_by_region"] = {k: int(v) for k, v in cl["region"].value_counts().items()}
    with open(os.path.join(out, "summary.json"), "w") as fh:
        json.dump(s, fh, indent=1)
    return out
