"""The same-cell data of the outcome: gene scores of the annotation's genes and the RNA, summed over groups of cells
made from the RNA alone (no identifier and no IDTrack involved).

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.chromatin.gene_scores

Data: 10x's public multiome dataset of human blood cells (`fetch.DATASETS`): the filtered matrix (its cells, its RNA
counts against GRCh38-2020-A) and the ATAC fragments.

- **Groups** (from the RNA alone): counts per 10,000 of a cell's total, log1p; the `N_HVG` most variable genes (genes
  in at least 0.5 % of cells; dispersion normalised within 20 bins of mean); scaled; the first `N_PC` principal
  components; k-means into `N_GROUPS` groups (k-means++, seed `SEED`).
- **Gene scores**: per gene of the chromatin tool's human annotation, the Tn5 insertions (both ends of every fragment
  of a cell) in its body and `UPSTREAM` bases upstream of its start (by its strand), summed over the group's cells, per
  million insertions of the group, log1p.
- **RNA**: per RNA gene, its counts summed over the group's cells per 10,000 of the group's counts, log1p.
- **The integration's features**: the `N_HVG` most variable RNA genes (as above).

Writes `tables/chromatin/outcome_scores.npz` (gene scores: annotation rows x groups), `outcome_rna.npz` (RNA genes x
groups), `outcome_meta.json` (cells, groups and their sizes, insertions, the variable genes' ids).
"""
import json

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.cluster.vq import kmeans2
from scipy.sparse.linalg import svds

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.chromatin import export as E
from idtrack_reproducibility.experiments.crossmodal.chromatin import fetch as F

TASK = "chromatin"
ORG = "homo_sapiens"
N_HVG, N_PC, N_GROUPS, SEED, UPSTREAM, MIN_FRAC = 2000, 30, 50, 20261130, 2000, 0.005


def read_h5(path):
    with h5py.File(path) as f:
        m = f["matrix"]
        X = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=tuple(m["shape"][:]))
        ft = m["features/feature_type"][:]
        ids = np.array([x.decode() for x in m["features/id"][:]])
        bc = [x.decode() for x in m["barcodes"][:]]
    g = ft == b"Gene Expression"
    return X[g].T.tocsr().astype(np.float64), ids[g], bc  # cells x genes


def variable_genes(L, n):
    """The `n` most variable genes of log-normalised counts (cells x genes, CSR): dispersion normalised in 20 bins."""
    Lc = L.tocsc()
    frac = np.diff(Lc.indptr) / L.shape[0]
    mean = np.asarray(Lc.mean(axis=0)).ravel()
    var = np.asarray(Lc.multiply(Lc).mean(axis=0)).ravel() - mean ** 2
    disp = np.log(np.where(mean > 0, np.maximum(var, 1e-12) / np.maximum(mean, 1e-12), 1e-12))
    ok = np.where(frac >= MIN_FRAC)[0]
    bins = pd.qcut(mean[ok], 20, labels=False, duplicates="drop")
    z = np.full(len(mean), -np.inf)
    for b in np.unique(bins):
        idx = ok[bins == b]
        d = disp[idx]
        z[idx] = (d - d.mean()) / (d.std() + 1e-12)
    return np.argsort(-z, kind="stable")[:n]


def groups_of(X):
    lib = np.asarray(X.sum(axis=1)).ravel()
    L = sp.csr_matrix(X.multiply(1e4 / lib[:, None]))
    L.data = np.log1p(L.data)
    hv = variable_genes(L, N_HVG)
    H = L[:, hv].toarray()
    H = (H - H.mean(0)) / (H.std(0) + 1e-12)
    u, s, _ = svds(H, k=N_PC)
    pcs = u[:, np.argsort(-s)] * np.sort(s)[::-1]
    _, lab = kmeans2(pcs, N_GROUPS, minit="++", seed=SEED)
    return lab, hv


def insertions(path, cells):
    """{chromosome: (positions, cell index)} of both ends of every fragment of the given cells."""
    index = pd.Index(cells)
    acc = {}
    for ch in pd.read_csv(path, sep="\t", comment="#", header=None, usecols=[0, 1, 2, 3],
                          names=["chrom", "start", "end", "barcode"], chunksize=5_000_000,
                          dtype={"chrom": str, "start": np.int64, "end": np.int64, "barcode": str}):
        ci = index.get_indexer(ch["barcode"])
        keep = ci >= 0
        ch, ci = ch[keep], ci[keep]
        for c, g in pd.DataFrame({"chrom": ch["chrom"].to_numpy(), "s": ch["start"].to_numpy() + 1,
                                  "e": ch["end"].to_numpy(), "ci": ci}).groupby("chrom"):
            acc.setdefault(c, []).append((np.concatenate([g["s"].to_numpy(), g["e"].to_numpy()]),
                                          np.concatenate([g["ci"].to_numpy(), g["ci"].to_numpy()])))
    return {c: (np.concatenate([p for p, _ in v]), np.concatenate([q for _, q in v])) for c, v in acc.items()}


def main(argv=None):
    X, ids, bc = read_h5(C.raw(TASK, F.dataset_path(ORG, "filtered_feature_bc_matrix.h5")))
    lab, hv = groups_of(X)
    G = sp.csr_matrix((np.ones(len(lab)), (lab, np.arange(len(lab)))), shape=(N_GROUPS, len(lab)))
    R = np.asarray((G @ X).todense()).T  # genes x groups
    R = np.log1p(R / R.sum(axis=0, keepdims=True) * 1e4)
    ann = C.read_tsv(E.table(ORG))
    ins = insertions(C.raw(TASK, F.dataset_path(ORG, "atac_fragments.tsv.gz")), bc)
    S = np.zeros((len(ann), N_GROUPS))
    tot = np.zeros(N_GROUPS)
    for c, (pos, ci) in ins.items():
        tot += np.bincount(lab[ci], minlength=N_GROUPS)
    s0 = ann["start"].astype(int).to_numpy()
    e0 = ann["end"].astype(int).to_numpy()
    plus = ann["strand"].to_numpy() == "+"
    lo = np.where(plus, s0 - UPSTREAM, s0)
    hi = np.where(plus, e0, e0 + UPSTREAM)
    for c, idx in ann.groupby("seqnames").indices.items():
        if c not in ins:
            continue
        pos, ci = ins[c]
        gl = lab[ci]
        for k in range(N_GROUPS):
            p = np.sort(pos[gl == k])
            S[idx, k] = np.searchsorted(p, hi[idx], side="right") - np.searchsorted(p, lo[idx], side="left")
    S = np.log1p(S / tot[None, :] * 1e6)
    np.savez_compressed(C.ensure_dir(C.tables(TASK, "outcome_scores.npz")), scores=S, rows=ann.index.to_numpy())
    np.savez_compressed(C.tables(TASK, "outcome_rna.npz"), rna=R, ids=ids)
    meta = dict(cells=len(bc), groups=N_GROUPS, group_sizes=np.bincount(lab, minlength=N_GROUPS).tolist(),
                insertions=int(tot.sum()), variable_genes=ids[hv].tolist(), upstream=UPSTREAM, seed=SEED)
    json.dump(meta, open(C.tables(TASK, "outcome_meta.json"), "w"))
    print({k: v for k, v in meta.items() if k != "variable_genes"})


if __name__ == "__main__":
    main()
