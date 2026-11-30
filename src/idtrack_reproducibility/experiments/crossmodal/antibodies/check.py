"""The instrument's own check of the task `antibodies` (both halves: no answer of IDTrack): in the same cells, how
each antibody's tag correlates with its truth gene's RNA, against random genes.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.antibodies.check

The leading parts of the panel's protein and RNA count matrices (stored by byte range; written cell by cell, so they
hold whole cells: the last, cut cell is dropped) give the cells both hold. Per cell: the tag as a centred log ratio
(log1p of the count less the tag's mean over cells), the RNA as log1p of counts per 10,000 of the cell's total
(`nCount_RNA` of the study's metadata); the deposit's RNA features are names of the reference the study counted
against (10x's GRCh38-3.0.0, Ensembl 93's genes), read as the one gene of that name of Ensembl 93 (a name of two
genes is left out). Per antibody and gene expressed in at least 0.5 % of cells: Pearson over cells
(`r_cells`) and its rank among all such genes, and Spearman over the means of the study's level-2 cell types with at
least 50 cells (`rho_types`). Writes `tables/antibodies/check.tsv` (per decided antibody: its truth gene's
correlations and rank, or `not_expressed`) and `tables/antibodies/check_summary.tsv` (the truth genes' medians beside
those of one random expressed gene per antibody, seed 20261130).
"""
import gzip
import io
import zlib

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata

from idtrack_reproducibility.experiments.crossmodal import common as C

TASK = "antibodies"
MIN_FRAC, MIN_TYPE_CELLS, SEED = 0.005, 50, 20261130
C_ORG, RNA_RELEASE = "homo_sapiens", 93  # the RNA's reference (10x GRCh38-3.0.0): the genes of Ensembl 93


def read_partial_mtx(path):
    """A MatrixMarket .mtx.gz of which only the leading bytes are stored, written column by column (cells): the whole
    columns it holds, as CSC (features x cells)."""
    d = zlib.decompressobj(16 + zlib.MAX_WBITS)
    parts = []
    with open(path, "rb") as fh:
        while chunk := fh.read(1 << 22):
            try:
                parts.append(d.decompress(chunk))
            except zlib.error:
                break
    text = b"".join(parts)
    text = text[: text.rfind(b"\n") + 1]
    lines = text.split(b"\n", 50)
    k = 0
    while lines[k].startswith(b"%"):
        k += 1
    nrow, ncol, _ = (int(x) for x in lines[k].split())
    start = sum(len(x) + 1 for x in lines[: k + 1])
    m = pd.read_csv(io.BytesIO(text[start:]), sep=" ", header=None, names=["r", "c", "v"],
                    dtype={"r": np.int32, "c": np.int32, "v": np.float32})
    if (np.diff(m["c"].to_numpy()) < 0).any():
        raise ValueError(f"{path}: not written column by column")
    last = int(m["c"].max())  # 1-based; the last column may be cut
    m = m[m["c"] < last]
    return sp.csc_matrix((m["v"].to_numpy(), (m["r"].to_numpy() - 1, m["c"].to_numpy() - 1)), shape=(nrow, last - 1))


def main(argv=None):
    raw = C.raw(TASK, "hao2021")
    adt = read_partial_mtx(f"{raw}/GSM5008738_ADT_3P-matrix.mtx.gz.first20MB")
    rna = read_partial_mtx(f"{raw}/GSM5008737_RNA_3P-matrix.mtx.gz.first160MB")
    n = min(adt.shape[1], rna.shape[1])
    afeat = [ln.split("\t")[0] for ln in gzip.open(f"{raw}/GSM5008738_ADT_3P-features.tsv.gz", "rt").read().splitlines()]
    rf = pd.read_csv(f"{raw}/GSM5008737_RNA_3P-features.tsv.gz", sep="\t", header=None)
    names = C.ensembl_names(C_ORG, RNA_RELEASE)  # the deposit's features carry names only: read at their release
    gid = np.array([next(iter(names[n])) if len(names.get(n, ())) == 1 else "" for n in rf[1].astype(str)])
    bc = gzip.open(f"{raw}/GSM5008737_RNA_3P-barcodes.tsv.gz", "rt").read().split()[:n]
    meta = pd.read_csv(f"{raw}/GSE164378_sc.meta.data_3P.csv.gz", index_col=0).loc[bc]
    A = adt[:, :n].toarray().astype(np.float64)
    la = np.log1p(A)
    Y = (la - la.mean(axis=0, keepdims=True)).T  # cells x tags (centred log ratio per cell)
    X = rna[:, :n].T.tocsc().astype(np.float64)
    lib = meta["nCount_RNA"].to_numpy(dtype=np.float64)
    X = sp.csc_matrix(X.multiply(1e4 / lib[:, None]))
    X.data = np.log1p(X.data)
    keep = np.where(np.diff(X.indptr) / n >= MIN_FRAC)[0]
    X = X[:, keep]
    gk = gid[keep]
    mx = np.asarray(X.mean(axis=0)).ravel()
    sx = np.sqrt(np.asarray(X.multiply(X).mean(axis=0)).ravel() - mx ** 2)
    cov = np.asarray(X.T @ Y) / n - np.outer(mx, Y.mean(axis=0))
    r = cov / np.outer(sx, Y.std(axis=0) + 1e-12)  # genes x tags
    types = meta["celltype.l2"].to_numpy()
    tt = [t for t, c in pd.Series(types).value_counts().items() if c >= MIN_TYPE_CELLS]
    G = np.vstack([np.asarray(X[types == t].mean(axis=0)).ravel() for t in tt])
    T = np.vstack([Y[types == t].mean(axis=0) for t in tt])
    rg = np.apply_along_axis(rankdata, 0, G)
    ra = np.apply_along_axis(rankdata, 0, T)
    rg = (rg - rg.mean(0)) / (rg.std(0) + 1e-12)
    ra = (ra - ra.mean(0)) / (ra.std(0) + 1e-12)
    rho = rg.T @ ra / len(tt)
    pos = {g: i for i, g in enumerate(gk)}
    col = {a: j for j, a in enumerate(afeat)}
    units = C.read_tsv(C.tables(TASK, "units.tsv.gz"))
    rng = np.random.default_rng(SEED)
    rows = []
    for _, u in units[units["truth_status"] == "decided"].iterrows():
        j = col[u["feature"]]
        ranks = rankdata(-r[:, j], method="min")
        rand = int(rng.integers(len(gk)))
        d = dict(feature=u["feature"], unit=u["unit"], fold=u["fold"], truth=u["truth"],
                 random_r=round(float(r[rand, j]), 4), random_rho=round(float(rho[rand, j]), 4))
        i = pos.get(u["truth"])
        if i is None:
            d.update(status="not_expressed", r_cells="", rho_types="", rank_cells="")
        else:
            d.update(status="expressed", r_cells=round(float(r[i, j]), 4), rho_types=round(float(rho[i, j]), 4),
                     rank_cells=int(ranks[i]))
        rows.append(d)
    out = pd.DataFrame(rows)
    C.write_tsv(out, C.tables(TASK, "check.tsv"))
    e = out[out["status"] == "expressed"]
    summ = pd.DataFrame([dict(
        cells=n, genes=len(gk), cell_types=len(tt), decided=len(out), truth_expressed=len(e),
        truth_r_median=float(pd.to_numeric(e["r_cells"]).median()),
        truth_rho_median=float(pd.to_numeric(e["rho_types"]).median()),
        truth_rank_le_10=int((pd.to_numeric(e["rank_cells"]) <= 10).sum()),
        truth_rank_le_100=int((pd.to_numeric(e["rank_cells"]) <= 100).sum()),
        random_r_median=float(out["random_r"].median()), random_rho_median=float(out["random_rho"].median()))])
    C.write_tsv(summ, C.tables(TASK, "check_summary.tsv"))
    print(summ.T.to_string())


if __name__ == "__main__":
    main()
