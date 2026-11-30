"""Per-gene counts of the three vendor datasets, from the stored archives: what a dataset feeds a model.

    python -m idtrack_reproducibility.experiments.vocabularies.datasets --data <data root>

Writes `<data>/experiments/vocabularies/derived/datasets/<list_id>.tsv.gz`: per feature (gene id) its symbol, its
total count over the filtered cells, the share of cells that detect it, and `top100`: in how many cells it is among
the 100 most counted genes of the cell (ties at the 100th place broken by the feature's order). Cells: the vendor's
filtered matrix as stored.
"""
import argparse
import gzip
import io
import os
import tarfile

import numpy as np
import scipy.io
import scipy.sparse

from idtrack_reproducibility.experiments.vocabularies import fetch as F
from idtrack_reproducibility.experiments.vocabularies.lists import read_tenx

DATASETS = ["tenx_hg19_110", "tenx_grch38_300", "tenx_grch38_2020a"]
TOP = 100


def matrix(path):
    with tarfile.open(path, "r:gz") as tar:
        for m in tar.getmembers():
            if os.path.basename(m.name) in ("matrix.mtx", "matrix.mtx.gz"):
                raw = tar.extractfile(m).read()
                if m.name.endswith(".gz"):
                    raw = gzip.decompress(raw)
                return scipy.sparse.csc_matrix(scipy.io.mmread(io.BytesIO(raw)))
    raise FileNotFoundError("matrix")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", required=True)
    a = ap.parse_args(argv)
    store = F.Store(a.data)
    out = os.path.join(a.data, "experiments", "vocabularies", "derived", "datasets")
    os.makedirs(out, exist_ok=True)
    for lid in DATASETS:
        path = next(iter(store.files(lid).values()))
        with tarfile.open(path, "r:gz") as tar:
            pass
        feats = read_tenx(path)
        X = matrix(path)  # genes x cells
        if X.shape[0] != len(feats):
            raise ValueError(f"{lid}: {X.shape} against {len(feats)} features")
        total = np.asarray(X.sum(axis=1)).ravel()
        det = np.asarray((X > 0).sum(axis=1)).ravel() / X.shape[1]
        top = np.zeros(X.shape[0], dtype=np.int64)
        for j in range(X.shape[1]):
            col = X.getcol(j).toarray().ravel()
            k = min(TOP, int((col > 0).sum()))
            if k:
                idx = np.argsort(-col, kind="stable")[:k]
                top[idx] += 1
        with gzip.open(os.path.join(out, f"{lid}.tsv.gz"), "wt") as fh:
            fh.write(f"token\tsymbol\tcounts\tdetected\ttop100\tcells\n")
            for (gid, sym), c, d, t in zip(feats, total, det, top):
                fh.write(f"{gid}\t{sym}\t{int(c)}\t{d:.6f}\t{int(t)}\t{X.shape[1]}\n")
        print(lid, X.shape, flush=True)


if __name__ == "__main__":
    main()
