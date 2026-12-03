"""The highly variable genes an integration would select, chosen on the truth's feature space (design.toml,
`[markers]`; docs/experiments/integration.md, "What is among the lost").

Usage: python -m idtrack_reproducibility.experiments.integration.hvg

Each dataset's rows whose truth is one gene are summed per gene; the genes every dataset holds (the truth's shared
space at all datasets) are pooled over every dataset's subsample, normalised to 10,000 per cell and log1p; scanpy's
`highly_variable_genes(flavor="seurat", n_top_genes=n_hvg, batch_key="dataset")`. No route and no IDTrack enters. Writes
`<experiments>/integration/derived/hvg.tsv` (gene, rank). Runs in the environment `exp_integration`.
"""
import argparse
import csv
import gzip

from idtrack_reproducibility.experiments.integration import layout as L


def truth_matrix(acc):
    """(cells x genes CSR, [genes]) of one dataset on its truth genes (rows of one gene summed)."""
    import numpy as np
    import scipy.sparse as sp
    with gzip.open(L.derived("rows", f"{acc}.tsv.gz"), "rt") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    x = sp.load_npz(L.derived("datasets", acc, "counts.npz")).tocsc()
    genes = sorted({r["gene"] for r in rows if r["truth"] == "one"})
    col = {g: j for j, g in enumerate(genes)}
    keep = [(i, col[r["gene"]]) for i, r in enumerate(rows) if r["truth"] == "one"]
    agg = sp.csr_matrix((np.ones(len(keep)), ([i for i, _ in keep], [j for _, j in keep])), shape=(len(rows), len(genes)))
    return sp.csr_matrix(x @ agg), genes


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.parse_args(argv)
    import anndata as ad
    import pandas as pd
    import scanpy as sc
    import scipy.sparse as sp
    design = L.design()
    with open(L.derived("datasets", "datasets.tsv")) as fh:
        accs = [m["series"] for m in csv.DictReader(fh, delimiter="\t")]
    mats = {a: truth_matrix(a) for a in accs}
    shared = sorted(set.intersection(*(set(g) for _, g in mats.values())))
    parts, labels = [], []
    for a, (x, genes) in mats.items():
        idx = {g: j for j, g in enumerate(genes)}
        parts.append(x[:, [idx[g] for g in shared]])
        labels += [a] * x.shape[0]
    adata = ad.AnnData(X=sp.vstack(parts).tocsr(), obs=pd.DataFrame({"dataset": labels}), var=pd.DataFrame(index=shared))
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=design["markers"]["n_hvg"], batch_key="dataset")
    v = adata.var[adata.var["highly_variable"]].sort_values(["highly_variable_nbatches", "dispersions_norm"],
                                                            ascending=False)
    with open(L.derived("hvg.tsv"), "w") as fh:
        fh.write("gene\trank\n")
        for i, g in enumerate(v.index, 1):
            fh.write(f"{g}\t{i}\n")
    print(len(shared), "shared genes;", len(v), "variable")


if __name__ == "__main__":
    main()
