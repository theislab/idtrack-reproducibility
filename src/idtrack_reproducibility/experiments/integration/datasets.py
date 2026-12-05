"""The datasets, from the store alone: per accepted series its matrix's gene-expression features (gene id and symbol
as written, in row order), its labelled cells, a seeded subsample of at most `cells` of them with their counts, and
its dating by overlap of its own gene ids with every release's gene table (survey.overlap's rule, no graph): its band
(`band_lo`, `band_hi`), the release it is read at (`release`: the band's newest, `experiments/bands.py`) and the
share of protein-coding genes it holds (`coding_share`, of the release with most of its ids, the earliest where tied)
(design.toml, `[dataset]`; docs/experiments/integration.md, "The datasets").

Usage: python -m idtrack_reproducibility.experiments.integration.datasets [--force]

Writes `<experiments>/integration/derived/datasets/<accession>/`: `features.tsv` (row, gene id, symbol, molecules
in the subsample), `cells.tsv` (barcode, the authors' label), `counts.npz` (cells x features, CSR, the subsample),
`meta.json`; and `derived/datasets/datasets.tsv` (one row per dataset). Runs in the environment `exp_integration`.
"""
import argparse
import csv
import glob
import hashlib
import json
import os

import numpy as np

from idtrack_reproducibility.experiments.integration import deposits as DP
from idtrack_reproducibility.experiments.integration import layout as L
from idtrack_reproducibility.experiments.survey import overlap as OV

MISSING = {"", "nan", "NaN", "NA", "None", "none", "null", "unknown", "Unknown"}


def subsample(n, k, seed, acc):
    """Indices of a seeded subsample of k of n (all, in order, when n <= k)."""
    if n <= k:
        return np.arange(n)
    rng = np.random.default_rng(int(hashlib.sha256(f"{seed}:{acc}".encode()).hexdigest()[:12], 16))
    return np.sort(rng.choice(n, size=k, replace=False))


def h5ad_rows(path, source, idx):
    """Rows `idx` (sorted) of the counts at `source` of an .h5ad, CSR, and its var frame."""
    import anndata as ad
    import h5py
    import scipy.sparse as sp
    key = {"layers/counts": "layers/counts", "raw": "raw/X", "X": "X"}[source]
    with h5py.File(path, "r") as f:
        g = f[key]
        if isinstance(g, h5py.Group) and g.attrs.get("encoding-type") == "csr_matrix":
            indptr = g["indptr"][()]
            shape = tuple(g.attrs["shape"])
            data, ind, ptr = [], [], [0]
            for i in idx:
                a, b = indptr[i], indptr[i + 1]
                data.append(g["data"][a:b])
                ind.append(g["indices"][a:b])
                ptr.append(ptr[-1] + (b - a))
            m = sp.csr_matrix((np.concatenate(data) if data else [], np.concatenate(ind) if ind else [], ptr),
                              shape=(len(idx), shape[1]))
        elif isinstance(g, h5py.Dataset):
            m = sp.csr_matrix(g[np.asarray(idx), :])
        else:
            a = ad.read_h5ad(path, backed="r")
            x = a.layers["counts"] if source == "layers/counts" else (a.raw.X if source == "raw" else a.X)
            m = sp.csr_matrix(x[np.asarray(idx)])
    a = ad.read_h5ad(path, backed="r")
    var = a.raw.var if source == "raw" else a.var
    obs = a.obs
    a.file.close()
    return m, var, obs


def build(acc, acc_row, design, seed):
    """(matrix CSR, [(id, symbol)], [barcode], [label]) of one accepted series."""
    root = L.root()
    files = [os.path.join(root, f) for f in acc_row["files"]]
    ds = design["dataset"]
    if acc_row["kind"] == "h5ad":
        import anndata as ad
        a = ad.read_h5ad(files[0], backed="r")
        lab = DP.text(a.obs[acc_row["label_column"]])
        names = list(a.obs_names)
        a.file.close()
        ok = np.array([v not in MISSING for v in lab])
        cand = np.flatnonzero(ok)
        pick = cand[subsample(len(cand), ds["cells"], seed, acc)]
        m, var, _ = h5ad_rows(files[0], acc_row["counts"], pick)
        ids, syms, _ = DP.gene_columns(list(var.index), {c: DP.text(var[c]) for c in var.columns})
        feats = list(zip(ids, syms))
        return m, feats, [names[i] for i in pick], [lab[i] for i in pick], int(ok.sum())
    # a matrix of one place joined to a cell table
    if acc_row["kind"] == "mtx":
        m = DP.read_mtx(files[0])
        bcs = DP.read_barcodes(files[1])
        rows = []
        for x in DP._lines(files[2]):
            f = x.split("\t")
            rows.append((f[0], f[1] if len(f) > 1 else "", f[2] if len(f) > 2 else "Gene Expression"))
        keep = [i for i, r in enumerate(rows) if r[2] == "Gene Expression"]
        m = m[:, keep]
        feats = [(rows[i][0], rows[i][1]) for i in keep]
    else:
        m, feats, bcs = DP.read_10x_h5(files[0])
    tpath = os.path.join(root, acc_row["table_path"])
    if tpath.endswith(".h5ad"):
        names, tlabels = DP.h5ad_cells(tpath, acc_row["label_column"])
    else:
        df = DP.read_table(tpath)
        names, _ = DP.cell_names(df)
        tlabels = DP.text(df[acc_row["label_column"]])
    hit, _, _ = DP.join_cells(names, tlabels, bcs)
    cand = np.array(sorted(i for i, v in hit.items() if v not in MISSING))
    pick = cand[subsample(len(cand), ds["cells"], seed, acc)]
    return m[pick], feats, [bcs[i] for i in pick], [hit[i] for i in pick], len(cand)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--force", action="store_true", help="make every dataset again")
    a = ap.parse_args(argv)
    import scipy.sparse as sp
    design = L.design()
    seed = design["choice"]["seed"]
    rels, ids_m, _, pc_ids, _ = OV.tables(design["frame"]["organism"])
    out = []
    for p in sorted(glob.glob(L.derived("accept", "*.json"))):
        with open(p) as fh:
            r = json.load(fh)
        if r["verdict"] != "accepted":
            continue
        acc = r["series"]
        d = L.derived("datasets", acc)
        meta_p = os.path.join(d, "meta.json")
        if os.path.exists(meta_p) and not a.force:
            with open(meta_p) as fh:
                out.append(json.load(fh))
            continue
        os.makedirs(d, exist_ok=True)
        m, feats, bcs, labels, labelled = build(acc, r, design, seed)
        m = sp.csr_matrix(m, dtype=np.float32)
        mol = np.asarray(m.sum(axis=0)).ravel()
        with open(os.path.join(d, "features.tsv"), "w") as fh:
            fh.write("row\tgene_id\tsymbol\tmolecules\n")
            for i, ((gid, sym), x) in enumerate(zip(feats, mol)):
                fh.write(f"{i}\t{gid}\t{sym}\t{int(round(x))}\n")
        with open(os.path.join(d, "cells.tsv"), "w") as fh:
            fh.write("barcode\tlabel\n")
            for b, lab in zip(bcs, labels):
                fh.write(f"{b}\t{lab}\n")
        sp.save_npz(os.path.join(d, "counts.npz"), m)
        unv = [g.split(".")[0] for g, _ in feats if DP.ENSG.match(g)]
        dt = OV.date(unv, ids_m, len(rels))
        meta = dict(series=acc, census_release=r["release"], rank=r["rank"], kind=r["kind"],
                    label_column=r["label_column"], cells_labelled=labelled, cells=m.shape[0], features=m.shape[1],
                    ids=len(unv), labels=len(set(labels)), molecules=int(round(mol.sum())),
                    release=rels[max(dt["band"])], band_lo=rels[min(dt["band"])], band_hi=rels[max(dt["band"])],
                    coding_share=OV.coding_share(unv, pc_ids, dt["best"]))
        with open(meta_p + ".tmp", "w") as fh:
            json.dump(meta, fh, indent=1)
        os.replace(meta_p + ".tmp", meta_p)
        out.append(meta)
        print(json.dumps(meta), flush=True)
    out.sort(key=lambda x: (x["release"], x["rank"]))
    cols = list(out[0]) if out else []
    with open(L.derived("datasets", "datasets.tsv"), "w") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    main()
