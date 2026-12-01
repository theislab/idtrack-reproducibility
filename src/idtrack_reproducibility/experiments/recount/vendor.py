"""The check of the instrument against the vendor's own files of a library, at the vendor's release.

Our molecules of the library at the release of the vendor's reference (`sources.LIBRARIES[...]["vendor_release"]`),
restricted to the genes of the vendor's feature list (the vendor's reference filters biotypes), against

- the vendor's per-molecule file (`molecule_info.h5`, both of its formats: the first software's, with 2-bit barcodes
  and gene indices into the reference's gene list, and the later one's, with barcode and feature lists): in the
  vendor's cells, the molecules both hold and whether they have the same gene;
- the vendor's filtered matrix (`.h5`, or the first software's `matrix.mtx` with `genes.tsv` and `barcodes.tsv`):
  per gene over the vendor's cells, its count against ours (correlations, the share of genes within a factor 1.5, the
  genes furthest below and above).

Writes `vendor/<library>.json` and `vendor/<library>_genes.tsv` in the experiment's area.
"""
import io
import json
import os
import tarfile

import numpy as np
import pandas as pd
import pyarrow.dataset as ds

from idtrack_reproducibility.experiments.recount import barcodes as BC
from idtrack_reproducibility.experiments.recount import molecules as MO


def _decode2(codes, length):
    out = []
    for c in codes:
        out.append(BC.umi_text(int(c), length))
    return np.array(out, dtype=object)


def vendor_matrix(path):
    """(feature ids, barcodes without suffix, per-gene totals over the vendor's cells)."""
    if path.endswith(".h5"):
        import h5py
        with h5py.File(path) as f:
            m = f["matrix"]
            ids = np.array([x.decode() for x in m["features/id"][:]])
            types = np.array([x.decode() for x in m["features/feature_type"][:]])
            bars = np.array([x.decode().split("-")[0] for x in m["barcodes"][:]])
            tot = np.bincount(m["indices"][:], weights=m["data"][:], minlength=len(ids))
        keep = types == "Gene Expression"
        return ids[keep], bars, tot[keep]
    with tarfile.open(path) as t:
        mtx = [n for n in t.getnames() if n.endswith("matrix.mtx")][0]
        d = os.path.dirname(mtx)
        genes = pd.read_csv(io.BytesIO(t.extractfile(f"{d}/genes.tsv").read()), sep="\t", header=None)[0].to_numpy()
        bars = pd.read_csv(io.BytesIO(t.extractfile(f"{d}/barcodes.tsv").read()), header=None)[0].str.split("-").str[0]
        lines = t.extractfile(mtx).read().decode().splitlines()
    body = [x for x in lines if not x.startswith("%")][1:]
    gi = np.array([int(x.split()[0]) - 1 for x in body])
    val = np.array([float(x.split()[2]) for x in body])
    return genes, bars.to_numpy(), np.bincount(gi, weights=val, minlength=len(genes))


def vendor_molecules(path, gene_ids, cb_length, umi_length):
    """The vendor's molecules: barcode, molecular identifier code, gene id, in-cell flag (first format: the cells are
    passed later)."""
    import h5py
    with h5py.File(path) as f:
        if "barcode_idx" in f:
            bars = np.array([x.decode() for x in f["barcodes"][:]])
            feats = np.array([x.decode() for x in f["features/id"][:]])
            bi, fi = f["barcode_idx"][:], f["feature_idx"][:]
            cells = np.isin(bi, f["barcode_info/pass_filter"][:, 0])
            return pd.DataFrame({"barcode": bars[bi], "umi": f["umi"][:].astype(np.int64), "gene": feats[fi],
                                 "cell": cells})
        gene = f["gene"][:]
        keep = gene < len(gene_ids)  # the first format's gene index past the gene list: a molecule of no gene
        codes = f["barcode"][:][keep]
        uniq, inv = np.unique(codes, return_inverse=True)
        return pd.DataFrame({"barcode": _decode2(uniq, cb_length)[inv], "umi": f["umi"][:][keep].astype(np.int64),
                             "gene": np.asarray(gene_ids)[gene[keep]], "cell": None})


def check(assign_parquet, barcode_list, molecule_info, matrix, cb_length, umi_length, out_json, out_tsv,
          names=None):
    bars = BC.read_list(barcode_list)
    bidx = {b: i for i, b in enumerate(bars)}
    ids, vcells, vg = vendor_matrix(matrix)
    keep_genes = set(ids)
    d = ds.dataset(assign_parquet)
    uniq = set()
    for batch in d.to_batches(columns=["genes"]):
        uniq |= {g for g in batch.column("genes").unique().to_pylist() if g}
    drop = frozenset(x for g in uniq for x in g.split(",") if x not in keep_genes)
    work = out_json.replace(".json", "_molecules.parquet")  # rebuildable
    if not os.path.exists(work):
        MO.molecules(assign_parquet, work, drop, cells=False)
    v = vendor_molecules(molecule_info, ids, cb_length, umi_length)
    if v["cell"].isna().all():
        v["cell"] = v["barcode"].isin(set(vcells))
    v = v[v["barcode"].isin(bidx)]
    v["key"] = BC.molecule_key(v["barcode"].map(bidx).to_numpy(), v["umi"].to_numpy())
    vc = v[v["cell"].astype(bool)]
    cell_idx = np.array(sorted({bidx[b] for b in vcells if b in bidx}))
    parts = []
    for i in range(0, len(cell_idx), 400):
        part = cell_idx[i:i + 400]
        f = (ds.field("key") >= (int(part[0]) << BC.UMI_BITS)) & (ds.field("key") < (int(part[-1] + 1) << BC.UMI_BITS))
        x = ds.dataset(work).to_table(columns=["key", "status", "genes"], filter=f).to_pandas()
        parts.append(x[np.isin(BC.split_key(x["key"].to_numpy())[0], part)])
    oc = pd.concat(parts)
    m = vc.merge(oc, on="key", how="outer", indicator=True)
    both = m[m["_merge"] == "both"]
    res = dict(vendor_cells=int(len(vcells)), vendor_cells_on_our_list=int(len(cell_idx)),
               vendor_molecules_in_cells=int(len(vc)), our_molecules_in_vendor_cells=int(len(oc)),
               joined={k: int(x) for k, x in m["_merge"].value_counts().items()},
               both_status={k: int(x) for k, x in both["status"].value_counts().items()},
               both_same_gene=int(((both["status"] == "one") & (both["genes"] == both["gene"])).sum()),
               both_other_gene=int(((both["status"] == "one") & (both["genes"] != both["gene"])).sum()))
    og = oc[oc["status"] == "one"].groupby("genes").size().reindex(ids).fillna(0).to_numpy()
    lv, lo = np.log1p(vg), np.log1p(og)
    res["pearson_log1p"] = float(np.corrcoef(lv, lo)[0, 1])
    res["spearman"] = float(pd.Series(vg).rank().corr(pd.Series(og).rank()))
    t = pd.DataFrame({"gene": ids, "vendor": vg, "ours": og})
    t["log2_ratio"] = np.log2((t["ours"] + 1) / (t["vendor"] + 1))
    if names is not None:
        t["name"] = t["gene"].map(names)
    big = t[t["vendor"] >= 20]
    res["genes_within_factor_1_5_(vendor_at_least_20)"] = float((big["log2_ratio"].abs() <= np.log2(1.5)).mean())
    res["most_below_vendor"] = t[t["vendor"] >= 50].sort_values("log2_ratio").head(10).to_dict("records")
    res["most_above_vendor"] = t[t["ours"] >= 50].sort_values("log2_ratio").tail(10).to_dict("records")
    os.makedirs(os.path.dirname(out_json), exist_ok=True)
    t.sort_values("log2_ratio").to_csv(out_tsv, sep="\t", index=False)
    with open(out_json, "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    return res
