"""The vendor's lists with their counts, stripped of their ids, whole and partial (design.toml, [dating]).

    python -m idtrack_reproducibility.experiments.uc_lists.vendor --data <data root>

Reads the vendor's filtered matrices of the store (`VENDOR`: address, organism, the package the vendor names); writes
`derived/vendor/`:

- `genes/<name>.tsv.gz`: per gene of the list, in the vendor's order, its id, its symbol, the molecules, the cells
  with at least one molecule, and the variance over cells of log1p of the counts per 10,000;
- `lists.tsv`: the lists made from each (`whole`; `detected`: genes with a molecule in at least `detected_min_cells`
  cells; `variable`: the `n_variable` detected genes of largest variance; `random`: `n_random` genes drawn with the
  seed), each written as the frame writes a list (`derived/frame/rows/<content>.tsv.gz`, the vendor's id beside each
  symbol: the truth of the row), with its fold (by the checksum of the whole list, so that a list and its parts
  share a half) and its vendor statement.
"""
import argparse
import gzip
import io
import os
import random
import tarfile

import numpy as np
import scipy.io
import scipy.sparse

from idtrack_reproducibility.experiments.uc_lists import design as D
from idtrack_reproducibility.experiments.uc_lists import frame as F
from idtrack_reproducibility.experiments.uc_lists import store as S

CF = "https://cf.10xgenomics.com/samples/cell-exp/"
# name: (address, organism, the vendor's package as its sample page names the reference)
VENDOR = {
    "pbmc3k": (CF + "1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz", "homo_sapiens", "hg19 1.1.0"),
    "pbmc4k": (CF + "2.1.0/pbmc4k/pbmc4k_filtered_gene_bc_matrices.tar.gz", "homo_sapiens", "GRCh38 1.2.0"),
    "pbmc_1k_v3": (CF + "3.0.0/pbmc_1k_v3/pbmc_1k_v3_filtered_feature_bc_matrix.tar.gz", "homo_sapiens", "GRCh38 3.0.0"),
    "pbmc500": (CF + "6.1.0/500_PBMC_3p_LT_Chromium_X/500_PBMC_3p_LT_Chromium_X_filtered_feature_bc_matrix.tar.gz",
                "homo_sapiens", "GRCh38 2020-A"),
    "neurons_900": (CF + "2.1.0/neurons_900/neurons_900_filtered_gene_bc_matrices.tar.gz", "mus_musculus", "mm10 1.2.0"),
    "heart_1k_v3": (CF + "3.0.0/heart_1k_v3/heart_1k_v3_filtered_feature_bc_matrix.tar.gz", "mus_musculus", "mm10 3.0.0"),
}


def read_tar(path):
    """(features [(id, symbol, type)], csc matrix genes x cells) of a vendor's filtered matrix archive."""
    feats, mat = None, None
    with tarfile.open(path, "r:gz") as tf:
        for m in tf.getmembers():
            base = os.path.basename(m.name)
            if not m.isfile():
                continue
            raw = tf.extractfile(m).read()
            if base.endswith(".gz"):
                raw = gzip.decompress(raw)
                base = base[:-3]
            if base in ("genes.tsv", "features.tsv"):
                feats = [tuple((line.split("\t") + ["", ""])[:3]) for line in raw.decode().splitlines() if line]
            elif base == "matrix.mtx":
                mat = scipy.io.mmread(io.BytesIO(raw)).tocsr()
    return feats, mat


def gene_stats(mat):
    total = np.asarray(mat.sum(axis=1)).ravel()
    cells = np.asarray((mat > 0).sum(axis=1)).ravel()
    lib = np.asarray(mat.sum(axis=0)).ravel()
    lib[lib == 0] = 1
    norm = mat.multiply(1e4 / lib).tocsr()
    norm.data = np.log1p(norm.data)
    mean = np.asarray(norm.mean(axis=1)).ravel()
    sq = norm.multiply(norm)
    var = np.asarray(sq.mean(axis=1)).ravel() - mean ** 2
    return total, cells, var


def build(data):
    des = D.design()["dating"]
    out = D.derived(data, "vendor")
    os.makedirs(os.path.join(out, "genes"), exist_ok=True)
    rows_dir = D.derived(data, "frame", "rows")
    lists = []
    for name, (address, org, package) in VENDOR.items():
        feats, mat = read_tar(S.local(data, address))
        keep = [i for i, f in enumerate(feats) if not f[2] or f[2] == "Gene Expression"]
        total, cells, var = gene_stats(mat)
        genes = [dict(row=k, gene_id=feats[i][0].split(".")[0], symbol=feats[i][1], molecules=int(total[i]),
                      cells=int(cells[i]), var_log=float(round(var[i], 6))) for k, i in enumerate(keep)]
        D.write_tsv(os.path.join(out, "genes", f"{name}.tsv.gz"), genes)
        detected = [g for g in genes if g["cells"] >= des["detected_min_cells"]]
        variable = sorted(detected, key=lambda g: (-g["var_log"], g["row"]))[:des["n_variable"]]
        variable.sort(key=lambda g: g["row"])
        rnd = sorted(random.Random(des["seed"]).sample(genes, des["n_random"]), key=lambda g: g["row"])
        whole = F.content_key([(g["gene_id"], g["symbol"]) for g in genes])
        for kind, gs in (("whole", genes), ("detected", detected), ("variable", variable), ("random", rnd)):
            pairs = [(g["gene_id"], g["symbol"]) for g in gs]
            ck = F.content_key(pairs)
            D.write_tsv(os.path.join(rows_dir, f"{ck}.tsv.gz"),
                        ({"row": i, "gene_id": a, "symbol": b} for i, (a, b) in enumerate(pairs)),
                        ["row", "gene_id", "symbol"])
            lists.append(dict(name=f"{name}_{kind}", vendor_list=name, kind=kind, organism=org, package=package,
                              address=address, rows=len(gs), content=ck, whole=whole, fold=D.fold_of(whole),
                              molecules=sum(g["molecules"] for g in gs)))
        print(name, len(genes), len(detected), flush=True)
    D.write_tsv(os.path.join(out, "lists.tsv"), lists)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", required=True)
    a = ap.parse_args(argv)
    print(build(a.data))


if __name__ == "__main__":
    main()
