"""Read the open deposits into one form, and write their lists for the classifier and the id-keyed model.

    python -m idtrack_reproducibility.experiments.uc_models.deposits read --data <data> [--shared <root>]
    python -m idtrack_reproducibility.experiments.uc_models.deposits lists --data <data> [--shared <root>]

`read` writes, per open deposit, `derived/deposits/<unit>/`: `counts.npz` (a sparse matrix, cells by genes, the values
as deposited), `genes.tsv` (the deposit's symbol and, where it has one, its gene id, in the deposit's order) and
`cells.tsv` (the cell's name and its label: the sorted population for the vendor's purified libraries, the authors'
label for a public deposit, empty for the vendor's PBMC libraries). A sealed deposit is not read; `derived/deposits/
index.tsv` lists every deposit with its fold, source, reference and what was read.

Readers: the vendor's archives (`genes.tsv` of the 1.x and 2.x pipelines, `features.tsv.gz` of 3.x and later, the
gene-expression rows only); a public deposit as the rule accepted it (`fetch.choose`): a dense table of genes and cells
(the genes in the first column or the index; a gene given as `ENSG…` and a symbol joined by `_` or `|` is split), the
vendor's triplets of each sample, or the vendor's HDF5 files; its cells joined to the metadata table by name, or for a
sample's triplets, or a sample's dense table whose cells the metadata names otherwise, by the barcode within the
metadata's sample (the sample whose barcodes overlap the table's most).

`lists` writes, per open deposit, `classify__<unit>__Immune_All_Low` (the deposit's genes against the default model's
features at the release the overlap dating of the model's features gives) and, for the vendor's libraries, `tokens__<unit>__gf_v2` (its gene ids and
symbols against Geneformer V2's tokens, gene ids, at the release the vocabularies experiment dated them: 111).
"""
import argparse
import csv
import gzip
import io
import os
import re
import tarfile

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from idtrack_reproducibility.experiments.uc_models import layout as LY
from idtrack_reproducibility.experiments.uc_models import names as N
from idtrack_reproducibility.experiments.uc_models import routes as RT
from idtrack_reproducibility.experiments.uc_models import sources as S
from idtrack_reproducibility.experiments.uc_models import store as ST

CLASSIFIER_MODELS = ("Immune_All_Low",)
GF_V2_RELEASE = 111
INDEX_COLUMNS = ["unit", "source", "fold", "reference", "stated_release", "cells", "genes", "labelled_cells", "read"]
BARCODE = re.compile(r"([ACGT]{14,16})")


def populations():
    p = os.path.join(os.path.dirname(__file__), "populations.tsv")
    with open(p) as fh:
        return {r["unit"]: r for r in csv.DictReader(fh, delimiter="\t")}


def save(L, unit, X, genes, cells):
    out = L.derived("deposits", unit, "counts.npz")
    sp.save_npz(out, sp.csr_matrix(X))
    with open(L.derived("deposits", unit, "genes.tsv"), "w") as fh:
        fh.write("symbol\tgene_id\n")
        for s, g in genes:
            fh.write(f"{s}\t{g}\n")
    with open(L.derived("deposits", unit, "cells.tsv"), "w") as fh:
        fh.write("cell\tlabel\n")
        for c, lab in cells:
            fh.write(f"{c}\t{lab}\n")


def read_tenx(path):
    """(cells x genes matrix, [(symbol, id)], [barcode]) of a vendor archive."""
    with tarfile.open(path) as tf:
        members = {m.name: m for m in tf.getmembers() if m.isfile()}

        def get(suffixes):
            for n, m in members.items():
                if n.endswith(suffixes):
                    raw = tf.extractfile(m).read()
                    return gzip.decompress(raw) if n.endswith(".gz") else raw
            raise FileNotFoundError(suffixes)
        mtx = scipy.io.mmread(io.BytesIO(get(("matrix.mtx", "matrix.mtx.gz")))).tocsc()
        feats = [r.split("\t") for r in get(("genes.tsv", "features.tsv.gz", "features.tsv")).decode().splitlines()]
        bcs = get(("barcodes.tsv", "barcodes.tsv.gz")).decode().split()
    keep = [i for i, f in enumerate(feats) if len(f) < 3 or f[2] == "Gene Expression"]
    X = mtx[keep, :].T.tocsr()
    genes = [(feats[i][1], N.unversion(feats[i][0])) for i in keep]
    return X, genes, bcs


def split_gene(x):
    """A deposit's gene string -> (symbol, gene id)."""
    x = str(x).strip().strip('"')
    m = re.match(r"^(ENS[A-Z]*G\d{11})(?:\.\d+)?(?:[_|:](.+))?$", x)
    if m:
        return (m.group(2) or "", m.group(1))
    m = re.match(r"^(.+?)[_|:](ENS[A-Z]*G\d{11})(?:\.\d+)?$", x)
    if m:
        return (m.group(1), m.group(2))
    return (x, "")


def _table_chunks(path, rows=2000):
    """A dense table read in blocks of rows (genes), never whole: (cell names, [(gene names, values)])."""
    opener = gzip.open if open(path, "rb").read(2) == b"\x1f\x8b" else open
    with opener(path, "rt") as fh:
        head = fh.readline()
    sep = "\t" if "\t" in head else ("," if "," in head else " ")
    reader = pd.read_csv(path, sep=sep, quotechar='"', chunksize=rows, low_memory=False)
    for chunk in reader:
        first = chunk.columns[0]
        if not pd.api.types.is_numeric_dtype(chunk[first]):
            chunk = chunk.set_index(first)
        chunk = chunk.loc[:, [c for c in chunk.columns if pd.api.types.is_numeric_dtype(chunk[c])]]
        yield [str(c) for c in chunk.columns], [str(g) for g in chunk.index], chunk.to_numpy(dtype=np.float32)


def read_dense(paths):
    """Dense tables of genes (rows) and cells (columns), read in blocks of genes and made sparse as they are read;
    several tables are joined by gene (a gene absent from a table is zero there)."""
    parts, order, index = [], [], {}
    for p in paths:
        names, genes, blocks = None, [], []
        for cols, g, v in _table_chunks(p):
            names = cols
            genes += g
            blocks.append(sp.csr_matrix(v))
        for g in genes:
            if g not in index:
                index[g] = len(order)
                order.append(g)
        M = sp.vstack(blocks).T.tocsr()
        parts.append((M, [index[g] for g in genes], names))
    blocks, cells, sizes = [], [], []
    for M, cols, names in parts:
        P = sp.csr_matrix((np.ones(len(cols), dtype=np.float32), (np.arange(len(cols)), cols)),
                          shape=(len(cols), len(order)))
        blocks.append(sp.csr_matrix(M @ P))
        cells += names
        sizes.append(len(names))
    return sp.vstack(blocks).tocsr(), [split_gene(g) for g in order], cells, sizes


def read_geo(L, acc, row):
    """(X, genes, cells with labels) of an accepted public deposit."""
    from idtrack_reproducibility.experiments.uc_models import fetch as F
    s = ST.Store(L.raw())
    files = F.series_files(s, acc)
    got, _ = F.choose(files)
    kind, mats, meta = got
    path = lambda f: s.full(S.path_of(f["url"]))  # noqa: E731
    lab_file = next(f for f in meta if f["name"] == row["label_file"])
    md = F.read_table(path(lab_file))
    col = row["label_column"]
    if kind == "dense":
        chosen = [f for f in mats if re.search(r"count|umi|raw", f["name"], re.I)] or mats
        X, genes, cells, sizes = read_dense([path(f) for f in chosen])
        ids = _id_column(md, cells)
        if ids is not None:
            keys = md.index.astype(str) if ids == "(index)" else md[ids].astype(str)
            lab = dict(zip(keys, md[col].astype(str)))
            return X, genes, [(c, lab.get(c, "")) for c in cells]
        return X, genes, _by_barcode(md, col, cells, sizes)
    if kind in ("10x_triplets", "10x_h5"):
        return _read_samples(L, s, kind, mats, md, col, path)
    raise ValueError(f"{acc}: a matrix of kind {kind} is not read")


def _by_barcode(md, col, cells, sizes):
    """Labels for cells named by a barcode within each table (one table per sample), when the metadata names cells
    otherwise: the metadata's barcode column within its sample column (a column named as a sample, donor or library),
    the sample being the one whose barcodes overlap the table's most."""
    bc = next((c for c in md.columns if md[c].astype(str).str.fullmatch(r"[ACGT]{14,16}(-\d+)?").mean() > 0.9), None)
    if bc is None:
        return [(c, "") for c in cells]
    grp = next((c for c in md.columns if S.NOT_LABEL.search(str(c)) and md[c].nunique() <= 1000), None)
    keyed = {}
    for g, b, lab in zip(md[grp].astype(str) if grp else [""] * len(md), md[bc].astype(str), md[col].astype(str)):
        keyed.setdefault(g, {})[BARCODE.search(b).group(1)] = lab
    out, start = [], 0
    for n in sizes:
        block = cells[start:start + n]
        core = [BARCODE.search(c).group(1) if BARCODE.search(c) else c for c in block]
        pre = max(keyed, key=lambda p: len(set(core) & set(keyed[p])))
        out += [(c, keyed[pre].get(k, "")) for c, k in zip(block, core)]
        start += n
    return out


def _id_column(md, cells):
    cs = set(cells)
    best, share = "(index)", float(pd.Index(md.index.astype(str)).isin(cs).mean())
    for c in md.columns:
        v = md[c].astype(str)
        sh = v.isin(cs).mean()
        if sh > share:
            best, share = c, sh
    return best if share >= 0.5 else None


def _read_samples(L, s, kind, mats, md, col, path):
    ids = None
    for c in md.columns:
        if md[c].astype(str).str.contains(BARCODE).mean() > 0.9:
            ids = c
            break
    cell_names = md[ids].astype(str) if ids is not None else md.index.astype(str)
    keyed = {}
    for name, lab in zip(cell_names, md[col].astype(str)):
        m = BARCODE.search(name)
        if m:
            keyed.setdefault(name[:m.start()], {})[m.group(1)] = (name, lab)
    by_sample = {}
    for f in mats:
        by_sample.setdefault(f["where"], []).append(f)
    Xs, cells, genes0 = [], [], None
    for where, fs in sorted(by_sample.items()):
        if kind == "10x_h5":
            continue  # the vendor's HDF5 files need h5py (not in this environment): such a deposit is not read
        mtx = next(f for f in fs if f["kind"] == "mtx")
        lst = next(f for f in fs if f["kind"] == "list")
        bc = next((f for f in fs if f["kind"] == "barcodes"), None)
        if bc is None:
            continue
        raw = lambda f: (gzip.decompress(open(path(f), "rb").read()) if f["name"].endswith(".gz")  # noqa: E731
                         else open(path(f), "rb").read())
        M = scipy.io.mmread(io.BytesIO(raw(mtx))).tocsc()
        feats = [r.split("\t") for r in raw(lst).decode().splitlines()]
        keep = [i for i, x in enumerate(feats) if len(x) < 3 or x[2] == "Gene Expression"]
        g = [(x[1] if len(x) > 1 else x[0], N.unversion(x[0]) if x[0].startswith("ENS") else "") for x in
             (feats[i] for i in keep)]
        if genes0 is None:
            genes0 = g
        elif g != genes0:
            continue  # a sample with another gene list is left out (one list per deposit)
        bcs = raw(bc).decode().split()
        core = [BARCODE.search(b).group(1) if BARCODE.search(b) else b for b in bcs]
        pre = max(keyed, key=lambda p: len(set(core) & set(keyed[p]))) if keyed else None
        lab = keyed.get(pre, {}) if pre is not None else {}
        Xs.append(M[keep, :].T.tocsr())
        cells += [(lab[c][0], lab[c][1]) if c in lab else (f"{where}_{b}", "") for c, b in zip(core, bcs)]
    if not Xs:
        raise ValueError("no sample read")
    return sp.vstack(Xs).tocsr(), genes0, cells


def read(L, sources=("vendor", "geo")):
    pops = populations()
    rows = []
    old = {}
    if os.path.exists(L.derived("deposits", "index.tsv")):
        with open(L.derived("deposits", "index.tsv")) as fh:
            old = {r["unit"]: r for r in csv.DictReader(fh, delimiter="\t")}
    for unit, spec in S.TENX.items():
        if "vendor" not in sources:
            if unit in old:
                rows.append(old[unit])
            continue
        fold = LY.fold_of(unit)
        row = dict(unit=unit, source="vendor", fold=fold, reference=spec[2], stated_release=spec[3])
        if fold == "sealed":
            rows.append(dict(row, read="sealed: not read"))
            continue
        X, genes, bcs = read_tenx(S.file_of(L, S.tenx_url(unit)))
        lab = pops[unit]["unit"] if unit in pops else ""
        save(L, unit, X, genes, [(b, lab) for b in bcs])
        rows.append(dict(row, cells=X.shape[0], genes=X.shape[1], labelled_cells=X.shape[0] if lab else 0, read="read"))
        print(unit, X.shape, flush=True)
    frame = L.derived("geo", "frame.tsv")
    if "geo" not in sources:
        rows += [r for r in old.values() if r["source"] == "geo"]
    elif os.path.exists(frame):
        with open(frame) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["decision"] != "accepted":
                    continue
                row = dict(unit=r["accession"], source="geo", fold=r["fold"], reference="", stated_release="")
                if r["fold"] == "sealed":
                    rows.append(dict(row, read="sealed: not read"))
                    continue
                try:
                    X, genes, cells = read_geo(L, r["accession"], r)
                except Exception as e:  # noqa: BLE001  (a deposit the readers cannot read is listed with why)
                    rows.append(dict(row, read=f"not read: {type(e).__name__}: {e}"[:300]))
                    print(r["accession"], "not read", e, flush=True)
                    continue
                save(L, r["accession"], X, genes, cells)
                rows.append(dict(row, cells=X.shape[0], genes=X.shape[1],
                                 labelled_cells=sum(1 for _, x in cells if x), read="read"))
                print(r["accession"], X.shape, flush=True)
    with open(L.derived("deposits", "index.tsv"), "w") as fh:
        w = csv.DictWriter(fh, INDEX_COLUMNS, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)


def lists(L):
    with open(L.derived("deposits", "index.tsv")) as fh:
        idx = [r for r in csv.DictReader(fh, delimiter="\t") if r["read"] == "read"]
    gf = set(pd.read_csv(L.vocab("derived", "lists", "gf_v2.tsv.gz"), sep="\t", dtype=str).token.map(N.unversion))
    for r in idx:
        unit = r["unit"]
        g = pd.read_csv(L.derived("deposits", unit, "genes.tsv"), sep="\t", dtype=str, keep_default_na=False)
        lines = list(zip(g.symbol, g.gene_id))
        stated = int(r["stated_release"]) if r["stated_release"] else None
        for model in CLASSIFIER_MODELS:
            z = np.load(L.derived("models", f"{model}.npz"))
            feats = [str(x) for x in z["features"]]
            V = max(N.date_list(L, "homo_sapiens", [f for f in feats if not RT.is_clone(f)], "symbol")["best_releases"])
            RT.write_list(L, dict(list_id=f"classify__{unit}__{model}", piece="classify", organism="homo_sapiens",
                                  unit=unit, release_stated=stated, target_release=V, target_kind="symbol",
                                  target_name=model), lines, [str(x) for x in z["features"]])
        if r["source"] == "vendor":
            RT.write_list(L, dict(list_id=f"tokens__{unit}__gf_v2", piece="tokens", organism="homo_sapiens", unit=unit,
                                  release_stated=stated, target_release=GF_V2_RELEASE, target_kind="gene_id",
                                  target_name="gf_v2"), lines, gf)
        print(unit, flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=["read", "lists"])
    LY.add_arguments(ap)
    ap.add_argument("--sources", nargs="*", default=["vendor", "geo"], help="read the vendor's libraries, GEO's, or both")
    a = ap.parse_args(argv)
    L = LY.from_args(a)
    read(L, a.sources) if a.what == "read" else lists(L)


if __name__ == "__main__":
    main()
