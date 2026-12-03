"""Reading a deposit by its structure, never by the genes or cells it names (design.toml, `[dataset]`): an AnnData
`.h5ad` (its cell labels, gene ids, symbols and counts), a cell table (its label column and cell names), 10x's matrix
folder (`matrix.mtx`, `features.tsv` or `genes.tsv`, `barcodes.tsv`) or `.h5`, and the join of a table's cells to a
matrix's barcodes. Needs numpy, pandas, scipy and h5py (the environment `exp_integration`)."""
import collections
import gzip
import io
import re

ENSG = re.compile(r"^ENSG\d{11}(\.\d+)?$")
BARCODE = re.compile(r"(?<![A-Za-z])[ACGT]{8,}(?![A-Za-z])")
SYMBOL_COLUMN = re.compile(r"(?i)^(gene[ _.]?)?(symbols?|names?)$|^feature[ _.]?names?$|^gene[ _.]?short[ _.]?names?$|^genes?$")
ID_HINT = re.compile(r"(?i)id|ensembl")


def make_unique(names):
    """`NAME`, `NAME-1`, `NAME-2` in file order (anndata's `var_names_make_unique`, Seurat's `make.unique` with `-`)."""
    seen, out = collections.Counter(), []
    taken = set(names)
    for n in names:
        if seen[n]:
            k = seen[n]
            while f"{n}-{k}" in taken:
                k += 1
            seen[n] = k + 1
            new = f"{n}-{k}"
            taken.add(new)
            out.append(new)
        else:
            seen[n] = 1
            out.append(n)
    return out


def text(values):
    """Values as strings, white space collapsed to single spaces (a label written over two lines is one label), a
    missing value (pandas' NaN or None, which `astype(str)` keeps as such) as ""."""
    import pandas as pd
    return ["" if v is None or (not isinstance(v, str) and pd.isna(v)) else " ".join(str(v).split()) for v in values]


def numeric(values):
    try:
        [float(v) for v in values]
        return True
    except (TypeError, ValueError):
        return False


def label_column(columns, distinct, design):
    """The first column whose name matches `label_column` with 2 to `max_labels` distinct values, not all numbers.
    `distinct(column)` gives its distinct values (a set)."""
    rx, ex = re.compile(design["label_column"]), re.compile(design["label_exclude"])
    for c in columns:
        if not rx.search(str(c).strip()) or ex.search(str(c).strip()):
            continue
        d = {str(v) for v in distinct(c) if v is not None and str(v) not in ("", "nan", "NA", "None")}
        if 2 <= len(d) <= design["max_labels"] and not numeric(d):
            return c
    return None


def id_share(values):
    vals = [str(v) for v in values]
    return sum(1 for v in vals if ENSG.match(v)) / max(1, len(vals))


def gene_columns(index, columns):
    """(ids, symbols, how) from a feature table: `index` the row names, `columns` {name: values}; None where absent."""
    cands = [("index", index)] + list(columns.items())
    ids = next(((n, v) for n, v in cands if id_share(v) >= 0.5), None)
    if ids is None:
        return None, None, "no column of Ensembl gene ids"
    if ids[0] != "index" and id_share(index) < 0.5:
        return list(ids[1]), [str(x) for x in index], f"ids in `{ids[0]}`, symbols the index"
    sym = next(((n, v) for n, v in columns.items() if n != ids[0] and SYMBOL_COLUMN.match(str(n))), None)
    if sym is None:
        return list(ids[1]), None, f"ids in `{ids[0]}`, no symbol column"
    return list(ids[1]), [str(x) for x in sym[1]], f"ids in `{ids[0]}`, symbols in `{sym[0]}`"


def whole_numbers(x, n=20000):
    """Whether a sample of a matrix's stored values are whole numbers (counts)."""
    import numpy as np
    d = x.data if hasattr(x, "indptr") else np.asarray(x).ravel()
    d = np.asarray(d[:n], dtype="float64")
    return d.size > 0 and bool(np.all(np.abs(d - np.round(d)) < 1e-6))


# ---------------------------------------------------------------------------------------------------- tables

def read_table(path):
    """A cell table as pandas reads it: by its suffix (.xlsx; else text with the delimiter sniffed), gzip undone."""
    import pandas as pd
    if re.search(r"\.xlsx?$", path):
        return pd.read_excel(path)
    with open(path, "rb") as fh:
        data = fh.read()
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    head = data[:20000].decode("utf-8", "replace").splitlines()[:5]
    sep = "\t" if any("\t" in h for h in head) else ("," if any("," in h for h in head) else " ")
    return pd.read_csv(io.BytesIO(data), sep=sep, low_memory=False)


def cell_names(df):
    """The names of a table's cells: its row names where it has them (pandas makes the first field of each row the
    index when the header holds one field fewer, as R's `write.table` writes), else the first column whose values hold
    a barcode in most rows, else the first column; as strings, with the column's name (`index` for the row names)."""
    import pandas as pd
    if not isinstance(df.index, pd.RangeIndex):
        return [str(x) for x in df.index], "index"
    for c in df.columns:
        v = text(df[c])
        if sum(1 for x in v if BARCODE.search(x)) >= 0.5 * max(1, len(v)):
            return v, c
    return text(df.iloc[:, 0]), df.columns[0]


def split_barcode(name):
    """(barcode, the rest of the name) or None: the barcode is the longest run of at least 8 of A, C, G, T between
    other characters."""
    ms = list(BARCODE.finditer(name))
    if not ms:
        return None
    m = max(ms, key=lambda x: len(x.group(0)))
    return m.group(0), name[:m.start()] + "|" + name[m.end():]


def join_cells(table_names, labels, barcodes):
    """{index in `barcodes`: label} by the rule of design.toml: the whole name, else the 16-letter barcode within the
    group of table rows that share the rest of the name (the group that matches the most barcodes); a barcode a
    group holds twice is left out. Returns (labels by index, how, matched)."""
    whole = dict(zip(table_names, labels))
    hit = {i: whole[b] for i, b in enumerate(barcodes) if b in whole}
    if len(hit) >= 0.5 * len(barcodes) or len(hit) >= 0.5 * len(table_names):
        return hit, "whole name", len(hit)
    groups = collections.defaultdict(dict)
    twice = collections.defaultdict(set)
    for n, lab in zip(table_names, labels):
        s = split_barcode(n)
        if not s:
            continue
        bc, rest = s
        if bc in groups[rest]:
            twice[rest].add(bc)
        groups[rest][bc] = lab
    bcs = [split_barcode(b) for b in barcodes]
    best, best_n = None, 0
    for rest, g in groups.items():
        n = sum(1 for s in bcs if s and s[0] in g and s[0] not in twice[rest])
        if n > best_n:
            best, best_n = rest, n
    if best is None:
        return {}, "no barcode in common", 0
    g, tw = groups[best], twice[best]
    out = {i: g[s[0]] for i, s in enumerate(bcs) if s and s[0] in g and s[0] not in tw}
    return out, f"barcode within the group `{best}`", len(out)


# ---------------------------------------------------------------------------------------------------- matrices

def _lines(path):
    with open(path, "rb") as fh:
        data = fh.read()
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    return [x for x in data.decode("utf-8", "replace").splitlines() if x.strip()]


def read_features(path):
    """10x's features.tsv / genes.tsv: [(id, symbol)] in row order."""
    out = []
    for x in _lines(path):
        f = x.split("\t")
        out.append((f[0], f[1] if len(f) > 1 else ""))
    return out


def read_barcodes(path):
    return [x.split("\t")[0].strip() for x in _lines(path)]


def read_mtx(path):
    """A Matrix Market file as cells x features (10x writes features x cells), CSR, int32 counts where whole."""
    import scipy.io
    import scipy.sparse as sp
    with open(path, "rb") as fh:
        data = fh.read()
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    m = scipy.io.mmread(io.BytesIO(data))
    return sp.csr_matrix(m.T)


def read_10x_h5(path):
    """10x's `.h5`: (cells x features CSR, [(id, symbol)], barcodes). Both formats: `matrix/` with `features/`
    (Cell Ranger 3 on), or one group per genome with `genes`, `gene_names` (before)."""
    import h5py
    import scipy.sparse as sp
    with h5py.File(path, "r") as f:
        g = f["matrix"] if "matrix" in f else f[next(iter(f.keys()))]
        shape = tuple(g["shape"][()])
        m = sp.csc_matrix((g["data"][()], g["indices"][()], g["indptr"][()]), shape=shape)
        if "features" in g:
            ids = [x.decode() for x in g["features/id"][()]]
            names = [x.decode() for x in g["features/name"][()]]
            if "feature_type" in g["features"]:
                types = [x.decode() for x in g["features/feature_type"][()]]
            else:
                types = ["Gene Expression"] * len(ids)
        else:
            ids = [x.decode() for x in g["genes"][()]]
            names = [x.decode() for x in g["gene_names"][()]]
            types = ["Gene Expression"] * len(ids)
        bcs = [x.decode() for x in g["barcodes"][()]]
    keep = [i for i, t in enumerate(types) if t == "Gene Expression"]
    m = sp.csr_matrix(m.T)[:, keep]
    return m, [(ids[i], names[i]) for i in keep], bcs


def h5ad_cells(path, column):
    """(cell names, labels) of an .h5ad's obs, read without its matrix."""
    import anndata as ad
    a = ad.read_h5ad(path, backed="r")
    out = [str(x) for x in a.obs_names], text(a.obs[column])
    a.file.close()
    return out


def h5ad_gene_ids(path, source):
    """The gene ids of the features of an .h5ad's counts at `source` (`layers/counts`, `raw` or `X`)."""
    import anndata as ad
    a = ad.read_h5ad(path, backed="r")
    var = a.raw.var if source == "raw" else a.var
    ids, _, _ = gene_columns(list(var.index), {c: text(var[c]) for c in var.columns})
    a.file.close()
    return ids or []


def h5ad_outline(path, design):
    """What an `.h5ad` holds, read with h5py without its matrix: its obs columns' distinct values (for the label rule),
    the label column, the var's gene ids and symbols, and where its counts are. A dict, `problem` set when it cannot
    serve."""
    import anndata as ad
    a = ad.read_h5ad(path, backed="r")
    out = dict(n_obs=a.n_obs, n_vars=a.n_vars, obs_columns=list(a.obs.columns))
    lab = label_column(list(a.obs.columns), lambda c: set(text(a.obs[c].unique())), design)
    out["label_column"] = lab
    sources = []
    if "counts" in a.layers:
        sources.append(("layers/counts", a.var))
    if a.raw is not None:
        sources.append(("raw", a.raw.var))
    sources.append(("X", a.var))
    out["counts"] = None
    for name, var in sources:
        x = a.layers["counts"] if name == "layers/counts" else (a.raw.X if name == "raw" else a.X)
        if whole_numbers(x[: min(200, a.n_obs)]):
            ids, syms, how = gene_columns(list(var.index), {c: text(var[c]) for c in var.columns})
            out.update(counts=name, genes=how, has_ids=ids is not None, has_symbols=syms is not None)
            break
    if a.file is not None:
        a.file.close()
    if out["counts"] is None:
        out["problem"] = "no counts (no layer, raw or X of whole numbers)"
    elif not out.get("has_ids") or not out.get("has_symbols"):
        out["problem"] = f"no gene ids beside symbols ({out.get('genes')})"
    elif lab is None:
        out["problem"] = "no label column"
    return out
