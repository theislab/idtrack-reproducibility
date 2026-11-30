"""Read every stored gene list into one table of tokens: what each list holds, as its maker wrote it.

    python -m idtrack_reproducibility.experiments.vocabularies.lists --data <data root>

Writes `<data>/experiments/vocabularies/derived/lists/<list_id>.tsv.gz` with the columns `token` (the identifier as
written, made distinct), `kind` (gene_id, versioned_gene_id, symbol, protein_id), `paired` (the other column of the
same row where the list holds two: the symbol beside an id, or the id beside a symbol) and `organism`, and
`lists.tsv`: per list the sha256 of the file read (the key of the list's card), the counts by kind, and what was set
apart (special tokens, rows of another organism, entries that are no gene identifier).

Pickles are never unpickled with code: the token dictionaries are read with a loader that refuses every global but
numpy's scalar types, and the classifier pickles are read by their opcodes only (`pickle_strings`), with no object
built.
"""
import argparse
import csv
import gzip
import io
import json
import os
import pickle
import pickletools
import re
import subprocess
import tarfile
import zipfile

from idtrack_reproducibility.experiments.vocabularies import fetch as F
from idtrack_reproducibility.experiments.vocabularies import roster

ENS_GENE = re.compile(r"^ENS(MUS)?G\d{11}$")
ENS_VGENE = re.compile(r"^ENS(MUS)?G\d{11}\.\d+(_PAR_Y)?$")
ENS_PROT = re.compile(r"^ENS(MUS)?P\d{11}$")


class SafeUnpickler(pickle.Unpickler):
    """Builds only dicts, lists, strings and numpy scalars; any other global is refused."""

    def find_class(self, module, name):
        if module in ("numpy.core.multiarray", "numpy._core.multiarray") and name == "scalar":
            import numpy
            return numpy._core.multiarray.scalar
        if module == "numpy" and name == "dtype":
            import numpy
            return numpy.dtype
        raise pickle.UnpicklingError(f"refused {module}.{name}")


def safe_pickle(path):
    with open(path, "rb") as fh:
        return SafeUnpickler(fh).load()


def pickle_strings(path):
    """Every string constant of a pickle, in order, read from its opcodes (no object is built)."""
    with open(path, "rb") as fh:
        data = fh.read()
    out = []
    for op, arg, _ in pickletools.genops(data):
        if isinstance(arg, str) and op.name in ("SHORT_BINUNICODE", "BINUNICODE", "UNICODE", "BINUNICODE8"):
            out.append(arg)
    return out


def kind_of(token):
    """gene_id, versioned_gene_id, protein_id, symbol, or a mark the list itself puts on an id: gene_id_par
    (Ensembl's ENSGR ids of the copies on Y's pseudoautosomal region), gene_id_marked_deprecated (a vendor's
    DEPRECATED_ prefix), gene_id_made_unique (an id with a "-<n>" suffix, a second column of the same id)."""
    if re.match(r"^ENSGR\d{10,11}(\.\d+)?$", token):
        return "gene_id_par"
    if token.startswith("DEPRECATED_") and ENS_GENE.match(token[len("DEPRECATED_"):]):
        return "gene_id_marked_deprecated"
    if re.match(r"^ENS(MUS)?G\d{11}-\d+$", token):
        return "gene_id_made_unique"
    if ENS_GENE.match(token):
        return "gene_id"
    if ENS_VGENE.match(token):
        return "versioned_gene_id"
    if ENS_PROT.match(token):
        return "protein_id"
    return "symbol"


def organism_of(token):
    return "mus_musculus" if token.startswith(("ENSMUSG", "ENSMUSP")) else "homo_sapiens"


def only(files, pattern=None):
    names = sorted(n for n in files if (pattern is None or re.search(pattern, n)))
    if not names:
        raise FileNotFoundError(pattern)
    return files[names[0]], names[0]


def rows_ids(ids, symbols=None):
    symbols = symbols if symbols is not None else [""] * len(ids)
    return [(i, s) for i, s in zip(ids, symbols)]


def read_list(lid, files):
    """[(token, paired)] and a dict of what was set apart."""
    apart = {}
    if lid in ("gf_v1", "gf_v2", "gf_v2_dict"):
        path, name = only(files, r"\.pkl$")
        d = safe_pickle(path)
        keys = [k for k in d if isinstance(k, str)]
        toks = [k for k in keys if k.startswith("ENSG")]
        apart["not_gene_id"] = len(keys) - len(toks)
        if lid == "gf_v2_dict":
            return [(k, str(d[k])) for k in toks], apart, name
        return [(k, "") for k in toks], apart, name
    if lid in ("scgpt_vocab", "scgpt_vocab_mirror"):
        path, name = only(files, r"\.json$")
        d = json.load(open(path))
        toks = [k for k in d if not (k.startswith("<") and k.endswith(">"))]
        apart["special"] = len(d) - len(toks)
        return [(k, "") for k in toks], apart, name
    if lid == "scgpt_gene_info":
        path, name = only(files, r"\.csv$")
        r = list(csv.DictReader(open(path)))
        return [(x["feature_id"], x["feature_name"]) for x in r], apart, name
    if lid == "scfoundation":
        path, name = only(files, r"\.tsv$")
        r = list(csv.DictReader(open(path), delimiter="\t"))
        return [(x["gene_name"], "") for x in r], apart, name
    if lid == "nicheformer":
        path, name = only(files, r"\.json$")
        d = json.load(open(path))
        toks = [k for k in d if k.startswith("ENS")]
        apart["special"] = len(d) - len(toks)
        return [(k, "") for k in toks], apart, name
    if lid == "nicheformer_model_h5ad":
        import h5py
        path, name = only(files, r"\.h5ad$")
        with h5py.File(path, "r") as f:
            v = f["var"]
            idx = [x.decode() if isinstance(x, bytes) else str(x) for x in v[v.attrs["_index"]][:]]
        return [(k, "") for k in idx], apart, name
    if lid == "tahoe_x1":
        path, name = only(files, r"\.json$")
        d = json.load(open(path))
        toks = [k for k in d if k.startswith("ENS")]
        apart["special"] = len(d) - len(toks)
        return [(k, "") for k in toks], apart, name
    if lid == "transcriptformer_sapiens":
        path, name = only(files, r"homo_sapiens_gene\.h5$")
        return read_transcriptformer(path), apart, name
    if lid == "uce":
        path, name = only(files, r"^42706558$|\.csv$")
        r = list(csv.DictReader(open(path)))
        sp = [x for x in r if x.get("species") == "human"]
        apart["other_species"] = len(r) - len(sp)
        return [(x["gene_symbol"], x.get("chromosome", "")) for x in sp], apart, name
    if lid == "cellfm":
        path, name = only(files, r"\.csv$")
        r = list(csv.DictReader(open(path)))
        col = next(c for c in ("HGNC_gene", "gene", "gene_name", "symbol", "Gene") if c in r[0])
        idc = next((c for c in r[0] if "ensembl" in c.lower()), None)
        return [(x[col], x[idc] if idc else "") for x in r], apart, name
    if lid == "gene2vec":
        path, name = only(files, r"\.txt$")
        toks = [line.split(None, 1)[0] for line in open(path) if line.strip()]
        if toks and toks[0].isdigit():
            toks = toks[1:]  # a word2vec header line
        return [(k, "") for k in toks], apart, name
    if lid == "hlca_scarches":
        path, name = only(files, r"\.csv$")
        r = list(csv.DictReader(open(path)))
        return [(x["gene_id"], x["gene_symbol"]) for x in r], apart, name
    if lid == "azimuth_homologs":
        path, name = only(files, r"\.rds$")
        return read_rds_table(path, ["Gene.stable.ID.human", "Gene.name.human"]), apart, name
    if lid == "celltypist_immune_low":
        path, name = only(files, r"\.pkl$")
        return read_celltypist(path, apart), apart, name
    if lid.startswith("tenx_") and lid != "tenx_flex_probes":
        path, name = only(files, r"\.tar\.gz$")
        return read_tenx(path), apart, name
    if lid == "tenx_flex_probes":
        path, name = only(files, r"\.csv$")
        lines = [l for l in open(path) if not l.startswith("#")]
        r = list(csv.DictReader(lines))
        seen = {}
        for x in r:
            sym = x["probe_id"].split("|")[1] if "|" in x.get("probe_id", "") else ""
            seen.setdefault(x["gene_id"], sym)
        return list(seen.items()), apart, name
    if lid.startswith("cxg_pin_"):
        path, name = only(files, r"\.csv\.gz$")
        with gzip.open(path, "rt") as fh:
            r = list(csv.reader(fh))
        if r and r[0][0].lower().startswith("gene"):
            r = r[1:]
        return [(x[0], x[1] if len(x) > 1 else "") for x in r], apart, name
    if lid.startswith("census_lts_"):
        path, name = only(files, r"var\.tsv$")
        r = list(csv.DictReader(open(path), delimiter="\t"))
        return [(x["feature_id"], x["feature_name"]) for x in r], apart, name
    if lid.startswith("gtex_"):
        path, name = only(files, r"\.gct\.gz$")
        with gzip.open(path, "rt") as fh:
            fh.readline(), fh.readline()
            rd = csv.reader(fh, delimiter="\t")
            head = next(rd)
            return [(x[0], x[1]) for x in rd], apart, name
    if lid.startswith("recount3_"):
        path, name = only(files, r"\.gtf\.gz$")
        out = {}
        with gzip.open(path, "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] != "gene":
                    continue
                gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
                gn = re.search(r'gene_name "([^"]+)"', f[8])
                out.setdefault(gid, gn.group(1) if gn else "")
        return list(out.items()), apart, name
    if lid == "gdc_v22":
        path, name = only(files)
        r = list(csv.DictReader(open(path), delimiter="\t"))
        return [(x["gene_id"], x["gene_name"]) for x in r], apart, name
    if lid in ("gnomad_v2", "gnomad_v4"):
        path, name = only(files, r"\.(bgz|tsv)$")
        op = gzip.open if name.endswith("bgz") else open
        with op(path, "rt") as fh:
            r = csv.DictReader(fh, delimiter="\t")
            seen = {}
            for x in r:
                gid = x.get("gene_id", "")
                if gid.startswith("ENSG"):
                    seen.setdefault(gid, x.get("gene", ""))
                else:
                    apart["not_ensembl_gene"] = apart.get("not_ensembl_gene", 0) + 1
        return list(seen.items()), apart, name
    if lid.startswith("hpa_"):
        path, name = only(files, r"\.zip$")
        with zipfile.ZipFile(path) as z:
            member = next(n for n in z.namelist() if n.endswith(".tsv"))
            with z.open(member) as fh:
                r = list(csv.DictReader(io.TextIOWrapper(fh, "utf-8"), delimiter="\t"))
        return [(x["Ensembl"], x["Gene"]) for x in r], apart, name
    if lid.startswith("string_"):
        path, name = only(files, r"\.gz$")
        with gzip.open(path, "rt") as fh:
            r = list(csv.reader(fh, delimiter="\t"))
        return [(x[0].split(".", 1)[1], x[1]) for x in r[1:]], apart, name
    if lid == "reactome":
        path, name = only(files, r"\.txt$")
        seen = {}
        n_other = 0
        for line in open(path):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 6 and f[5] == "Homo sapiens" and f[0].startswith("ENSG"):
                seen.setdefault(f[0], "")
            else:
                n_other += 1
        apart["other_rows"] = n_other
        return list(seen.items()), apart, name
    if lid == "omim":
        path, name = only(files, r"\.txt$")
        out = []
        for line in open(path):
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5 and f[4]:
                out.append((f[4], f[3]))
        return out, apart, name
    if lid == "lincs_l1000":
        path, name = only(files, r"\.gz$")
        with gzip.open(path, "rt") as fh:
            r = list(csv.DictReader(fh, delimiter="\t"))
        return [(x["pr_gene_symbol"], x["pr_gene_id"]) for x in r], apart, name
    if lid.startswith("msigdb_"):
        path, name = only(files, r"\.gmt$")
        seen = {}
        for line in open(path):
            for g in line.rstrip("\n").split("\t")[2:]:
                if g:
                    seen.setdefault(g, "")
        return list(seen.items()), apart, name
    if lid == "panglaodb":
        path, name = only(files, r"\.gz$")
        with gzip.open(path, "rt") as fh:
            r = list(csv.DictReader(fh, delimiter="\t"))
        seen = {}
        for x in r:
            if "Hs" in x.get("species", ""):
                seen.setdefault(x["official gene symbol"], "")
        apart["mouse_only_rows"] = sum(1 for x in r if "Hs" not in x.get("species", ""))
        return list(seen.items()), apart, name
    if lid == "mgi_ensembl":
        path, name = only(files, r"\.rpt$")
        seen = {}
        for line in open(path):
            f = line.rstrip("\n").split("\t")
            gid = next((x for x in f if ENS_GENE.match(x)), None)
            if gid:
                seen.setdefault(gid, f[1] if len(f) > 1 else "")
        return list(seen.items()), apart, name
    if lid == "allen_wmb":
        path, name = only(files, r"\.csv$")
        r = list(csv.DictReader(open(path)))
        return [(x["gene_identifier"], x.get("gene_symbol", "")) for x in r], apart, name
    raise KeyError(lid)


def read_tenx(path):
    with tarfile.open(path, "r:gz") as tar:
        for m in tar.getmembers():
            base = os.path.basename(m.name)
            if base in ("genes.tsv", "features.tsv.gz", "features.tsv"):
                raw = tar.extractfile(m).read()
                if base.endswith(".gz"):
                    raw = gzip.decompress(raw)
                rows = [l.split("\t") for l in raw.decode().splitlines() if l]
                return [(r[0], r[1]) for r in rows if len(r) < 3 or r[2] == "Gene Expression"]
    raise FileNotFoundError("no gene table in the archive")


def read_rds_table(path, columns):
    """Two columns of an R data frame in an .rds file, read by R (the environment named by IDTRACK_EXP_RSCRIPT)."""
    rscript = os.environ.get("IDTRACK_EXP_RSCRIPT", "Rscript")
    code = ("x <- readRDS(commandArgs(TRUE)[1]); if (!is.data.frame(x)) x <- as.data.frame(x); "
            f"write.table(x[, c({', '.join(repr(c) for c in columns)})], stdout(), sep='\\t', quote=FALSE, row.names=FALSE)")
    out = subprocess.run([rscript, "-e", code, path], check=True, capture_output=True, text=True).stdout
    rows = [l.split("\t") for l in out.splitlines()[1:] if l]
    seen = {}
    for r in rows:
        if r[0] and r[0] != "NA":
            seen.setdefault(r[0], r[1] if len(r) > 1 and r[1] != "NA" else "")
    return list(seen.items())


def read_celltypist(path, apart):
    """The features of a CellTypist model: the run of strings that follows the key 'feature_names_in_' or 'features'
    in the pickle (sklearn's array of feature names), read from the opcodes; else every gene-like string."""
    strings = pickle_strings(path)
    for key in ("features", "feature_names_in_"):
        if key in strings:
            i = strings.index(key) + 1
            run = []
            while i < len(strings) and strings[i] not in ("description", "classifier", "scaler", "n_features_in_",
                                                         "coef_", "intercept_", "classes_"):
                run.append(strings[i])
                i += 1
            if len(run) > 100:
                apart["read_by"] = f"strings after '{key}'"
                return [(s, "") for s in dict.fromkeys(run)]
    raise ValueError("no feature run found in the pickle's strings")


def read_transcriptformer(path):
    """The human gene tokens of TF-Sapiens' vocabulary member (JSON, a text list or an HDF5 file)."""
    with open(path, "rb") as fh:
        head = fh.read(8)
    if head.startswith(b"\x89HDF"):
        import h5py
        out = []
        with h5py.File(path, "r") as f:
            if "arrays" in f:  # one embedding per gene, the gene id as the member's name
                return [(k, "") for k in f["arrays"].keys() if k.startswith("ENSG")]

            def visit(name, obj):
                if hasattr(obj, "dtype") and obj.dtype.kind in "SO" and obj.ndim == 1:
                    vals = [v.decode() if isinstance(v, bytes) else str(v) for v in obj[:]]
                    if sum(1 for v in vals if v.startswith("ENSG")) > 1000:
                        out.extend(vals)
            f.visititems(visit)
        return [(k, "") for k in dict.fromkeys(out) if k.startswith("ENSG")]
    text = open(path, encoding="utf-8", errors="replace").read()
    try:
        d = json.loads(text)
        keys = list(d.keys()) if isinstance(d, dict) else list(d)
    except json.JSONDecodeError:
        keys = text.split()
    return [(k, "") for k in dict.fromkeys(str(k) for k in keys) if k.startswith("ENSG")]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", required=True)
    ap.add_argument("--only")
    a = ap.parse_args(argv)
    store = F.Store(a.data)
    out = os.path.join(a.data, "experiments", "vocabularies", "derived", "lists")
    os.makedirs(out, exist_ok=True)
    summary = []
    only_ids = set(a.only.split(",")) if a.only else None
    for row in roster.read():
        lid = row["list_id"]
        if only_ids and lid not in only_ids:
            continue
        files = store.files(lid)
        if not files:
            summary.append({"list_id": lid, "status": "not stored"})
            continue
        try:
            pairs, apart, name = read_list(lid, files)
        except Exception as e:  # recorded, never hidden
            summary.append({"list_id": lid, "status": f"unreadable: {e!r}"[:200]})
            continue
        sha = F.sha256_of(files[name])
        seen, rows = set(), []
        for tok, paired in pairs:
            tok = (tok or "").strip()
            if not tok or tok in seen:
                continue
            seen.add(tok)
            rows.append((tok, kind_of(tok), (paired or "").strip(), organism_of(tok)))
        with gzip.open(os.path.join(out, f"{lid}.tsv.gz"), "wt") as fh:
            fh.write("token\tkind\tpaired\torganism\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")
        kinds = {}
        for r in rows:
            kinds[r[1]] = kinds.get(r[1], 0) + 1
        summary.append({"list_id": lid, "status": "read", "file": name, "sha256": sha, "rows_read": len(pairs),
                        "tokens": len(rows), "kinds": json.dumps(kinds, sort_keys=True),
                        "set_apart": json.dumps(apart, sort_keys=True)})
        print(lid, len(rows), kinds, flush=True)
    cols = ["list_id", "status", "file", "sha256", "rows_read", "tokens", "kinds", "set_apart"]
    with open(os.path.join(out, "lists.tsv"), "w") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(summary)


if __name__ == "__main__":
    main()
