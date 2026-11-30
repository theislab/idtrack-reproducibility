"""Prepare the two tables for the instrument: the shared samples, the genes of each release, log expression.

    python -m idtrack_reproducibility.experiments.expression_twice.prepare [--chunk 1000]

Writes, in `<experiments>/expression_twice/prepared/` (rebuildable from the store):

- `samples.tsv`: every sample id of either per-sample table (`sample`, `in_old`, `in_new`, `shared`, `tissue`: the
  later release's SMTSD, `tissue_old`: the earlier one's, `counted`: its tissue has `min_tissue_samples` shared
  samples or more);
- `genes_<release>.tsv`: the rows of the release's table in table order (`row`, `gene` as written, `id` without
  version, `version`, `symbol` (the table's `Description`), `biotype`, `chrom`, `start`, `end`, `strand`, `exons`
  (sha256 of the collapsed exons of the makers' gene-model file), `exon_bp`, `mean_tpm` over the shared samples,
  `evaluable`, `best_tissue` and `best_share` (the counted tissue where the most shared samples exceed the TPM bound,
  and that share));
- `log_<release>.npy`: float32, genes by shared samples (in `samples.tsv` order), log2(TPM + 1).

An id of GENCODE's copy of a pseudo-autosomal gene on Y keeps its suffix (`ENSG..._PAR_Y`) in `id`, so that the copy
on X and the copy on Y are two rows of the table, as GENCODE writes them.
"""
import argparse
import gzip
import hashlib
import json
import os
import re
import sys
import time
import tomllib

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments.expression_twice import sources, store

HERE = os.path.dirname(os.path.abspath(__file__))


def thresholds():
    with open(os.path.join(HERE, "thresholds.toml"), "rb") as fh:
        return tomllib.load(fh)


def out(*parts):
    p = os.path.join(store.base(), "prepared", *parts)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    return p


def split_id(gene):
    """(id without version, version) of an id as GENCODE writes it, its `_PAR_Y` suffix kept on the id."""
    m = re.match(r"^(ENS[A-Z]*G\d+)\.(\d+)(_PAR_Y)?$", gene)
    if not m:
        return gene, ""
    return m.group(1) + (m.group(3) or ""), m.group(2)


def gct_header(path):
    with gzip.open(path, "rt") as fh:
        fh.readline()
        fh.readline()
        return fh.readline().rstrip("\n").split("\t")


ATTR = re.compile(r'(\S+) "([^"]*)"')


def read_gtf(path):
    """The genes of a makers' collapsed gene-model file: one row per gene with its span and the digest of its exons."""
    genes, exons = {}, {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] not in ("gene", "exon"):
                continue
            a = dict(ATTR.findall(f[8]))
            g = a["gene_id"]
            if f[2] == "gene":
                genes[g] = dict(gene=g, biotype=a.get("gene_type", ""), gtf_symbol=a.get("gene_name", ""),
                                chrom=f[0], start=int(f[3]), end=int(f[4]), strand=f[6])
            else:
                exons.setdefault(g, []).append((int(f[3]), int(f[4])))
    rows = []
    for g, d in genes.items():
        ex = sorted(exons.get(g, []))
        d["exons"] = hashlib.sha256((d["chrom"] + d["strand"] + json.dumps(ex)).encode()).hexdigest()[:16]
        d["exon_bp"] = sum(e - s + 1 for s, e in ex)
        rows.append(d)
    return pd.DataFrame(rows)


def samples_table(th):
    old_ids = gct_header(store.local(sources.RELEASES[sources.OLD]["tpm"]))[2:]
    new_ids = gct_header(store.local(sources.RELEASES[sources.NEW]["tpm"]))[2:]
    attr_new = pd.read_csv(store.local(sources.RELEASES[sources.NEW]["samples"]), sep="\t", usecols=["SAMPID", "SMTSD"],
                           dtype=str)
    attr_old = pd.read_csv(store.local(sources.RELEASES[sources.OLD]["samples"]), sep="\t", usecols=["SAMPID", "SMTSD"],
                           dtype=str)
    s = pd.DataFrame({"sample": sorted(set(old_ids) | set(new_ids))})
    s["in_old"] = s["sample"].isin(set(old_ids))
    s["in_new"] = s["sample"].isin(set(new_ids))
    s["shared"] = s["in_old"] & s["in_new"]
    s = s.merge(attr_new.rename(columns={"SAMPID": "sample", "SMTSD": "tissue"}), on="sample", how="left")
    s = s.merge(attr_old.rename(columns={"SAMPID": "sample", "SMTSD": "tissue_old"}), on="sample", how="left")
    n = s[s["shared"]].groupby("tissue").size()
    big = set(n[n >= th["samples"]["min_tissue_samples"]].index)
    s["counted"] = s["shared"] & s["tissue"].isin(big)
    return s


def log_matrix(release, shared, tissues, counted, th, chunk, log):
    """Stream one per-sample table: log2(TPM + 1) of the shared samples into `log_<release>.npy`, and per gene its mean
    TPM and its evaluability (module docstring)."""
    path = store.local(sources.RELEASES[release]["tpm"])
    header = gct_header(path)
    col = {c: i for i, c in enumerate(header)}
    use = [col[s] for s in shared]
    with gzip.open(path, "rt") as fh:
        fh.readline()
        ngenes = int(fh.readline().split("\t")[0])
    mm = np.lib.format.open_memmap(out(f"log_{release}.npy") + ".tmp.npy", mode="w+", dtype=np.float32,
                                   shape=(ngenes, len(shared)))
    tcode, tnames = pd.factorize(pd.Series(tissues))
    ok = np.asarray(counted)
    names, descs, means, best_share, best_t = [], [], [], [], []
    bound, i, t0 = th["evaluable"]["tpm"], 0, time.time()
    reader = pd.read_csv(path, sep="\t", skiprows=2, header=0, usecols=[0, 1] + use, chunksize=chunk,
                         dtype={header[0]: str, header[1]: str}, engine="c")
    for df in reader:
        names.extend(df.iloc[:, 0].tolist())
        descs.extend(df.iloc[:, 1].tolist())
        x = df[[header[c] for c in use]].to_numpy(dtype=np.float32)
        means.extend(x.mean(axis=1).tolist())
        above = (x > bound)
        share = np.zeros((x.shape[0], len(tnames)), dtype=np.float32)
        for k in range(len(tnames)):
            m = (tcode == k) & ok
            if m.any():
                share[:, k] = above[:, m].mean(axis=1)
        best_t.extend(tnames[share.argmax(axis=1)].tolist())
        best_share.extend(share.max(axis=1).tolist())
        mm[i:i + x.shape[0]] = np.log2(x + 1.0)
        i += x.shape[0]
        log(f"{release}: {i:,} of {ngenes:,} rows, {time.time() - t0:.0f} s")
    if i != ngenes:
        raise SystemExit(f"{release}: {i} rows read, {ngenes} announced")
    mm.flush()
    del mm
    os.replace(out(f"log_{release}.npy") + ".tmp.npy", out(f"log_{release}.npy"))
    g = pd.DataFrame({"row": range(ngenes), "gene": names, "symbol": descs, "mean_tpm": means,
                      "best_tissue": best_t, "best_share": best_share})
    g["evaluable"] = g["best_share"] >= th["evaluable"]["share"]
    return g


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--chunk", type=int, default=1000)
    a = ap.parse_args(argv)
    th = thresholds()
    log = lambda m: print(m, flush=True)  # noqa: E731
    t0 = time.time()
    s = samples_table(th)
    s.to_csv(out("samples.tsv"), sep="\t", index=False)
    sh = s[s["shared"]].reset_index(drop=True)
    log(f"samples: {int(s['in_old'].sum())} earlier, {int(s['in_new'].sum())} later, {len(sh)} shared, "
        f"{int(sh['counted'].sum())} in counted tissues ({sh.loc[sh['counted'], 'tissue'].nunique()} tissues)")
    meta = dict(shared=len(sh), counted=int(sh["counted"].sum()))
    for release in (sources.OLD, sources.NEW):
        g = log_matrix(release, sh["sample"].tolist(), sh["tissue"].tolist(), sh["counted"].tolist(), th, a.chunk, log)
        ids = g["gene"].map(split_id)
        g["id"] = [x[0] for x in ids]
        g["version"] = [x[1] for x in ids]
        gtf = read_gtf(store.local(sources.RELEASES[release]["gtf"]))
        missing = set(g["gene"]) - set(gtf["gene"])
        if missing:
            raise SystemExit(f"{release}: {len(missing)} rows of the table are not in the gene-model file")
        g = g.merge(gtf, on="gene", how="left")
        cols = ["row", "gene", "id", "version", "symbol", "gtf_symbol", "biotype", "chrom", "start", "end", "strand",
                "exons", "exon_bp", "mean_tpm", "evaluable", "best_tissue", "best_share"]
        g[cols].to_csv(out(f"genes_{release}.tsv"), sep="\t", index=False)
        meta[release] = dict(rows=len(g), evaluable=int(g["evaluable"].sum()),
                             symbol_differs_from_gtf=int((g["symbol"] != g["gtf_symbol"]).sum()))
        log(f"{release}: {meta[release]}")
    meta["seconds"] = round(time.time() - t0, 1)
    with open(out("prepare.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
