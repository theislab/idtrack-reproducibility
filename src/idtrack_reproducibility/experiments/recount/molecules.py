"""Molecules and their genes under one release, and the cells (docs/experiments/recount.md, "Molecules").

A molecule is a (cell barcode, molecular identifier) pair with at least one uniquely aligned read. The molecules are
the same under every release (the alignment reads no annotation); only their genes differ. Under one release:

- `one`: the reads assigned to exactly one gene name one gene more often than any other (the gene is that one);
- `several`: the single-gene reads are tied between two or more genes (the genes are the tied ones), or there are no
  single-gene reads but reads assigned to several genes (the genes are the set most of those reads hold; a tie is the
  union of the tied sets);
- `none`: no read of the molecule is assigned to a gene.

Reads assigned to no gene do not vote. This is the vendor's rule for a molecule's gene (the gene most of its
confidently assigned reads support), with the ambiguous cases kept as `several` instead of dropped.

Output (`SCHEMA`), one row per molecule: `key` (int64, `barcodes.molecule_key`), `status` (`one`, `several`, `none`),
`genes` (gene ids without version, `;`-joined and sorted; empty for `none`), `n_reads` (uniquely aligned reads),
`n_support` (reads that support the genes).

Cells (`cells`): the barcodes whose number of molecules (all molecules: a count that reads no annotation) is at least
a tenth of the 99th percentile of the `EXPECTED_CELLS` barcodes with the most molecules: the vendor's cell calling of
2017 (Cell Ranger 2), here on molecules of any gene or none.
"""
import os

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from idtrack_reproducibility.experiments.recount import barcodes as BC

SCHEMA = pa.schema([("key", pa.int64()), ("status", pa.string()), ("genes", pa.string()), ("n_reads", pa.int32()),
                    ("n_support", pa.int32())])
EXPECTED_CELLS = 3000


def _filtered(genes, drop):
    """A read's gene list without the genes in `drop` (None when none is left)."""
    if genes is None:
        return None
    keep = [g for g in genes.split(",") if g not in drop]
    return ",".join(keep) if keep else None


def _codes(reads, drop):
    """The reads' gene lists as integer codes into a list of distinct gene lists (-1: no gene), filter applied."""
    genes = reads.column("genes")
    if pa.types.is_dictionary(genes.type):
        genes = genes.cast(pa.string())
    enc = pc.dictionary_encode(genes).combine_chunks()
    cats = enc.dictionary.to_pylist()
    code = enc.indices.fill_null(-1).to_numpy(zero_copy_only=False).astype(np.int64)
    if drop:
        new = [_filtered(c, drop) for c in cats]
        kept = sorted({c for c in new if c is not None})
        pos = {c: i for i, c in enumerate(kept)}
        remap = np.array([pos[c] if c is not None else -1 for c in new] + [-1], dtype=np.int64)
        code = remap[code]  # -1 indexes the appended -1
        cats = kept
    return code, cats


def _best(keys, code):
    """Per key: the codes with the most reads (ties kept), as (key, code, reads) rows."""
    c = pd.DataFrame({"key": keys, "code": code}).groupby(["key", "code"], sort=False).size().rename("c").reset_index()
    top = c.groupby("key", sort=False)["c"].transform("max")
    return c[c["c"] == top]


def from_reads(reads, drop=frozenset()):
    """Molecules from a table of reads (`key`, `genes` as featureCounts writes them); `drop`: genes removed (a
    filter)."""
    keys = reads.column("key").to_numpy().astype(np.int64)
    code, cats = _codes(reads, drop)
    multi = np.array([("," in c) for c in cats] + [False], dtype=bool)
    out_keys, n_reads = np.unique(keys, return_counts=True)
    status = np.full(len(out_keys), "none", dtype=object)
    gene_s = np.full(len(out_keys), "", dtype=object)
    support = np.zeros(len(out_keys), dtype=np.int64)

    def put(k, st, g, c):
        i = np.searchsorted(out_keys, np.asarray(k, dtype=np.int64))
        status[i], gene_s[i], support[i] = st, g, c

    names = np.array(cats + [""], dtype=object)
    is_single = (code >= 0) & ~multi[code]
    if is_single.any():
        best = _best(keys[is_single], code[is_single])
        n = best.groupby("key", sort=False)["code"].transform("size")
        one = best[n == 1]
        put(one["key"].to_numpy(), "one", names[one["code"].to_numpy()], one["c"].to_numpy())
        tie = best[n > 1]
        if len(tie):
            t = tie.assign(g=names[tie["code"].to_numpy()]).groupby("key", sort=True).agg(
                genes=("g", lambda x: ";".join(sorted(x))), c=("c", "sum"))
            put(t.index.to_numpy(), "several", t["genes"].to_numpy(), t["c"].to_numpy())
    is_multi = (code >= 0) & multi[code]
    if is_multi.any():
        rest = is_multi & ~np.isin(keys, keys[is_single])
        if rest.any():
            best = _best(keys[rest], code[rest])
            t = best.assign(g=names[best["code"].to_numpy()]).groupby("key", sort=True).agg(
                genes=("g", lambda x: ";".join(sorted(set(",".join(x).split(","))))), c=("c", "sum"))
            put(t.index.to_numpy(), "several", t["genes"].to_numpy(), t["c"].to_numpy())
    out = pd.DataFrame({"key": out_keys, "status": status, "genes": gene_s, "n_reads": n_reads.astype(np.int32),
                        "n_support": support.astype(np.int32)})
    return pa.Table.from_pandas(out[["key", "status", "genes", "n_reads", "n_support"]], schema=SCHEMA,
                                preserve_index=False)


CHUNK_READS = 80_000_000  # reads per chunk of barcodes: the molecule rule holds one chunk in memory


def chunks(dataset, chunk_reads=CHUNK_READS):
    """Ranges of barcode indices [lo, hi) that split the reads of a per-read table into parts of about `chunk_reads`
    (the barcode is the high part of the molecule key, so a range of barcodes is a range of keys); the reads per
    barcode are counted batch by batch, so the whole table is never in memory."""
    counts = np.zeros(1, dtype=np.int64)
    for batch in dataset.to_batches(columns=["key"]):
        cb = batch.column("key").to_numpy() >> BC.UMI_BITS
        if len(cb):
            c = np.bincount(cb)
            if len(c) > len(counts):
                counts = np.concatenate([counts, np.zeros(len(c) - len(counts), dtype=np.int64)])
            counts[:len(c)] += c
    cum = np.cumsum(counts)
    total = int(cum[-1])
    edges = [0]
    for k in range(1, -(-total // chunk_reads) if total else 1):
        edges.append(int(np.searchsorted(cum, k * chunk_reads)) + 1)
    edges.append(len(counts))
    edges = sorted(set(edges))
    return [(lo, hi) for lo, hi in zip(edges, edges[1:])]


def key_range(lo, hi):
    import pyarrow.dataset as ds
    return (ds.field("key") >= (lo << BC.UMI_BITS)) & (ds.field("key") < (hi << BC.UMI_BITS))


def molecules(assign_parquet, out, drop=frozenset(), chunk_reads=CHUNK_READS, cells=True):
    """The molecule table of a per-read table, computed per range of barcodes (a molecule's reads share its barcode,
    so each part is complete), the parts written in key order; and the cells of the alignment (`cells.tsv` beside the
    rules' folders) if they are not there yet."""
    import pyarrow.dataset as ds
    d = ds.dataset(assign_parquet)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    writer = pq.ParquetWriter(out + ".part", SCHEMA, compression="zstd")
    keys = []
    for lo, hi in chunks(d, chunk_reads):
        t = from_reads(d.to_table(columns=["key", "genes"], filter=key_range(lo, hi)), drop)
        writer.write_table(t)
        keys.append(t.column("key").to_numpy())
    writer.close()
    os.replace(out + ".part", out)
    cells_path = os.path.join(os.path.dirname(os.path.dirname(out)), "cells.tsv")
    if cells and not os.path.exists(cells_path):
        write_cells(np.concatenate(keys), cells_path)
    return out


def call_cells(keys, expected=EXPECTED_CELLS):
    """(barcode index, molecules) of the called cells, by the rule of the module."""
    cb, _ = BC.split_key(keys)
    idx, n = np.unique(cb, return_counts=True)
    order = np.argsort(-n, kind="stable")
    top = n[order[:expected]]
    m = np.percentile(top, 99) if len(top) else 0
    keep = n >= m / 10.0
    return idx[keep], n[keep]


def write_cells(keys, path, barcode_list=None):
    idx, n = call_cells(keys)
    pd.DataFrame({"barcode_index": idx, "molecules": n}).sort_values("molecules", ascending=False).to_csv(
        path + ".part", sep="\t", index=False)
    os.replace(path + ".part", path)
    return path
