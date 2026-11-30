"""Checks of the instrument (docs/experiments/recount.md, "Checks of the instrument").

- `starsolo_reads`: the read-1 FASTQ (corrected barcode and molecular identifier, as `reads.py` named each read) of a
  prepared part of a library, so that STARsolo can count the same reads;
- `starsolo_genes`: each read's gene by STARsolo (the `GX` tag of its BAM) as a table (`serial`, `genes`);
- `reads_agree`: two per-read assignments of the same reads (by serial number) side by side, with the counts of
  agreement (same single gene, both none, one none, different genes, several);
- `vendor_molecules`: the vendor's own per-molecule file (`molecule_info.h5`: barcode, molecular identifier, gene)
  as molecule keys, to set beside a molecule table of the vendor's release.
"""
import os
import subprocess

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from idtrack_reproducibility.experiments.recount import barcodes as BC


def starsolo_reads(cdna_fastq, barcode_list, out_fastq, cb_length=16, umi_length=12):
    bars = BC.read_list(barcode_list)
    src = subprocess.Popen(["pigz", "-dc", cdna_fastq], stdout=subprocess.PIPE)
    with open(out_fastq + ".part", "wb") as raw:
        gz = subprocess.Popen(["pigz", "-c", "-p", "2"], stdin=subprocess.PIPE, stdout=raw)
        it = iter(src.stdout)
        q = b"I" * (cb_length + umi_length)
        for head in it:
            next(it), next(it), next(it)
            serial, cb, umi = head[1:].split(b" ")[0].rstrip(b"\n").split(b"_")
            seq = bars[int(cb)].encode() + BC.umi_text(int(umi), umi_length).encode()
            gz.stdin.write(b"%s%s\n+\n%s\n" % (head, seq, q))
        gz.stdin.close()
        gz.wait()
    src.wait()
    os.replace(out_fastq + ".part", out_fastq)
    return out_fastq


def starsolo_genes(bam, out):
    """serial and STARsolo's gene of each read (`GX`; `-` or absent: none) of a BAM."""
    p = subprocess.Popen(["samtools", "view", bam], stdout=subprocess.PIPE, text=True)
    serial, genes = [], []
    for line in p.stdout:
        f = line.rstrip("\n").split("\t")
        gx = next((t[5:] for t in f[11:] if t.startswith("GX:Z:")), "-")
        serial.append(int(f[0].split("_")[0]))
        genes.append(None if gx == "-" else gx.replace(";", ","))
    p.wait()
    pq.write_table(pa.table({"serial": pa.array(serial, pa.int64()), "genes": pa.array(genes, pa.string())}), out)
    return out


def _kind(g):
    if not isinstance(g, str):
        return "none"
    return "several" if "," in g else "one"


def reads_agree(a, b):
    """Counts of the reads two assignments share, by agreement; and the joined table."""
    ta = pq.read_table(a, columns=["serial", "genes"]).to_pandas()
    tb = pq.read_table(b, columns=["serial", "genes"]).to_pandas()
    for t in (ta, tb):
        t["genes"] = t["genes"].astype(object)
    m = ta.merge(tb, on="serial", how="outer", suffixes=("_a", "_b"), indicator=True)
    ka = m["genes_a"].map(_kind)
    kb = m["genes_b"].map(_kind)
    m["genes_a"] = m["genes_a"].where(ka != "none", None)
    m["genes_b"] = m["genes_b"].where(kb != "none", None)
    agree = np.select(
        [m["_merge"] != "both",
         (ka == "none") & (kb == "none"),
         (ka == "one") & (kb == "one") & (m["genes_a"] == m["genes_b"]),
         (ka == "one") & (kb == "one"),
         (ka == "none") | (kb == "none")],
        ["aligned_in_one_only", "both_none", "same_gene", "different_gene", "gene_vs_none"], "several_involved")
    m["agree"] = agree
    return m["agree"].value_counts().to_dict(), m


def vendor_molecules(h5, umi_length=12):
    """The vendor's molecules: key (with this experiment's barcode list order: by barcode sequence), gene, reads."""
    import h5py
    with h5py.File(h5) as f:
        bars = np.array([x.decode() for x in f["barcodes"][:]])
        feats = np.array([x.decode() for x in f["features/id"][:]])
        bi = f["barcode_idx"][:]
        fi = f["feature_idx"][:]
        umi = f["umi"][:].astype(np.int64)
        count = f["count"][:]
        cells = f["barcode_info/pass_filter"][:, 0]
    return pd.DataFrame({"barcode": bars[bi], "umi": umi, "gene": feats[fi], "reads": count,
                         "cell": np.isin(bi, cells)})
