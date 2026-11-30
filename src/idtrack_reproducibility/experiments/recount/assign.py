"""Each aligned read's genes under one release: featureCounts (Subread) with a stated rule, read by read.

The rules (`RULES`; docs/experiments/recount.md, "The assignment rule"), each featureCounts' options on one GTF:

- `exon50` (the experiment's rule): a read is assigned to every gene whose exons, on the read's strand (the cDNA read
  is sense: `-s 1`), hold at least half of the read's bases (`--fracOverlap 0.5`; the bases are the read's sequenced
  bases, soft-clipped ones included; the exons of a gene are the union of its transcripts' exons, and the overlap is
  summed over them, so a spliced read counts its bases in both exons). Each gene is judged on its own (`-O`): a read
  that two overlapping genes of the same strand both hold is assigned to both, and the molecule rule
  (`molecules.py`) decides; a read antisense to every gene, intronic or intergenic is assigned to none.
- `genebody50`: the same on the genes' spans (`-t gene`: exons and introns), the counting of intronic reads that the
  vendor's software does by default since 2022.
- `exon1`: one base of an exon on the read's strand is enough (featureCounts' default overlap).
- `antisense_genebody50`: `genebody50` on the opposite strand: the genes a read is antisense to.

Unassigned reads are kept with their class (`read_classes`): `exonic` (assigned under `exon50`), `intronic` (assigned
under `genebody50` only), `antisense` (in no gene's span on its strand, in a gene's span on the other), `intergenic`.
The alignment itself is kept as well, so that another rule (an intron-counting one) is an assignment pass, never a new
alignment.

Because each gene is judged on its own, removing genes from a GTF (a biotype filter) removes them from the reads'
gene sets and changes nothing else: a filter is applied to the stored assignment, never by a new run.

Output (`SCHEMA`): one row per aligned read: `serial` (the read pair's number in the library), `key` (the molecule:
`barcodes.molecule_key`), `genes` (the genes, comma-separated in featureCounts' order, or null). The text that
featureCounts writes is read in blocks and removed when the table is complete.
"""
import os
import shutil
import subprocess

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as pv
import pyarrow.parquet as pq

from idtrack_reproducibility.experiments.recount import barcodes as BC

FEATURECOUNTS_VERSION = "2.1.1"
RULES = {
    "exon50": ["-t", "exon", "-g", "gene_id", "-O", "--fracOverlap", "0.5"],
    "genebody50": ["-t", "gene", "-g", "gene_id", "-O", "--fracOverlap", "0.5"],
    "exon1": ["-t", "exon", "-g", "gene_id", "-O"],
    "antisense_genebody50": ["-t", "gene", "-g", "gene_id", "-O", "--fracOverlap", "0.5"],
}
ANTISENSE = frozenset({"antisense_genebody50"})  # rules counted on the strand opposite the cDNA read's
# The class of a read under one release, from its assignments under the rules (`read_classes`):
CLASSES = ("exonic", "intronic", "antisense", "intergenic")
SCHEMA = pa.schema([("serial", pa.int64()), ("key", pa.int64()), ("genes", pa.dictionary(pa.int32(), pa.string()))])


def command(bam, gtf, rule, work, threads, strand="+"):
    s = {"+": "1", "-": "2"}[strand]
    if rule in ANTISENSE:
        s = {"1": "2", "2": "1"}[s]
    return ["featureCounts", "-a", gtf, "-o", os.path.join(work, "counts.txt"), "-s", s, *RULES[rule], "-T",
            str(threads), "-R", "CORE", "--Rpath", work, bam]


def parse_core(core_path, out, block=1 << 26):
    """featureCounts' per-read text (`-R CORE`) as the table of `SCHEMA`."""
    opts = pv.ReadOptions(column_names=["name", "status", "n", "targets"], block_size=block)
    parse = pv.ParseOptions(delimiter="\t", quote_char=False)
    conv = pv.ConvertOptions(column_types={"name": pa.string(), "status": pa.string(), "n": pa.int32(),
                                           "targets": pa.string()})
    reader = pv.open_csv(core_path, read_options=opts, parse_options=parse, convert_options=conv)
    tmp = out + ".part"
    writer = pq.ParquetWriter(tmp, SCHEMA, compression="zstd")
    rows = 0
    for batch in reader:
        parts = pc.split_pattern(batch.column("name"), "_")
        serial = pc.cast(pc.list_element(parts, 0), pa.int64())
        cb = pc.cast(pc.list_element(parts, 1), pa.int64())
        umi = pc.cast(pc.list_element(parts, 2), pa.int64())
        key = pc.bit_wise_or(pc.shift_left(cb, BC.UMI_BITS), umi)
        assigned = pc.equal(batch.column("status"), "Assigned")
        genes = pc.if_else(assigned, batch.column("targets"), pa.scalar(None, pa.string()))
        writer.write_table(pa.table({"serial": serial, "key": key, "genes": pc.dictionary_encode(genes)}, schema=SCHEMA))
        rows += batch.num_rows
    writer.close()
    os.replace(tmp, out)
    return rows


def assign(bam, gtf, rule, out, work, threads, strand="+"):
    if rule not in RULES:
        raise SystemExit(f"unknown rule {rule}: one of {sorted(RULES)}")
    os.makedirs(work, exist_ok=True)
    core = os.path.join(work, os.path.basename(bam) + ".featureCounts")
    if not os.path.exists(os.path.join(work, "done")):
        subprocess.run(command(bam, gtf, rule, work, threads, strand), check=True)
        open(os.path.join(work, "done"), "w").write("featureCounts complete\n")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    parse_core(core, out)
    summary = os.path.join(work, "counts.txt.summary")
    if os.path.exists(summary):
        shutil.copyfile(summary, out.replace(".parquet", ".featurecounts_summary.txt"))
    shutil.rmtree(work)  # featureCounts' per-read text: the table holds it
    return out


def read_classes(exon50, genebody50, antisense, out, chunk_reads=None):
    """Per aligned read under one release: `serial`, `key`, `class` (`CLASSES`), from its three assignments, joined
    by the read's serial number (featureCounts' threads write the reads in an order that differs between runs), one
    range of barcodes at a time (`molecules.chunks`), so that a large library is never held whole."""
    import numpy as np
    import pyarrow.dataset as ds
    from idtrack_reproducibility.experiments.recount import molecules as MO
    sets = {k: ds.dataset(p) for k, p in (("e", exon50), ("g", genebody50), ("a", antisense))}
    counts = np.zeros(len(CLASSES), dtype=np.int64)
    writer = None
    for lo, hi in MO.chunks(sets["e"], chunk_reads or MO.CHUNK_READS):
        cols = {}
        for name, d in sets.items():
            x = d.to_table(columns=["serial", "key", "genes"], filter=MO.key_range(lo, hi))
            serial = x.column("serial").to_numpy()
            order = np.argsort(serial, kind="stable")
            cols[name] = (serial[order], x.column("key").to_numpy()[order],
                          x.column("genes").is_valid().to_numpy(zero_copy_only=False)[order])
        serial, key, _ = cols["e"]
        for k in ("g", "a"):
            if not np.array_equal(serial, cols[k][0]):
                raise SystemExit("the three assignments do not hold the same reads")
        has = {k: v[2] for k, v in cols.items()}
        cls = np.where(has["e"], 0, np.where(has["g"], 1, np.where(has["a"], 2, 3))).astype(np.int8)
        tab = pa.table({"serial": pa.array(serial), "key": pa.array(key),
                        "class": pa.DictionaryArray.from_arrays(pa.array(cls), pa.array(list(CLASSES)))})
        if writer is None:
            writer = pq.ParquetWriter(out + ".part", tab.schema, compression="zstd")
        writer.write_table(tab)
        counts += np.bincount(cls, minlength=len(CLASSES))
    if writer is not None:
        writer.close()
    os.replace(out + ".part", out)
    return {c: int(counts[i]) for i, c in enumerate(CLASSES)}
