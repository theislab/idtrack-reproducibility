"""The reads of a library, read from the vendor's tar as stored, with each read's cell barcode and molecular identifier.

`prepare` reads the FASTQ files of every lane straight out of the stored tar (nothing is unpacked), corrects each
read's cell barcode (`barcodes.Corrector`; the priors from a first pass over read 1) and writes one FASTQ of the cDNA
reads (read 2) whose names carry the molecule: `<serial>_<barcode index>_<molecular identifier code>`. A read without a
cell barcode or with an `N` in its molecular identifier is not written; the counts of each are kept in the summary.
`every=k` keeps every k-th read pair (by serial number over all lanes), for the comparisons of tools on a part of a
library.
"""
import json
import os
import re
import subprocess
import tarfile
import time

from idtrack_reproducibility.experiments.recount import barcodes as BC


def members(tar_path):
    """The (read 1, read 2) FASTQ members of the tar, per lane, in name order."""
    with tarfile.open(tar_path) as t:
        names = sorted(m.name for m in t.getmembers() if m.isfile() and m.name.endswith(".fastq.gz"))
    r1 = [n for n in names if re.search(r"_R1_\d+\.fastq\.gz$", n)]
    pairs = []
    for n in r1:
        m = re.sub(r"_R1_(\d+)\.fastq\.gz$", r"_R2_\1.fastq.gz", n)
        if m not in names:
            raise SystemExit(f"{tar_path}: {n} has no read 2 ({m})")
        pairs.append((n, m))
    if not pairs:
        raise SystemExit(f"{tar_path}: no FASTQ files of read 1")
    return pairs


def _stream(tar_path, member):
    """A text stream of a gzipped member of the tar (tar to stdout, then parallel gzip)."""
    tar = subprocess.Popen(["tar", "-xOf", tar_path, member], stdout=subprocess.PIPE)
    unz = subprocess.Popen(["pigz", "-dc", "-p", "2"], stdin=tar.stdout, stdout=subprocess.PIPE)
    tar.stdout.close()
    return unz, tar


def fastq(stream):
    """(name, sequence, quality) of each record of a FASTQ text stream."""
    it = iter(stream)
    for head in it:
        seq = next(it)
        next(it)
        qual = next(it)
        yield head, seq.rstrip(b"\n"), qual.rstrip(b"\n")


def prepare(tar_path, barcode_list, out_fastq, summary_path, cb_length=16, umi_length=12, every=1, threads=4):
    """Write the tagged cDNA reads of a library (see the module); returns the summary."""
    t0 = time.time()
    pairs = members(tar_path)
    corr = BC.Corrector(BC.read_list(barcode_list))
    serial = 0
    for r1, _ in pairs:  # first pass: exact matches give the priors
        unz, tar = _stream(tar_path, r1)
        for i, line in enumerate(unz.stdout):
            if i % 4 == 1:
                if every == 1 or serial % every == 0:
                    corr.count(line[:cb_length].decode())
                serial += 1
        unz.wait(), tar.wait()
    counts = dict(pairs=0, kept=0, exact=0, corrected=0, no_barcode=0, umi_with_n=0, short_read1=0)
    os.makedirs(os.path.dirname(out_fastq), exist_ok=True)
    tmp = out_fastq + ".part"
    with open(tmp, "wb") as raw:
        gz = subprocess.Popen(["pigz", "-c", "-p", str(threads)], stdin=subprocess.PIPE, stdout=raw)
        out = gz.stdin
        serial = -1
        for r1, r2 in pairs:
            u1, t1 = _stream(tar_path, r1)
            u2, t2 = _stream(tar_path, r2)
            for (h1, s1, q1), (h2, s2, q2) in zip(fastq(u1.stdout), fastq(u2.stdout)):
                serial += 1
                if every > 1 and serial % every:
                    continue
                counts["pairs"] += 1
                if len(s1) < cb_length + umi_length:
                    counts["short_read1"] += 1
                    continue
                cb = s1[:cb_length].decode()
                i, how = corr.correct(cb, q1[:cb_length].decode())
                if i < 0:
                    counts["no_barcode"] += 1
                    continue
                u = BC.umi_code(s1[cb_length:cb_length + umi_length].decode())
                if u < 0:
                    counts["umi_with_n"] += 1
                    continue
                counts[how] += 1
                counts["kept"] += 1
                out.write(b"@%d_%d_%d\n%s\n+\n%s\n" % (serial, i, u, s2, q2))
            for p in (u1, t1, u2, t2):
                p.wait()
        out.close()
        if gz.wait() != 0:
            raise SystemExit("pigz failed")
    os.replace(tmp, out_fastq)
    summary = dict(tar=os.path.basename(tar_path), members=pairs, barcode_list=os.path.basename(barcode_list),
                   barcodes=len(corr.barcodes), every=every, cb_length=cb_length, umi_length=umi_length,
                   seconds=round(time.time() - t0, 1), **counts)
    with open(summary_path, "w") as fh:
        json.dump(summary, fh, indent=1)
    return summary
