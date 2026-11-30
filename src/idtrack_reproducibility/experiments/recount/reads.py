"""The reads of a library, read from the stored file as it is, with each read's cell barcode and molecular identifier.

`prepare` reads every read of the library straight out of the stored file (nothing is unpacked), corrects each read's
cell barcode (`barcodes.Corrector`; the priors from a first pass) and writes one FASTQ of the cDNA reads whose names
carry the molecule: `<serial>_<barcode index>_<molecular identifier code>`. A read without a cell barcode or with an
`N` in its molecular identifier is not written; the counts of each are kept in the summary. The layouts
(`sources.CHEMISTRY`, `layout`):

- `r1` (v2 and later): per lane, read 1 holds the barcode then the molecular identifier, read 2 the cDNA;
- `v1` (the vendor's first chemistry): per lane, the `RA` file interleaves the cDNA read and the molecular
  identifier's read, and an index read holds the barcode (the index file whose reads are as long as a barcode: `I1`
  in the vendor's 2016 libraries; the other holds the sample index);
- `bam` (a library whose reads the vendor publishes only as its BAM): each primary record (aligned or not) gives the
  cDNA read as sequenced (a record on the reverse strand is turned back) and the vendor's raw barcode and molecular
  identifier with their qualities (tags `CR`, `CY`, `UR`, `UY`); the vendor's own correction (`CB`, `UB`) is not read.

`every=k` keeps every k-th read (by serial number), for the comparisons of tools on a part of a library.
"""
import json
import os
import re
import subprocess
import tarfile
import time

from idtrack_reproducibility.experiments.recount import barcodes as BC

_RC = bytes.maketrans(b"ACGTN", b"TGCAN")


def _first_length(tar_path, member):
    unz, tar = _stream(tar_path, member)
    unz.stdout.readline()
    n = len(unz.stdout.readline().rstrip(b"\n"))
    unz.kill(), tar.kill()
    return n


def members(tar_path, layout="r1", cb_length=None):
    """The FASTQ members of the tar, per lane, in name order: (read 1, read 2) for `r1`; for `v1` (RA, the index file
    whose reads are as long as a barcode: `I1` in the vendor's 2016 libraries, the other index file holding the sample
    index)."""
    with tarfile.open(tar_path) as t:
        names = sorted(m.name for m in t.getmembers() if m.isfile() and m.name.endswith(".fastq.gz"))
    if layout == "r1":
        first = [n for n in names if re.search(r"_R1_\d+\.fastq\.gz$", n)]
        pairs = [(n, re.sub(r"_R1_(\d+)\.fastq\.gz$", r"_R2_\1.fastq.gz", n)) for n in first]
    elif layout == "v1":
        first = [n for n in names if re.search(r"read-RA_", n)]
        pairs = []
        for n in first:
            cands = [n.replace("read-RA_", f"read-{i}_") for i in ("I1", "I2")]
            cands = [c for c in cands if c in names]
            fit = [c for c in cands if cb_length is None or _first_length(tar_path, c) == cb_length]
            pairs.append((n, fit[0] if fit else (cands[0] if cands else n.replace("read-RA_", "read-I1_"))))
    else:
        raise SystemExit(f"no FASTQ layout {layout}")
    for a, b in pairs:
        if b not in names:
            raise SystemExit(f"{tar_path}: {a} has no partner {b}")
    if not pairs:
        raise SystemExit(f"{tar_path}: no FASTQ files of layout {layout}")
    return pairs


def _stream(tar_path, member):
    """A byte stream of a gzipped member of the tar (tar to stdout, then parallel gzip)."""
    tar = subprocess.Popen(["tar", "-xOf", tar_path, member], stdout=subprocess.PIPE)
    unz = subprocess.Popen(["pigz", "-dc", "-p", "2"], stdin=tar.stdout, stdout=subprocess.PIPE)
    tar.stdout.close()
    return unz, tar


def fastq(stream):
    """(name, sequence, quality) of each record of a FASTQ byte stream."""
    it = iter(stream)
    for head in it:
        seq = next(it)
        next(it)
        qual = next(it)
        yield head, seq.rstrip(b"\n"), qual.rstrip(b"\n")


def records(path, layout, cb_length, umi_length):
    """(barcode, barcode quality, molecular identifier, cDNA sequence, cDNA quality) of every read of the library, in
    the file's order; the barcode as text, the rest as bytes."""
    if layout == "bam":
        p = subprocess.Popen(["samtools", "view", "-F", "0x900", path], stdout=subprocess.PIPE)
        for line in p.stdout:
            f = line.rstrip(b"\n").split(b"\t")
            tags = {t[:2]: t[5:] for t in f[11:]}
            if b"CR" not in tags or b"UR" not in tags:
                yield None, None, None, None, None
                continue
            seq, qual = f[9], f[10]
            if int(f[1]) & 16:
                seq, qual = seq.translate(_RC)[::-1], qual[::-1]
            yield (tags[b"CR"].decode(), tags.get(b"CY", b"I" * len(tags[b"CR"])).decode(), tags[b"UR"], seq, qual)
        p.wait()
        return
    for a, b in members(path, layout, cb_length):
        ua, ta = _stream(path, a)
        ub, tb = _stream(path, b)
        if layout == "r1":
            for (_, s1, q1), (_, s2, q2) in zip(fastq(ua.stdout), fastq(ub.stdout)):
                if len(s1) < cb_length + umi_length:
                    yield None, None, None, None, None
                    continue
                yield s1[:cb_length].decode(), q1[:cb_length].decode(), s1[cb_length:cb_length + umi_length], s2, q2
        else:  # v1: RA interleaves cDNA (first) and molecular identifier (second); I2 holds the barcode
            ra = fastq(ua.stdout)
            for (_, sb, qb) in fastq(ub.stdout):
                _, sc, qc = next(ra)
                _, su, _ = next(ra)
                yield sb[:cb_length].decode(), qb[:cb_length].decode(), su[:umi_length], sc, qc
        for x in (ua, ta, ub, tb):
            x.wait()


def prepare(path, barcode_list, out_fastq, summary_path, cb_length=16, umi_length=12, every=1, threads=4,
            layout="r1"):
    """Write the tagged cDNA reads of a library (see the module); returns the summary."""
    t0 = time.time()
    corr = BC.Corrector(BC.read_list(barcode_list))
    for serial, (cb, _, _, _, _) in enumerate(records(path, layout, cb_length, umi_length)):  # priors
        if cb is not None and (every == 1 or serial % every == 0):
            corr.count(cb)
    counts = dict(reads=0, kept=0, exact=0, corrected=0, no_barcode=0, umi_with_n=0, short_or_untagged=0)
    os.makedirs(os.path.dirname(out_fastq), exist_ok=True)
    tmp = out_fastq + ".part"
    with open(tmp, "wb") as raw:
        gz = subprocess.Popen(["pigz", "-c", "-p", str(threads)], stdin=subprocess.PIPE, stdout=raw)
        out = gz.stdin
        for serial, (cb, cq, umi, seq, qual) in enumerate(records(path, layout, cb_length, umi_length)):
            if every > 1 and serial % every:
                continue
            counts["reads"] += 1
            if cb is None:
                counts["short_or_untagged"] += 1
                continue
            i, how = corr.correct(cb, cq)
            if i < 0:
                counts["no_barcode"] += 1
                continue
            u = BC.umi_code(umi.decode())
            if u < 0 or len(umi) != umi_length:
                counts["umi_with_n"] += 1
                continue
            counts[how] += 1
            counts["kept"] += 1
            out.write(b"@%d_%d_%d\n%s\n+\n%s\n" % (serial, i, u, seq, qual))
        out.close()
        if gz.wait() != 0:
            raise SystemExit("pigz failed")
    os.replace(tmp, out_fastq)
    summary = dict(source=os.path.basename(path), layout=layout, barcode_list=os.path.basename(barcode_list),
                   barcodes=len(corr.barcodes), every=every, cb_length=cb_length, umi_length=umi_length,
                   seconds=round(time.time() - t0, 1), **counts)
    if layout != "bam":
        summary["members"] = members(path, layout, cb_length)
    with open(summary_path, "w") as fh:
        json.dump(summary, fh, indent=1)
    return summary
