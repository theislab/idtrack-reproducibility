"""Ensembl's transcript sequences of a release: reading them, the transcript table, and the selection of a gene's
transcripts for alignment.

A header of Ensembl's cDNA and ncRNA files reads `>ENST00000456328.2 cdna chromosome:GRCh38:1:11869:14409:1
gene:ENSG00000290825.1 gene_biotype:lncRNA transcript_biotype:lncRNA gene_symbol:DDX11L2 ...` (before release 76
without versions; the second word is the file's kind or, in old releases, the transcript's status). The transcript
table (`derived/<organism>/transcripts/<release>.tsv.gz`) holds one row per transcript of the release: id,
version, gene id, gene version, biotypes, the place of the header, length and the sha256 of the sequence in upper
case (the identical-sequence tier compares these).
"""
import gzip
import hashlib
import os

from idtrack_reproducibility.experiments.sequence import store as S
from idtrack_reproducibility.harness import harness_lib as H

COLUMNS = ["transcript_id", "transcript_version", "gene_id", "gene_version", "gene_biotype", "transcript_biotype",
           "seqname", "start", "end", "strand", "length", "sha256", "file"]


def split_version(x):
    if "." in x:
        a, b = x.rsplit(".", 1)
        if b.isdigit():
            return a, b
    return x, ""


def parse_header(line):
    """dict of one FASTA header line (without the leading `>`)."""
    f = line.split()
    tid, tv = split_version(f[0])
    out = dict(transcript_id=tid, transcript_version=tv, gene_id="", gene_version="", gene_biotype="",
               transcript_biotype="", seqname="", start="", end="", strand="")
    for w in f[1:]:
        k, _, v = w.partition(":")
        if k == "description":
            break  # the free text that follows may hold any word ("NCBI gene (formerly Entrezgene)")
        if not v:
            continue
        if k == "gene" and not out["gene_id"]:
            out["gene_id"], out["gene_version"] = split_version(v)
        elif k in ("gene_biotype", "transcript_biotype"):
            out[k] = v
        elif not out["seqname"] and v.count(":") >= 4 and k in ("chromosome", "scaffold", "primary_assembly",
                                                                 "supercontig", "contig", "plasmid", "group"):
            p = v.split(":")
            # <assembly>:<name>:<start>:<end>:<strand>
            out["seqname"], out["start"], out["end"] = p[1], p[2], p[3]
            out["strand"] = "+" if p[4] == "1" else "-"
    return out


def records(path):
    """(header dict, sequence) of every record of a gzipped FASTA file."""
    head, seq = None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if head is not None:
                    yield head, "".join(seq)
                head, seq = parse_header(line[1:].strip()), []
            else:
                seq.append(line.strip())
    if head is not None:
        yield head, "".join(seq)


def table_path(org, rel):
    return os.path.join(S.root(), "derived", org, "transcripts", f"{rel}.tsv.gz")


def make_table(org, rel, files, force=False):
    """Write the transcript table of a release from its stored FASTA files; returns its path (kept if it exists,
    unless `force`)."""
    out = table_path(org, rel)
    if os.path.exists(out) and not force:
        return out
    os.makedirs(os.path.dirname(out), exist_ok=True)
    rows, seen = [], set()
    for f in files:
        name = os.path.basename(f)
        for h, s in records(f):
            if h["transcript_id"] in seen:
                continue  # a transcript in both files is read once, from the first
            seen.add(h["transcript_id"])
            h.update(length=len(s), sha256=hashlib.sha256(s.upper().encode()).hexdigest(), file=name)
            rows.append([h[c] for c in COLUMNS])
    H.write_tsv_gz(out, COLUMNS, rows)
    return out


def read_table(org, rel, built=True):
    """{transcript_id: row} of a release's transcript table, with the transcripts built from the GTF and the genome
    where they exist (`genomic.py`; `built=False`: the release's files' transcripts only)."""
    out = {r["transcript_id"]: r for r in H.read_tsv(table_path(org, rel))}
    built = table_path(org, rel)[: -len(".tsv.gz")] + ".built.tsv.gz" if built else ""
    if built and os.path.exists(built):
        for r in H.read_tsv(built):
            out.setdefault(r["transcript_id"], r)
    return out


def write_selection(files, transcripts, fo, prefix):
    """Write the sequences of the given transcript ids (unversioned) to an open FASTA file, each named
    `<prefix><id>`; returns the number written."""
    want, n, seen = set(transcripts), 0, set()
    for f in files:
        for h, s in records(f):
            t = h["transcript_id"]
            if t in want and t not in seen:
                seen.add(t)
                fo.write(f">{prefix}{t}\n")
                for i in range(0, len(s), 80):
                    fo.write(s[i:i + 80] + "\n")
                n += 1
    return n
