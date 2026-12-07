"""The files of Ensembl's FTP the sequence experiment reads, found from the stored folder listings.

Per organism and release: the transcript sequences (`fasta/<organism>/cdna/*.cdna.all.fa.gz` and
`fasta/<organism>/ncrna/*.ncrna.fa.gz`), the main GTF (`gtf/<organism>/<Species>.<assembly>.<release>.gtf.gz`:
chromosomes and unplaced scaffolds, no patches, the file the truth store's exon tables are made from), and the genome
of an assembly (`fasta/<organism>/dna/*.dna.primary_assembly.fa.gz`, else `*.dna.toplevel.fa.gz` where Ensembl writes
no whole primary-assembly file: an assembly without patches or alternative loci, or one with per-chromosome
primary-assembly files only, whose folder lists no alternative sequences).
"""
import re

from idtrack_reproducibility.experiments.sequence import store as S

FOLDER = S.HOST + "release-{rel}/{kind}/{org}/"


def folder(org, rel, kind, sub=""):
    f = FOLDER.format(rel=rel, kind=kind, org=org)
    return f + (sub.strip("/") + "/" if sub else "")


def _one(rows, pattern, what):
    hits = [(n, b) for n, b, _ in rows if b is not None and re.search(pattern, n)]
    if len(hits) != 1:
        raise SystemExit(f"{what}: {len(hits)} files match {pattern!r}: {[h[0] for h in hits]}")
    return hits[0]


def sub_folders(org, rel, kind):
    return {n for n, b, _ in S.listing(folder(org, rel, kind)) if b is None}


def transcript_files(org, rel):
    """[(address, approximate bytes)] of the release's cDNA and ncRNA sequences (a release without an `ncrna`
    folder, or whose `ncrna` folder lists no ncRNA file, has its non-coding transcripts in the cDNA file alone)."""
    out = []
    subs = sub_folders(org, rel, "fasta")
    for sub, pattern in (("cdna", r"\.cdna\.all\.fa\.gz$"), ("ncrna", r"\.ncrna\.fa\.gz$")):
        if sub not in subs:
            continue
        f = folder(org, rel, "fasta", sub)
        rows = S.listing(f)
        if sub == "ncrna" and not any(re.search(pattern, n) for n, b, _ in rows if b is not None):
            continue
        name, b = _one(rows, pattern, f)
        out.append((f + name, b))
    return out


def gtf_file(org, rel):
    """(address, approximate bytes) of the release's main GTF."""
    f = folder(org, rel, "gtf")
    name, b = _one(S.listing(f), rf"^[A-Z][a-z_]+\.[^/]+\.{rel}\.gtf\.gz$", f)
    return f + name, b


def genome_file(org, rel):
    """(address, approximate bytes) of the genome of the assembly that serves the release."""
    f = folder(org, rel, "fasta", "dna")
    rows = S.listing(f)
    for pattern in (r"\.dna\.primary_assembly\.fa\.gz$", r"\.dna\.toplevel\.fa\.gz$"):
        if any(re.search(pattern, n) for n, b, _ in rows if b is not None):
            name, b = _one(rows, pattern, f)
            return f + name, b
    raise SystemExit(f"{f}: no genome file")


def fetch(address):
    """Fetch one file of a release folder into the store, checked against the folder's CHECKSUMS."""
    base = address.rsplit("/", 1)[0] + "/"
    return S.fetch(address, checksums=S.checksums(base))
