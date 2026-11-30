"""What the sequence experiment needs from Ensembl's FTP for a set of old releases and target releases, its size,
and the fetch of it into the store (`store.py`).

For old releases (where the old genes' transcripts are read) and target releases (whose genes the alignments are
judged against): the cDNA and ncRNA sequences of every one of them (a target's for the identical-transcript tier), the
main GTF of every one whose exon table the truth store does not hold (`truth/<organism>/exons/<release>.tsv.gz`),
and the genome of the assembly of each target, read at the latest target release of that assembly.
"""
import os

from idtrack_reproducibility.experiments.sequence import ensembl as E
from idtrack_reproducibility.harness import harness_lib as H


def truth_exons(org, rel):
    p = os.path.join(H.truth_dir(org), "exons", f"{rel}.tsv.gz")
    return p if os.path.exists(p) else None


def needed(org, old, targets):
    """[(kind, release, address, approximate bytes)] for the old and target releases."""
    asm = H.gtf_assemblies(org)
    out = []
    for r in sorted(set(old) | set(targets)):
        for a, b in E.transcript_files(org, r):
            out.append(("transcripts", r, a, b))
        if not truth_exons(org, r):
            a, b = E.gtf_file(org, r)
            out.append(("gtf", r, a, b))
    last = {}
    for t in targets:
        last[asm[t]] = max(t, last.get(asm[t], t))
    for a_name, t in sorted(last.items()):
        a, b = E.genome_file(org, t)
        out.append(("genome", t, a, b))
    return out


def run(org, old, targets, dry=False):
    rows = needed(org, old, targets)
    total = 0
    for kind, r, a, b in rows:
        total += b or 0
        print(f"{org}\t{kind}\t{r}\t{b}\t{a}", flush=True)
        if not dry:
            E.fetch(a)
    print(f"{org}: {len(rows)} files, about {total / 1e9:.2f} GB", flush=True)
    return rows
