"""What the sequence experiment needs from Ensembl's FTP for a set of old releases and target releases, its size,
and the fetch of it into the store (`store.py`).

For old releases (where the old genes' transcripts are read) and target releases (whose genes the alignments are
judged against): the cDNA and ncRNA sequences of every one of them (a target's for the identical-transcript tier), the
main GTF of every one whose exon table the truth store does not hold (`truth/<organism>/exons/<release>.tsv.gz`),
and the genome of the assembly of each target, read at the release whose genome the store holds for that assembly
(`genome_release`).
"""
import os

from idtrack_reproducibility.experiments.sequence import ensembl as E
from idtrack_reproducibility.harness import harness_lib as H
from idtrack_reproducibility.target import TARGET

# A genome is fetched once per assembly: the primary assembly does not change between Ensembl's releases that serve
# it, and no assembly of the organisms changed at the target release, so the genome of an assembly is read at its last
# release up to 115, the release whose genomes the store holds; an assembly first served after it is read at its last
# release up to the target.
GENOME_LAST = 115


def truth_exons(org, rel):
    p = os.path.join(H.truth_dir(org), "exons", f"{rel}.tsv.gz")
    return p if os.path.exists(p) else None


def genome_release(assemblies, assembly, target=TARGET):
    """The release whose genome an assembly's alignments read (`GENOME_LAST`); `assemblies`: {release: assembly}."""
    rels = [r for r, x in assemblies.items() if x == assembly and r <= target]
    stored = [r for r in rels if r <= GENOME_LAST]
    return max(stored or rels)


def needed(org, old, targets, every_gtf=False, target=TARGET):
    """[(kind, release, address, approximate bytes)] for the old and target releases. `every_gtf`: the GTF of every
    release (its transcripts' exons build the sequences Ensembl's files lack), not only of those the truth store
    holds no exon table of; then also the genome of every assembly of the old releases."""
    asm = H.gtf_assemblies(org)
    out = []
    for r in sorted(set(old) | set(targets)):
        for a, b in E.transcript_files(org, r):
            out.append(("transcripts", r, a, b))
        if every_gtf or not truth_exons(org, r):
            a, b = E.gtf_file(org, r)
            out.append(("gtf", r, a, b))
    wanted = {asm[t] for t in targets} | ({asm[r] for r in old} if every_gtf else set())
    for a_name in sorted(wanted):
        t = genome_release(asm, a_name, target)  # the genome the steps read (`genome_of`)
        a, b = E.genome_file(org, t)
        out.append(("genome", t, a, b))
    return out


def run(org, old, targets, dry=False, every_gtf=False):
    rows = needed(org, old, targets, every_gtf=every_gtf)
    total = 0
    for kind, r, a, b in rows:
        total += b or 0
        print(f"{org}\t{kind}\t{r}\t{b}\t{a}", flush=True)
        if not dry:
            E.fetch(a)
    print(f"{org}: {len(rows)} files, about {total / 1e9:.2f} GB", flush=True)
    return rows
