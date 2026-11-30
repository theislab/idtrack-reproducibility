"""The size of the full experiment for one organism, from Ensembl's listings (stored like every fetched file) and
the truth store: per release the transcript files, the GTF where the truth store holds no exon table, the genomes of
the assemblies; the units (retired ids, links between two different ids) and the transcripts to align.

Writes `products/<scope>/<organism>/projection.json`; fetches listings only.
"""
import json
import os

from idtrack_reproducibility.experiments.sequence import ensembl as E
from idtrack_reproducibility.experiments.sequence import fetch as F
from idtrack_reproducibility.experiments.sequence import pipeline as P
from idtrack_reproducibility.experiments.sequence import units as U
from idtrack_reproducibility.harness import harness_lib as H


def run(org, lo, hi):
    rels = [r for r in H.gtf_releases(org) if lo <= r <= hi]
    asm = H.gtf_assemblies(org)
    per = []
    for r in rels:
        row = dict(release=r, assembly=asm.get(r, ""), transcripts_bytes=0, gtf_bytes=0, missing=[])
        try:
            for a, b in E.transcript_files(org, r):
                row["transcripts_bytes"] += b or 0
        except SystemExit as e:
            row["missing"].append(f"transcripts: {e}")
        if not F.truth_exons(org, r):
            try:
                row["gtf_bytes"] = E.gtf_file(org, r)[1] or 0
            except SystemExit as e:
                row["missing"].append(f"gtf: {e}")
        per.append(row)
    genomes = {}
    for a in sorted({asm[r] for r in rels if r in asm}):
        last = max(r for r in rels if asm.get(r) == a)
        try:
            genomes[a] = dict(release=last, bytes=E.genome_file(org, last)[1])
        except SystemExit as e:
            genomes[a] = dict(release=last, bytes=None, missing=str(e))
    u = U.Units(org, hi)
    retired = [(g, L) for g, L in u.last.items() if L < hi]
    links = 0
    for s in u.T.order:
        for x, ys in u.T.succ[s].items():
            links += sum(1 for y in ys if x and y and x != y)
    rec = dict(organism=org, releases=[lo, hi], n_releases=len(rels), retired=len(retired), links=links,
               transcripts_gb=round(sum(r["transcripts_bytes"] for r in per) / 1e9, 2),
               gtf_gb=round(sum(r["gtf_bytes"] for r in per) / 1e9, 2),
               genomes_gb=round(sum(g["bytes"] or 0 for g in genomes.values()) / 1e9, 2), genomes=genomes,
               per_release=per)
    os.makedirs(P.products(org), exist_ok=True)
    with open(os.path.join(P.products(org), "projection.json"), "w") as fo:
        json.dump(rec, fo, indent=1)
    print(json.dumps({k: v for k, v in rec.items() if k != "per_release"}), flush=True)
    return rec
