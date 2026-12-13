"""Articles per human gene in NCBI's gene2pubmed: for every GeneID of taxon 9606, the number of rows (gene, PubMed id)
that name it. cases.py ranks genes by this count.

Usage: python g2p_human.py

Reads, in the data root: experiments/record/raw/gene2pubmed.gz (tab-separated: tax_id, GeneID, PubMed_ID).
Writes out/g2p_human.tsv in the output folder (no header: GeneID, count; in the order the genes first appear).
"""
import gzip
from collections import Counter

from common import DATA, out_folder

OUT = out_folder("record") / "out"
OUT.mkdir(parents=True, exist_ok=True)
c = Counter()
with gzip.open(f"{DATA}/experiments/record/raw/gene2pubmed.gz", "rt") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[0] == "9606":
            c[f[1]] += 1
with open(f"{OUT}/g2p_human.tsv", "w", encoding="utf-8") as fh:
    fh.write("".join(f"{g}\t{n}\n" for g, n in c.items()))
print("genes", len(c), "rows", sum(c.values()))
