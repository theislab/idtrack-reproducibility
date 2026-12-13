"""The two named cases recomputed: class A (gene tier none, second tier carries the id at the target to exactly the
gene its sequence names) and class B (no successor in either tier, the sequence names one gene, the place rule names
that gene alone), human, open half, primary; ranked by gene2pubmed articles of the target gene (via HGNC), ties by the
smaller gene id.

Usage: python cases.py

Reads out/lines_homo_sapiens.tsv.gz (seqlines.py) and out/g2p_human.tsv (g2p_human.py) in the output folder; in the data
root: experiments/sequence/products/full/homo_sapiens/scores_0.2.0/answers.tsv, truth/homo_sapiens/hgnc/hgnc_complete_set.txt.
Prints each class's size and its five first genes (no file written).
"""
import pandas as pd

from common import DATA

SEQ = f"{DATA}/experiments/sequence/products/full"
H = f"{DATA}/truth/homo_sapiens/hgnc/hgnc_complete_set.txt"
l = pd.read_csv("out/lines_homo_sapiens.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
sc = pd.read_csv(f"{SEQ}/homo_sapiens/scores_0.2.0/answers.tsv", sep="\t", dtype=str, keep_default_na=False,
                 usecols=["gene_id", "release", "tier2"])
m = l.merge(sc, on=["gene_id", "release"])
m = m[(m.region_scored == "primary") & (m.half == "open") & (m.one_gene == "1")]
h = pd.read_csv(H, sep="\t", dtype=str, keep_default_na=False, usecols=["entrez_id", "ensembl_gene_id"])
g = pd.read_csv("out/g2p_human.tsv", sep="\t", header=None, names=["entrez_id", "n"], dtype={"entrez_id": str})
h = h.merge(g, on="entrez_id", how="left").fillna({"n": 0})
arts = h.groupby("ensembl_gene_id").n.max().to_dict()
A = m[(m.record == "transcript_or_translation") & (m.tier2.str.replace(",", ";") == m.named)].copy()
B = m[(m.record == "none") & (m.place_named == m.named) & m.place_class.isin(["one", "dominant"])].copy()
for name, x in (("A", A), ("B", B)):
    x["arts"] = x.named.map(arts).fillna(0)
    x = x.sort_values(["arts", "gene_id"], ascending=[False, True])
    print(name, "class size", len(x))
    print(x[["gene_id", "release", "named", "arts", "answer"]].head(5).to_string())
