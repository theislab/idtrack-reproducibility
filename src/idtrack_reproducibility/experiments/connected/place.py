"""The truth by place for NCBI gene ids: the Ensembl genes of the last release where NCBI puts the gene.

The NCBI gene's span is read from NCBI's ``gene2refseq`` (its genomic accession and coordinates on the reference
assembly's primary sequences); the chromosome of each genomic accession is the one NCBI's ``gene_info`` gives most of
its genes (read from the data, not typed). The Ensembl genes of the last release on the primary assembly
(``truth/<organism>/gtf/genes_115.tsv.gz``) on the same chromosome and strand whose span overlaps the NCBI span by at
least ``[place] min_overlap_of_shorter`` of the shorter span are the genes by place. It is a second reading beside
NCBI's ``gene2ensembl`` (it judges NCBI's table as well as IDTrack), computed for the NCBI units whose GeneID is
current or replaced by a current one.

    python -m idtrack_reproducibility.experiments.connected.place <organism>
"""
import bisect
import collections
import os
import sys
import tomllib

import pandas as pd

from idtrack_reproducibility.experiments.connected import common as C
from idtrack_reproducibility.experiments.connected.sequence import HERE

REFERENCE = {"homo_sapiens": "Reference GRCh38", "mus_musculus": "Reference GRCm39"}


def spans(organism, wanted):
    """{GeneID: (chromosome, start, end, strand)} on the reference assembly's primary sequences."""
    name = {"homo_sapiens": "Homo_sapiens", "mus_musculus": "Mus_musculus"}[organism]
    chrom_of_gene = {}
    with C.open_text(C.truth_file(organism, "ncbi", f"{name}.gene_info.gz")) as fh:
        next(fh)
        for line in fh:
            f = line.split("\t")
            chrom_of_gene[f[1]] = f[6]
    votes = collections.defaultdict(collections.Counter)
    found = {}
    with C.open_text(C.truth_file(organism, "ncbi", "gene2refseq.tsv.gz")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 13 or not f[12].startswith(REFERENCE[organism]) or "Primary Assembly" not in f[12]:
                continue
            acc = f[7]
            if not acc.startswith("NC_") or f[9] == "-":
                continue
            votes[acc][chrom_of_gene.get(f[1], "")] += 1
            if f[1] in wanted:
                s, e = int(f[9]), int(f[10])
                old = found.get(f[1])
                found[f[1]] = (acc, min(s, old[1]) if old else s, max(e, old[2]) if old else e, f[11])
    chrom = {acc: c.most_common(1)[0][0] for acc, c in votes.items()}
    return {g: (chrom.get(a, ""), s, e, st) for g, (a, s, e, st) in found.items()}


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    organism = argv[0]
    with open(os.path.join(HERE, "thresholds.toml"), "rb") as fh:
        share = tomllib.load(fh)["place"]["min_overlap_of_shorter"]
    rec = C.read_tsv(os.path.join(C.derived_dir("truth"), f"record_{organism}.tsv.gz"))
    rec = rec[(rec.family == "ncbi_gene") & (rec.final_geneid != "")]
    sp = spans(organism, set(rec.final_geneid))
    genes = C.read_tsv(C.truth_file(organism, "gtf", f"genes_{C.LAST_RELEASE}.tsv.gz"))
    genes = genes[genes.region == "primary"]
    by_chrom = {}
    for (ch, st), part in genes.groupby(["seqname", "strand"]):
        part = part.assign(s=part.start.astype(int), e=part.end.astype(int)).sort_values("s")
        by_chrom[(ch, st)] = (part.s.tolist(), part.e.tolist(), part.gene_id.tolist())
    longest = max(int(e) - int(s) for s, e in zip(genes.start, genes.end))
    rows = []
    for r in rec.itertuples():
        span = sp.get(r.final_geneid)
        hits = set()
        if span:
            ch, s, e, st = span
            ss, ee, ids = by_chrom.get((ch, st), ([], [], []))
            i = bisect.bisect_left(ss, s - longest)
            while i < len(ss) and ss[i] <= e:
                ov = min(e, ee[i]) - max(s, ss[i]) + 1
                if ov > 0 and ov >= share * min(e - s + 1, ee[i] - ss[i] + 1):
                    hits.add(ids[i])
                i += 1
        rows.append(dict(identifier=r.identifier, final_geneid=r.final_geneid,
                         ncbi_span=f"{span[0]}:{span[1]}-{span[2]}:{span[3]}" if span else "",
                         place_genes=C.join_set(hits)))
    df = pd.DataFrame(rows)
    C.write_tsv(df, os.path.join(C.derived_dir("truth"), f"place_{organism}.tsv.gz"))
    print(organism, "NCBI units with a current GeneID", len(df), "with a span", int((df.ncbi_span != "").sum()),
          "with genes by place", int((df.place_genes != "").sum()))


if __name__ == "__main__":
    main()
