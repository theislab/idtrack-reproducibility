"""The units of the mutation tables and their truth by place (docs/experiments/crossmodal.md, `mutations`).

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.mutations.units

The studies are `fetch.choose()` over the stored list and tables (`tables/mutations/studies.tsv`). A unit is a
distinct (study, symbol, NCBI gene id) of a study's mutation table with the start positions of its rows; positions on
GRCh37 are lifted to GRCh38 by the chain of the data root's truth (a position in no block of the chain is dropped).
The truth: the genes of the target release's primary assembly whose span holds at least `SHARE` of the unit's positions
are its candidates (`near`); one candidate is the truth; of several, those whose exons hold at least `SHARE` of the
positions; one of them is the truth; of several, the one of shortest span where that span is at most `SPAN_RATIO` of
the next shortest; otherwise, and where no gene is a candidate, the unit is undecided.
"""
import bisect
import collections
import csv
import gzip

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.mutations import fetch as F
from idtrack_reproducibility.target import TARGET

TASK = "mutations"
ORG = "homo_sapiens"
SHARE = 0.8
SPAN_RATIO = 0.5
BIN = 100_000
CHAIN = "GRCh37_to_GRCh38.chain.gz"
GRCH37 = ("GRCh37", "37", "hg19", "")  # the builds read through the chain (an empty build: the study's genome, hg19)


def chrom(c):
    c = str(c).strip()
    c = c[3:] if c.lower().startswith("chr") else c
    return "MT" if c in ("M", "MT") else c


class Chain:
    """A point lift-over by a UCSC chain file: GRCh37 positions (1-based) to GRCh38 (1-based)."""

    def __init__(self, path):
        blocks = collections.defaultdict(list)
        with gzip.open(path, "rt") as fh:
            for line in fh:
                f = line.split()
                if not f:
                    continue
                if f[0] == "chain":
                    tname, tstart = chrom(f[2]), int(f[5])
                    qname, qsize, qstrand, qstart = chrom(f[7]), int(f[8]), f[9], int(f[10])
                    t, q = tstart, qstart
                    continue
                size = int(f[0])
                blocks[tname].append((t, size, q, qname, qstrand, qsize))
                if len(f) == 3:
                    t += size + int(f[1])
                    q += size + int(f[2])
        self.blocks = {k: sorted(v) for k, v in blocks.items()}
        self.starts = {k: [b[0] for b in v] for k, v in self.blocks.items()}

    def lift(self, c, pos):
        c = chrom(c)
        if c not in self.blocks:
            return None
        p0 = pos - 1
        i = bisect.bisect_right(self.starts[c], p0) - 1
        if i < 0:
            return None
        t, size, q, qname, qstrand, qsize = self.blocks[c][i]
        if not t <= p0 < t + size:
            return None
        qp = q + (p0 - t)
        return (qname, qp + 1) if qstrand == "+" else (qname, qsize - qp)


class Genes:
    """The genes of the target release's primary assembly by place: their spans in bins, and their merged exons."""

    def __init__(self):
        g = C.ensembl_genes(ORG, TARGET)
        self.span = {r.gene_id: (r.seqname, int(r.start), int(r.end)) for r in g.itertuples()}
        self.bins = collections.defaultdict(list)
        for gid, (c, s, e) in self.span.items():
            for b in range(s // BIN, e // BIN + 1):
                self.bins[(c, b)].append(gid)
        self.exons = {}
        with C.open_text(C.truth(ORG, "exons", f"{TARGET}.tsv.gz")) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["gene_id"] in self.span:
                    self.exons[r["gene_id"]] = [tuple(map(int, x.split("-"))) for x in r["exons"].split(",") if x]

    def holding(self, c, pos):
        return [g for g in self.bins.get((c, pos // BIN), ()) if self.span[g][1] <= pos <= self.span[g][2]]

    def in_exon(self, g, pos):
        return any(s <= pos <= e for s, e in self.exons.get(g, ()))


def truth_of(positions, genes):
    """(truth genes, status, near) of a unit's lifted positions."""
    n = len(positions)
    if n == 0:
        return frozenset(), "undecided", frozenset()
    count = collections.Counter(g for c, p in positions for g in set(genes.holding(c, p)))
    cands = [g for g, k in count.items() if k >= SHARE * n]
    near = frozenset(cands)
    if len(cands) == 1:
        return near, "decided", near
    if not cands:
        return frozenset(), "undecided", near
    ex = [g for g in cands if sum(genes.in_exon(g, p) for c, p in positions) >= SHARE * n]
    if len(ex) == 1:
        return frozenset(ex), "decided", near
    pool = sorted(ex or cands, key=lambda g: genes.span[g][2] - genes.span[g][1])
    a, b = (genes.span[g][2] - genes.span[g][1] + 1 for g in pool[:2])
    if a <= SPAN_RATIO * b:
        return frozenset(pool[:1]), "decided", near
    return frozenset(), "undecided", near


def read_table(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = (line for line in fh if not line.startswith("#"))
        r = csv.reader(lines, delimiter="\t")
        head = next(r)
        ix = {k: head.index(k) for k in ("Hugo_Symbol", "Entrez_Gene_Id", "NCBI_Build", "Chromosome",
                                         "Start_Position")}
        for row in r:
            if len(row) > max(ix.values()):
                yield {k: row[i].strip() for k, i in ix.items()}


def main(argv=None):
    studies = F.choose(F.studies())
    C.write_tsv(pd.DataFrame(studies), C.tables(TASK, "studies.tsv"))
    chain = Chain(C.truth(ORG, "chain", CHAIN))
    genes = Genes()
    ncbi = C.Ncbi(ORG)
    recs, dropped = [], collections.Counter()
    for st in studies:
        pos = collections.defaultdict(list)
        for row in read_table(C.raw(TASK, F.table_path(st["study"]))):
            gid = row["Entrez_Gene_Id"]
            gid = "" if gid in ("0", "NA", "-") else gid
            sym = row["Hugo_Symbol"]
            key = (sym, gid)
            try:
                p = int(float(row["Start_Position"]))
            except ValueError:
                dropped[(st["study"], "no position")] += 1
                pos[key]
                continue
            if row["NCBI_Build"] in GRCH37:
                lifted = chain.lift(row["Chromosome"], p)
            else:
                lifted = (chrom(row["Chromosome"]), p)
            if lifted is None:
                dropped[(st["study"], "not lifted")] += 1
                pos[key]
                continue
            pos[key].append(lifted)
        for (sym, gid), ps in pos.items():
            t, status, near = truth_of(ps, genes)
            key = f"{sym}|{gid}"
            recs.append(dict(task=TASK, table=st["study"], row=key, unit=key, fold=C.fold_of(key),
                             cluster=st["study"], organism=ORG, target_release=str(TARGET), id=gid, id_db="ncbi_gene",
                             id_kind=C.kind(gid), id_status=ncbi.follow(gid)[1] if gid else "",
                             name=sym, truth=C.join(t), truth_status=status, truth_by="place", near=C.join(near),
                             year=st["year"], positions=len(ps)))
        print(st["year"], st["study"], len(pos), "units", flush=True)
    C.write_tsv(pd.DataFrame(recs), C.tables(TASK, "units.tsv.gz"), C.UNIT_COLUMNS)
    C.write_tsv(pd.DataFrame([dict(study=k[0], what=k[1], rows=v) for k, v in sorted(dropped.items())],
                             columns=["study", "what", "rows"]), C.tables(TASK, "dropped.tsv"))
    print(len(recs), "units")


if __name__ == "__main__":
    main()
