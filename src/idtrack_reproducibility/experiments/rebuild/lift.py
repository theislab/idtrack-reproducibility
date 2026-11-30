"""Gene models carried across a change of assembly through Ensembl's chain file (`harness.assembly_map.Chain`).

Each exon is cut into the chain's aligned blocks it overlaps; the pieces are grouped by the sequence and strand they
land on, and the gene keeps the group that aligns the most of its exonic footprint (on the gene's strand, flipped where
the chain aligns to the reverse strand). A gene is mapped where that group holds at least `min_aligned` of its
footprint's bases; each exon then becomes the span of its pieces in the kept group (an exon none of whose bases align
there is dropped from its transcript). Everything else (no chain for the sequence, too little aligned) is unmapped,
with the reason.
"""
import bisect
import collections

from idtrack_reproducibility.experiments.rebuild.rules import Gene, bases


def pieces(chain, seqname, s, e):
    """[(query sequence, query strand, start, end)] of the aligned parts of [s, e] (1-based inclusive)."""
    if seqname not in chain.index:
        return []
    bl, maxend = chain.index[seqname]
    s0, e0 = s - 1, e
    i = bisect.bisect_right(maxend, s0)
    out = []
    while i < len(bl) and bl[i][0] < e0:
        t1, t2, qname, qstrand, qsize, q1 = bl[i]
        a, b = max(t1, s0), min(t2, e0)
        if a < b:
            qa, qb = q1 + (a - t1), q1 + (b - t1)
            if qstrand == "-":
                qa, qb = qsize - qb, qsize - qa
            out.append((qname, qstrand, qa + 1, qb))
        i += 1
    return out


def map_gene(chain, gene, min_aligned):
    """(the gene on the other assembly, aligned share) or (None, reason)."""
    if gene.seqname not in chain.index:
        return None, f"sequence {gene.seqname} not in the chain"
    foot = gene.footprint()
    total = bases(foot)
    groups = collections.Counter()
    for s, e in foot:
        for q, qs, a, b in pieces(chain, gene.seqname, s, e):
            groups[(q, qs)] += b - a + 1
    if not groups or not total:
        return None, "no aligned block"
    (q, qs), n = groups.most_common(1)[0]
    share = n / total
    if share < min_aligned:
        return None, f"{share:.0%} of the exonic bases aligned"
    strand = gene.strand if qs == "+" else {"+": "-", "-": "+"}.get(gene.strand, gene.strand)
    cache = {}
    tx = {}
    for t, chain_ in gene.transcripts.items():
        new = []
        for s, e in chain_:
            if (s, e) not in cache:
                ps = [(a, b) for qq, qqs, a, b in pieces(chain, gene.seqname, s, e) if (qq, qqs) == (q, qs)]
                cache[(s, e)] = (min(a for a, _ in ps), max(b for _, b in ps)) if ps else None
            if cache[(s, e)]:
                new.append(cache[(s, e)])
        if new:
            tx[t] = tuple(sorted(set(new)))
    if not tx:
        return None, "no exon aligned in the kept group"
    lo = min(s for c in tx.values() for s, _ in c)
    hi = max(e for c in tx.values() for _, e in c)
    return Gene(gene.gene_id, q, strand, lo, hi, gene.biotype, tx), round(share, 4)
