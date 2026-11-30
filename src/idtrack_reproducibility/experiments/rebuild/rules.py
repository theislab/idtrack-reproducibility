"""The rebuilding rules: links from a gene id that a step retires to genes of the next release, from the two
releases' gene models alone (no history, no name, no external identifier).

A gene model (`Gene`) is the gene's sequence, strand, span, its transcripts' exon chains, and its exonic footprint
(the union of its transcripts' exons). Every rule is applied alone to each retired id X of the old release, with the
genes of the new release as candidates (a candidate is any gene of the new release other than X, born at the step or
present before it); an id present in both releases is not asked.

- `a_coordinates`: a gene with the same sequence, start, end and strand.
- `b_transcript_set`: a gene whose set of transcript exon chains (sequence, strand, exons) equals X's.
- `b_one_transcript`: a gene that holds at least one transcript with an exon chain of X's.
- `b_transcript_ids`: a gene whose set of transcript ids equals X's (the portal's reading of "the same transcripts").
- `c_overlap_1to1`: the gene with which X shares the most exonic bases on the strand, where X is also that gene's best
  partner among the genes of the old release, and the shared bases are at least `one_to_one` of each gene's.
- `d_overlap_nm`: every gene with which X shares at least `containment` of one of the two genes' exonic bases (splits
  and merges allowed).
- `e_ensembl_published`: a gene holding a transcript that matches one of X's by Ensembl's published thresholds
  (exons the same at `exon` of the longer exon's bases; transcripts the same where the same exons make `transcript`
  of the union of their exon sets).
- `span`: every gene whose span overlaps X's span on the strand (the plainest baseline).
- `portal`: `a_coordinates` or `b_transcript_ids`, to a gene born at the step only (the rule of the largest single-cell
  portal, as its migration code and issue state it).

Across a change of assembly X's footprint and exon chains are first mapped through Ensembl's chain file
(`harness.assembly_map.Chain`); `a` and `b` compare coordinates and are not applied there.
"""
import bisect
import collections
from dataclasses import dataclass, field

RULES = ["a_coordinates", "b_transcript_set", "b_one_transcript", "b_transcript_ids", "c_overlap_1to1", "d_overlap_nm",
         "e_ensembl_published", "span", "portal"]
CASCADE = ["a_coordinates", "b_transcript_set", "b_one_transcript", "c_overlap_1to1", "d_overlap_nm"]
COORDINATE_RULES = {"a_coordinates", "b_transcript_set", "b_one_transcript", "portal"}


@dataclass
class Gene:
    gene_id: str
    seqname: str
    strand: str
    start: int
    end: int
    biotype: str = ""
    transcripts: dict = field(default_factory=dict)  # transcript id -> tuple of (start, end)

    def footprint(self):
        """The union of the exons, as sorted disjoint (start, end) pairs."""
        ex = sorted(e for chain in self.transcripts.values() for e in chain)
        out = []
        for s, e in ex:
            if out and s <= out[-1][1] + 1:
                out[-1][1] = max(out[-1][1], e)
            else:
                out.append([s, e])
        return [tuple(x) for x in out]

    def chains(self):
        return {(self.seqname, self.strand, c) for c in self.transcripts.values()}


def bases(intervals):
    return sum(e - s + 1 for s, e in intervals)


def shared(a, b):
    """Bases shared by two sorted disjoint interval lists."""
    i = j = n = 0
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if s <= e:
            n += e - s + 1
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return n


class Index:
    """The genes of one release, indexed for overlap by footprint and span, and by coordinates and exon chains."""

    def __init__(self, genes):
        self.genes = genes  # {gene id: Gene}
        self.foot = {g: x.footprint() for g, x in genes.items()}
        self.size = {g: bases(f) for g, f in self.foot.items()}
        by = collections.defaultdict(list)
        sp = collections.defaultdict(list)
        self.coord = collections.defaultdict(set)
        self.chain = collections.defaultdict(set)
        self.chainset = collections.defaultdict(set)
        self.txids = collections.defaultdict(set)
        for g, x in genes.items():
            for s, e in self.foot[g]:
                by[(x.seqname, x.strand)].append((s, e, g))
            sp[(x.seqname, x.strand)].append((x.start, x.end, g))
            self.coord[(x.seqname, x.start, x.end, x.strand)].add(g)
            ch = x.chains()
            for c in ch:
                self.chain[c].add(g)
            if ch:
                self.chainset[frozenset(ch)].add(g)
            if x.transcripts:
                self.txids[frozenset(x.transcripts)].add(g)
        self._ex = {k: self._sorted(v) for k, v in by.items()}
        self._sp = {k: self._sorted(v) for k, v in sp.items()}
        self._tx = None

    @staticmethod
    def _sorted(bl):
        bl.sort()
        m, maxend = -1, []
        for b in bl:
            m = max(m, b[1])
            maxend.append(m)
        return bl, maxend

    def overlaps(self, seqname, strand, intervals):
        """{gene: shared exonic bases} with a footprint on a sequence and strand."""
        out = collections.Counter()
        bl, maxend = self._ex.get((seqname, strand), ([], []))
        for s, e in intervals:
            i = bisect.bisect_left(maxend, s)
            while i < len(bl) and bl[i][0] <= e:
                a, b = max(s, bl[i][0]), min(e, bl[i][1])
                if a <= b:
                    out[bl[i][2]] += b - a + 1
                i += 1
        return out

    def spans(self, seqname, strand, start, end):
        bl, maxend = self._sp.get((seqname, strand), ([], []))
        i = bisect.bisect_left(maxend, start)
        out = set()
        while i < len(bl) and bl[i][0] <= end:
            if bl[i][1] >= start:
                out.add(bl[i][2])
            i += 1
        return out

    def exons_near(self, seqname, strand, s, e):
        """[(start, end, gene, transcript)] of the exons of every transcript that overlap [s, e]."""
        if self._tx is None:
            by = collections.defaultdict(list)
            for g, x in self.genes.items():
                for t, chain in x.transcripts.items():
                    for a, b in chain:
                        by[(x.seqname, x.strand)].append((a, b, g, t))
            self._tx = {k: self._sorted(v) for k, v in by.items()}
        bl, maxend = self._tx.get((seqname, strand), ([], []))
        i = bisect.bisect_left(maxend, s)
        out = []
        while i < len(bl) and bl[i][0] <= e:
            if bl[i][1] >= s:
                out.append(bl[i])
            i += 1
        return out


def ensembl_match(chain_a, chain_b, exon_share, tx_share):
    """Ensembl's published transcript match: exons the same at `exon_share` of the longer exon's bases, transcripts
    the same where the matched exons make at least `tx_share` of the union of the two exon sets."""
    matched = 0
    used = set()
    for s, e in chain_a:
        for k, (s2, e2) in enumerate(chain_b):
            if k in used:
                continue
            o = min(e, e2) - max(s, s2) + 1
            if o > 0 and o >= exon_share * max(e - s + 1, e2 - s2 + 1):
                matched += 1
                used.add(k)
                break
    union = len(chain_a) + len(chain_b) - matched
    return union > 0 and matched >= tx_share * union


def propose(x, old, new, thresholds, same_assembly=True, born=None, sweep=(), exclude_self=True):
    """Every rule's links for one retired gene x.

    `old`, `new`: the `Index` of the two releases, the old one on the new release's coordinates (across a change of
    assembly: its genes mapped through the chain, `lift.py`); `born`: the genes of the new release absent from the
    old; `exclude_self=False` (the control) lets x's own id at the new release be a candidate. Returns ({rule: {gene:
    details}}, the overlap table {gene: (shared, share of x, share of gene)})."""
    out = {r: {} for r in RULES}
    for t in sweep:
        out[f"c_overlap_1to1@{t}"] = {}
        out[f"d_overlap_nm@{t}"] = {}
    gx = old.genes[x]
    foot, chains, seqname, strand = old.foot[x], gx.transcripts, gx.seqname, gx.strand
    size_x = bases(foot)
    ov = new.overlaps(seqname, strand, foot) if foot else {}
    table = {}
    for y, o in ov.items():
        if y == x and exclude_self:
            continue
        table[y] = (o, o / size_x if size_x else 0.0, o / new.size[y] if new.size[y] else 0.0)
    if same_assembly:
        for y in new.coord.get((gx.seqname, gx.start, gx.end, gx.strand), ()):
            if y != x or not exclude_self:
                out["a_coordinates"][y] = ""
        ch = gx.chains()
        if ch:
            for y in new.chainset.get(frozenset(ch), ()):
                if y != x or not exclude_self:
                    out["b_transcript_set"][y] = ""
            for c in ch:
                for y in new.chain.get(c, ()):
                    if y != x or not exclude_self:
                        out["b_one_transcript"][y] = ""
        if gx.transcripts:
            for y in new.txids.get(frozenset(gx.transcripts), ()):
                if y != x or not exclude_self:
                    out["b_transcript_ids"][y] = ""
        for y in set(out["a_coordinates"]) | set(out["b_transcript_ids"]):
            if born is None or y in born:
                out["portal"][y] = ""
    for y in new.spans(seqname, strand, gx.start, gx.end):
        if y != x or not exclude_self:
            out["span"][y] = ""
    # (c) mutual best by shared exonic bases; x's partners among the old release's genes are read on the old index
    if table:
        best = max(o for o, _, _ in table.values())
        tops = [y for y, (o, _, _) in table.items() if o == best]
        if len(tops) == 1:
            y = tops[0]
            o, fx, fy = table[y]
            back = old.overlaps(new.genes[y].seqname, new.genes[y].strand, new.foot[y])
            top_back = max(back.values()) if back else 0
            mutual = back.get(x, 0) == top_back and sum(1 for v in back.values() if v == top_back) == 1
            if mutual:
                if min(fx, fy) >= thresholds["one_to_one"]:
                    out["c_overlap_1to1"][y] = f"{fx:.3f}/{fy:.3f}"
                for t in sweep:
                    if min(fx, fy) >= t:
                        out[f"c_overlap_1to1@{t}"][y] = f"{fx:.3f}/{fy:.3f}"
        for y, (o, fx, fy) in table.items():
            if max(fx, fy) >= thresholds["containment"]:
                out["d_overlap_nm"][y] = f"{fx:.3f}/{fy:.3f}"
            for t in sweep:
                if max(fx, fy) >= t:
                    out[f"d_overlap_nm@{t}"][y] = f"{fx:.3f}/{fy:.3f}"
    # (e) Ensembl's published thresholds, transcript against transcript
    for tid, chain in chains.items():
        if not chain:
            continue
        cand = {}
        for s, e in chain:
            for a, b, y, t in new.exons_near(seqname, strand, s, e):
                if y != x or not exclude_self:
                    cand[(y, t)] = None
        for y, t in cand:
            if y in out["e_ensembl_published"]:
                continue
            if ensembl_match(list(chain), list(new.genes[y].transcripts[t]), thresholds["exon"], thresholds["transcript"]):
                out["e_ensembl_published"][y] = f"{tid}~{t}"
    return out, table


def cascade(links):
    """The first rule of `CASCADE` that links the gene, with its links."""
    for r in CASCADE:
        if links.get(r):
            return r, links[r]
    return "", {}
