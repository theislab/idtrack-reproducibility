"""The place of a gene model at a target release: Ensembl's own judgement of which gene of the target holds an old
gene's exons. Nothing of IDTrack is read.

A gene's model is its merged exons in Ensembl's main GTF of its release (`Models`: `truth/<organism>/exons/
<release>.tsv.gz`, written by `fetch_exons`). A model of another assembly than the target's (human GRCh37, mouse
GRCm38) is carried exon by exon through Ensembl's chain files (`map_exons`; `truth/<organism>/chain/`): every aligned
block, the pieces on the sequence and strand that take most bases kept, unmapped below half of the model's bases (the
harness's `assembly_map.MIN_ALIGNED`). The carried model is compared with the models of every gene of the target's
main GTF (chromosomes and unplaced scaffolds) by exon bases shared on the strand (`Locus`).

The family's thresholds: a model holds a gene of the target where they share at least `MIN_SHARED` (1) base; the one
gene a model holds is its gene where it holds at least `MIN_SHARE` (0.5) of the model's bases. The classes:

- `one`: the model holds one gene, with at least half of the model's bases;
- `dominant`: the model holds several genes, and one of them is told by either of two rules that do not name two
  different genes: `bases` (the gene that shares most of the model's bases shares at least half of them, every other
  less than half of them and less than half of what that gene shares: `DOMINANCE`) or `mutual` (exactly one gene
  shares at least half of the model's bases and at least half of its own, and no fewer of the model's bases than any
  other: a readthrough beside the gene itself);
- `several`, `below_share`, `none`: no gene can be told; `open_within` holds the genes the model holds and every gene
  whose span overlaps the model's span on the strand;
- `unmapped` (the chain gives the model no place), `not_at_source` (an id the source release's GTF does not hold).

The error bound of the chain mapping is measured by `check_map` (every id present on both sides of an assembly
handoff, judged as a model of the old release against the new release's models). The sequence experiment uses the
place as its instrument of place (`experiments/sequence/place.py`).
"""
import bisect
import collections
import gzip
import os

from idtrack_reproducibility.harness import assembly_map as AM
from idtrack_reproducibility.harness import harness_lib as H

MIN_SHARED = 1      # a model holds a gene of the target from one shared exon base
MIN_SHARE = 0.5     # the one gene a model holds is its gene from half of the model's exon bases
DOMINANCE = 0.5     # `dominant`: every other gene shares less than this part of what the first one shares


class Models:
    """Gene models of one release (truth/<o>/exons/<release>.tsv.gz, fetch_exons.py; or a table of that form at
    `path`)."""

    def __init__(self, org, rel, path=None):
        p = path or os.path.join(H.truth_dir(org), "exons", f"{rel}.tsv.gz")
        if not os.path.exists(p):
            raise SystemExit(f"{p} missing: fetch_exons.py {org}:{rel}")
        self.genes, self.names, self.lower = {}, collections.defaultdict(list), collections.defaultdict(list)
        with gzip.open(p, "rt") as fh:
            next(fh)
            for line in fh:
                gid, ver, name, bt, seq, strand, s, e, bases, exons, places = line.rstrip("\n").split("\t")
                ex = [tuple(map(int, x.split("-"))) for x in exons.split(",")]
                self.genes[gid] = dict(name=name, seq=seq, strand=strand, start=int(s), end=int(e), bases=int(bases), exons=ex,
                                       multi=";" in places, version=ver, biotype=bt)
                if name:
                    self.names[name].append(gid)
                    self.lower[name.lower()].append(gid)
        self._ix = self._sx = None

    def _index(self):
        ix, sx = collections.defaultdict(list), collections.defaultdict(list)
        for gid, g in self.genes.items():
            for s, e in g["exons"]:
                ix[(g["seq"], g["strand"])].append((s, e, gid))
            sx[(g["seq"], g["strand"])].append((g["start"], g["end"], gid))
        self._ix, self._sx = {}, {}
        for store, src in ((self._ix, ix), (self._sx, sx)):
            for k, bl in src.items():
                bl.sort()
                m, maxend = -1, []
                for b in bl:
                    m = max(m, b[1])
                    maxend.append(m)
                store[k] = (bl, maxend)

    def overlaps(self, seq, strand, exons):
        """{gene: exon bases shared on the strand} with a model given by its merged exons (1-based inclusive)."""
        if self._ix is None:
            self._index()
        out = collections.Counter()
        bl, maxend = self._ix.get((seq, strand), ([], []))
        for s, e in exons:
            i = bisect.bisect_left(maxend, s)
            while i < len(bl) and bl[i][0] <= e:
                a, b = max(s, bl[i][0]), min(e, bl[i][1])
                if a <= b:
                    out[bl[i][2]] += b - a + 1
                i += 1
        return out

    def spans(self, seq, strand, start, end):
        """Genes whose span overlaps [start, end] on the strand."""
        if self._sx is None:
            self._index()
        bl, maxend = self._sx.get((seq, strand), ([], []))
        i = bisect.bisect_left(maxend, start)
        out = set()
        while i < len(bl) and bl[i][0] <= end:
            if bl[i][1] >= start:
                out.add(bl[i][2])
            i += 1
        return out


def map_exons(chain, seq, strand, exons, bases):
    """A model's exons through a chain (Ensembl's chain files, 0-based blocks): (seq, strand, exons, aligned share) or
    (None, reason). Every aligned piece is kept on the sequence and strand that take most bases."""
    if seq not in chain.index:
        return None, f"sequence {seq} not in the chain"
    bl, maxend = chain.index[seq]
    groups = collections.defaultdict(list)
    for s, e in exons:
        s0, e0 = s - 1, e
        i = bisect.bisect_right(maxend, s0)
        while i < len(bl) and bl[i][0] < e0:
            t1, t2, qname, qstrand, qsize, q1 = bl[i]
            a, b = max(t1, s0), min(t2, e0)
            if a < b:
                qa, qb = q1 + (a - t1), q1 + (b - t1)
                if qstrand == "-":
                    qa, qb = qsize - qb, qsize - qa
                groups[(qname, qstrand)].append((qa + 1, qb))
            i += 1
    if not groups:
        return None, "no aligned block"
    (qname, qstrand), pieces = max(groups.items(), key=lambda kv: sum(b - a + 1 for a, b in kv[1]))
    n = sum(b - a + 1 for a, b in pieces)
    share = n / bases
    if share < AM.MIN_ALIGNED:
        return None, f"{share:.0%} of the model's bases aligned"
    new_strand = strand if qstrand == "+" else {"+": "-", "-": "+"}[strand]
    pieces.sort()
    merged = []
    for a, b in pieces:
        if merged and a <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    return (qname, new_strand, [tuple(x) for x in merged], round(share, 4)), ""


class Locus:
    """The place of a gene of a source release at a target release, with the family's thresholds. The target is the
    caller's: the release whose gene models the place is judged against is named by what asks (the release a handoff
    arrives at in `check_map`, the sequence experiment's target), never here."""

    def __init__(self, org, target):
        self.org, self.T = org, target
        self.asm = H.gtf_assemblies(org)
        self.target = Models(org, target)
        self.models = {}
        self.mapper = AM.Mapper(org)
        self.cache = {}

    def source(self, rel):
        if rel not in self.models:
            self.models[rel] = Models(self.org, rel)
        return self.models[rel]

    def of(self, gid, rel):
        """dict(cls, expect, open_within, hits, model_bases, mapped) of gene gid of release rel."""
        key = (gid, rel)
        if key in self.cache:
            return self.cache[key]
        g = self.source(rel).genes.get(gid)
        out = self._of(g, rel) if g else dict(cls="not_at_source", expect=[], open_within=None, hits={}, model_bases=0, mapped=None)
        self.cache[key] = out
        return out

    def _of(self, g, rel):
        seq, strand, exons, bases = g["seq"], g["strand"], g["exons"], g["bases"]
        mapped = None
        if self.asm.get(rel) != self.asm.get(self.T):
            p = self.mapper.path(self.asm[rel], self.asm[self.T])
            if p is None:
                return dict(cls="unmapped", expect=[], open_within=None, hits={}, model_bases=bases,
                            mapped=f"no chain from {self.asm[rel]} to {self.asm[self.T]}")
            share = 1.0
            for x, y in zip(p, p[1:]):
                res, why = map_exons(self.mapper.chain(x, y), seq, strand, exons, sum(b - a + 1 for a, b in exons))
                if res is None:
                    return dict(cls="unmapped", expect=[], open_within=None, hits={}, model_bases=bases, mapped=f"{x} -> {y}: {why}")
                seq, strand, exons, s = res
                share = min(share, s)
            mapped = dict(via=" -> ".join(p), seq=seq, strand=strand, start=exons[0][0], end=exons[-1][1], aligned=share)
        T = self.target
        hits = {k: v for k, v in T.overlaps(seq, strand, exons).items() if v >= MIN_SHARED}
        near = sorted(set(hits) | T.spans(seq, strand, exons[0][0], exons[-1][1]))
        res = dict(hits=dict(sorted(hits.items(), key=lambda kv: (-kv[1], kv[0]))), model_bases=bases, mapped=mapped,
                   multi=g["multi"])
        if not hits:
            return dict(res, cls="none", expect=[], open_within=near)
        if len(hits) == 1:
            (t, b), = hits.items()
            if b / bases >= MIN_SHARE:
                return dict(res, cls="one", expect=[t], open_within=None)
            return dict(res, cls="below_share", expect=[], open_within=near)
        order = sorted(hits, key=lambda t: (-hits[t], t))
        first, second = hits[order[0]], hits[order[1]]
        by_bases = {order[0]} if first / bases >= MIN_SHARE and second / bases < MIN_SHARE and second < DOMINANCE * first else set()
        mutual = [t for t, b in hits.items() if b / bases >= MIN_SHARE and b / T.genes[t]["bases"] >= MIN_SHARE]
        # the one gene that shares half of the model's bases and half of its own, and no fewer of the model's bases than
        # any other gene (a readthrough beside the gene; not a small new gene inside a gene that grew)
        by_mutual = set(mutual) if len(mutual) == 1 and hits[mutual[0]] == first else set()
        chosen = by_bases | by_mutual
        if len(chosen) == 1:
            return dict(res, cls="dominant", expect=sorted(chosen), open_within=None, dominant_by=",".join(
                k for k, v in (("bases", by_bases), ("mutual", by_mutual)) if v))
        return dict(res, cls="several", expect=[], open_within=near)
