"""The second tier of Ensembl's record: where a retired gene's transcripts and translations went.

Ensembl's stable-id history (`stable_id_event` of the target release's core database, in the truth store) records
events of three kinds: gene, transcript and translation. A gene id whose own history ends may have transcripts or
translations whose ids continue (an event from the old transcript to a new one, or the same id kept) under a gene of
the target: Ensembl then itself records a successor, at the level of the gene's products. `TxRecord.genes(gene, L)`
walks the transcripts and translations that the GTF of release L lists for the gene (`gtf/tx_<L>.tsv.gz`) through every
mapping session after L, in the order and at the places where the sessions take effect (`make_queries.Truth`), each
id followed to every successor of an event and kept where a session records no event of it, and returns the genes of
the target that list one of the ids reached. Nothing here reads IDTrack.
"""
import collections
import gzip
import os

from idtrack_reproducibility.families import common as C
from idtrack_reproducibility.harness import harness_lib as H
from idtrack_reproducibility.target import TARGET

KINDS = ("transcript", "translation")


class TxRecord:
    def __init__(self, tr, target=TARGET):
        self.tr, self.T = tr, target
        raw = os.path.join(H.truth_dir(tr.org), "core")
        f = [x for x in os.listdir(raw) if x.endswith(".stable_id_event.txt.gz") and f"_core_{target}_" in x]
        if len(f) != 1:
            raise FileNotFoundError(f"no single stable_id_event of release {target} for {tr.org}: {f}")
        self.succ = collections.defaultdict(lambda: collections.defaultdict(set))
        with gzip.open(os.path.join(raw, f[0]), "rt") as fh:
            for line in fh:
                c = line.rstrip("\n").split("\t")
                if len(c) < 6 or c[5] not in KINDS:
                    continue
                o, n, s = (None if c[0] == "\\N" else c[0]), (None if c[2] == "\\N" else c[2]), int(c[4])
                if o:
                    self.succ[s][o].add(n)
        self._tx = {}
        self._gene_of_target = None

    def products(self, rel):
        """{gene: {transcript and translation ids}} of the GTF of a release (no versions)."""
        if rel not in self._tx:
            out = collections.defaultdict(set)
            p = os.path.join(H.truth_dir(self.tr.org), "gtf", f"tx_{rel}.tsv.gz")
            if os.path.exists(p):
                for r in H.read_tsv(p):
                    g = C.base_id(r["gene_id"])
                    if r.get("transcript_id"):
                        out[g].add(C.base_id(r["transcript_id"]))
                    if r.get("protein_id"):
                        out[g].add(C.base_id(r["protein_id"]))
            self._tx[rel] = out
        return self._tx[rel]

    def gene_of_target(self):
        if self._gene_of_target is None:
            self._gene_of_target = {x: g for g, xs in self.products(self.T).items() for x in xs}
        return self._gene_of_target

    def walk(self, ids, L):
        fr = set(ids)
        for s in self.tr.sessions_between(L, self.T):
            moves = self.succ.get(s)
            if not moves:
                continue
            nxt = set()
            for x in fr:
                if x in moves:
                    nxt |= moves[x] - {None}
                else:
                    nxt.add(x)
            fr = nxt
        return fr

    def genes(self, gene, L):
        """(genes of the target reached, the number of products walked) for a gene last listed at L."""
        prods = self.products(L).get(gene, set())
        if not prods:
            return set(), 0
        g_target = self.gene_of_target()
        return {g_target[x] for x in self.walk(prods, L) if x in g_target}, len(prods)
