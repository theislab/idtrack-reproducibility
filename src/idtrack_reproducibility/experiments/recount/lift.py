"""Intervals lifted from one assembly to another by a chain file (Ensembl's, in the truth store).

A chain file lists, per pair of sequences, ungapped blocks aligned between the source (`t`, the older assembly) and
the target (`q`). An interval is lifted block by block: each part of it that lies in a block is moved by that block's
offset; parts in gaps are dropped. Every chain is used (a region the file aligns twice gives two lifted parts). On a
chain whose target strand is `-`, a lifted part's coordinates are counted from the target sequence's end and its strand
is turned. Coordinates are 1-based and closed, as in a GTF.
"""
import bisect
import gzip

import pandas as pd


class Chain:
    def __init__(self, path):
        self.blocks = {}  # source sequence -> sorted [(t_start0, t_end0, q_name, q_start0, q_strand, q_size)]
        op = gzip.open if path.endswith(".gz") else open
        with op(path, "rt") as fh:
            head = None
            for line in fh:
                f = line.split()
                if not f:
                    continue
                if f[0] == "chain":
                    head = dict(t=f[2], ts=int(f[5]), q=f[7], qsize=int(f[8]), qstrand=f[9], qs=int(f[10]))
                    t, q = head["ts"], head["qs"]
                    continue
                size = int(f[0])
                self.blocks.setdefault(head["t"], []).append((t, t + size, head["q"], q, head["qstrand"],
                                                              head["qsize"]))
                if len(f) == 3:
                    t += size + int(f[1])
                    q += size + int(f[2])
        for k in self.blocks:
            self.blocks[k].sort()
        self.starts = {k: [b[0] for b in v] for k, v in self.blocks.items()}
        self.longest = {k: max(b[1] - b[0] for b in v) for k, v in self.blocks.items()}

    def lift(self, seq, start, end, strand):
        """The lifted parts [(sequence, start, end, strand)] of the 1-based closed interval."""
        out = []
        if seq not in self.blocks:
            return out
        s0, e0 = start - 1, end  # half-open, 0-based
        bl, st = self.blocks[seq], self.starts[seq]
        lo = bisect.bisect_left(st, s0 - self.longest[seq])
        hi = bisect.bisect_right(st, e0)
        for ts, te, q, qs, qstrand, qsize in bl[lo:hi]:
            a, b = max(s0, ts), min(e0, te)
            if a >= b:
                continue
            qa, qb = qs + (a - ts), qs + (b - ts)
            if qstrand == "-":
                qa, qb = qsize - qb, qsize - qa
                out.append((q, qa + 1, qb, {"+": "-", "-": "+"}.get(strand, strand)))
            else:
                out.append((q, qa + 1, qb, strand))
        return out


def lift_exons(exons, chain):
    """A table of exons (`gene_id`, `seqname`, `strand`, `start`, `end`) in the target assembly's coordinates."""
    rows = []
    for g, s, st, a, b in exons[["gene_id", "seqname", "strand", "start", "end"]].itertuples(index=False):
        for q, qa, qb, qst in chain.lift(s, int(a), int(b), st):
            rows.append((g, q, qst, qa, qb))
    return pd.DataFrame(rows, columns=["gene_id", "seqname", "strand", "start", "end"])
