"""Intervals lifted from one assembly to another by a chain file (Ensembl's, in the truth store).

A chain file lists, per pair of sequences, ungapped blocks aligned between the source (`t`, the older assembly) and
the target (`q`). An interval is lifted block by block: each part of it that lies in a block is moved by that block's
offset; parts in gaps are dropped. Every chain is used (a region the file aligns twice gives two lifted parts). On a
chain whose target strand is `-`, a lifted part's coordinates are counted from the target sequence's end and its strand
is turned. Coordinates are 1-based and closed, as in a GTF.

A sequence the chain file holds no chain for is carried unchanged when both assemblies hold a sequence of that name
with identical bases (the same SHA-256 of the two genomes' sequences of that name, `carried`); otherwise its intervals
are dropped.
"""
import bisect
import gzip
import hashlib

import pandas as pd


class Chain:
    def __init__(self, path, carry=()):
        self.carry = frozenset(carry)  # sequences without a chain, identical in both assemblies (`carried`)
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
            return [(seq, start, end, strand)] if seq in self.carry else out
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


def sequence_digests(fasta):
    """{sequence name: (length, SHA-256 of its bases in upper case)} of a FASTA file (gzip or plain)."""
    out = {}
    op = gzip.open if fasta.endswith(".gz") else open
    name, h, n = None, None, 0
    with op(fasta, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    out[name] = (n, h.hexdigest())
                name, h, n = line[1:].split()[0].decode(), hashlib.sha256(), 0
            else:
                b = line.strip().upper()
                h.update(b)
                n += len(b)
    if name is not None:
        out[name] = (n, h.hexdigest())
    return out


def carried(chain_path, digests_a, digests_b):
    """The sequences of the older assembly that the chain file holds no chain for and that the newer assembly holds
    under the same name with identical bases."""
    return sorted(s for s, d in digests_a.items() if s not in Chain(chain_path).blocks and digests_b.get(s) == d)


def lift_exons(exons, chain):
    """A table of exons (`gene_id`, `seqname`, `strand`, `start`, `end`) in the target assembly's coordinates."""
    rows = []
    for g, s, st, a, b in exons[["gene_id", "seqname", "strand", "start", "end"]].itertuples(index=False):
        for q, qa, qb, qst in chain.lift(s, int(a), int(b), st):
            rows.append((g, q, qst, qa, qb))
    return pd.DataFrame(rows, columns=["gene_id", "seqname", "strand", "start", "end"])
