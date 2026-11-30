"""Exact matching of short sequences (array probes, guide spacers) against a release's transcripts: the sequence truth
of the tasks `arrays` and `guides`, which no identifier table wrote.

Transcripts: Ensembl's cDNA (all) and ncRNA FASTA files of the release; a transcript lies on the primary assembly
unless its sequence region's name starts with `CHR_` (patches and haplotypes). A query matches a transcript when its
whole sequence, or its reverse complement, occurs in it exactly (`strand` `+`: the query equals the transcript's
sense sequence; `-`: its reverse complement does). The scan hashes the query's first `min(k, 32)` bases (two bits a
base), finds every transcript position with that hash, and keeps the positions where the whole query is found.
"""
import gzip
import re

import numpy as np
import pandas as pd

LUT = np.full(256, 4, dtype=np.uint8)
for _i, _c in enumerate(b"ACGT"):
    LUT[_c] = _i
    LUT[ord(chr(_c).lower())] = _i
COMP = str.maketrans("ACGTacgtUu", "TGCAtgcaAa")
SEED = 32


def revcomp(s):
    return s.translate(COMP)[::-1]


def load_transcripts(fastas):
    """(table of transcripts: transcript, gene, seq_region, gene_biotype, gene_symbol, primary; their sequences)."""
    meta, seqs = [], []
    for fn in fastas:
        with gzip.open(fn, "rt") as fh:
            head, buf = None, []
            for line in fh:
                if line.startswith(">"):
                    if head is not None:
                        meta.append(head)
                        seqs.append("".join(buf).upper())
                    head, buf = line[1:].rstrip("\n"), []
                else:
                    buf.append(line.strip())
            if head is not None:
                meta.append(head)
                seqs.append("".join(buf).upper())
    rows = []
    for h in meta:
        tid = h.split()[0].split(".")[0]
        loc = re.search(r" (?:chromosome|scaffold|primary_assembly):[^:]+:([^:]+):", h)
        gid = re.search(r" gene:(\S+)", h)
        gb = re.search(r" gene_biotype:(\S+)", h)
        gs = re.search(r" gene_symbol:(\S+)", h)
        rows.append((tid, gid.group(1).split(".")[0] if gid else "", loc.group(1) if loc else "",
                     gb.group(1) if gb else "", gs.group(1) if gs else ""))
    tx = pd.DataFrame(rows, columns=["transcript", "gene", "seq_region", "gene_biotype", "gene_symbol"])
    tx["primary"] = ~tx["seq_region"].str.startswith("CHR_")
    return tx, seqs


def _hash(code):
    h = 0
    for c in code:
        h = (h << 2) | int(c)
    return h


def scan(queries, tx, seqs, chunk_tx=20000):
    """Exact hits of `queries` ({query id: sequence}) in the transcripts: a table of query, strand, transcript index,
    position, with the transcript's columns. Queries with a base other than ACGT, or shorter than 8, match nothing."""
    by_len, qh = {}, {}
    for qid, s in queries.items():
        s = str(s).strip().upper().replace("U", "T")
        if len(s) < 8:
            continue
        for strand, ss in (("+", s), ("-", revcomp(s))):
            code = LUT[np.frombuffer(ss.encode(), dtype=np.uint8)]
            if (code > 3).any():
                continue
            k = min(len(ss), SEED)
            qh.setdefault(k, {}).setdefault(_hash(code[:k]), []).append((qid, strand, ss))
            by_len[k] = True
    out = []
    for start in range(0, len(seqs), chunk_tx):
        sub = seqs[start:start + chunk_tx]
        joined = "N".join(sub)
        offs = np.zeros(len(sub) + 1, dtype=np.int64)
        offs[1:] = np.cumsum([len(s) + 1 for s in sub])
        code = LUT[np.frombuffer(joined.encode(), dtype=np.uint8)]
        bad = np.concatenate([[0], np.cumsum(code > 3)])
        for k, table in qh.items():
            n = len(code) - k + 1
            if n <= 0:
                continue
            h = np.zeros(n, dtype=np.uint64)
            for j in range(k):
                h = (h << np.uint64(2)) | code[j:j + n].astype(np.uint64)
            ok = (bad[k:k + n] - bad[:n]) == 0
            q = np.array(sorted(table), dtype=np.uint64)
            idx = np.searchsorted(q, h)
            idx[idx >= len(q)] = 0
            hit = np.nonzero(ok & (q[idx] == h))[0]
            if len(hit) == 0:
                continue
            ti = np.searchsorted(offs, hit, side="right") - 1
            for pos, t in zip(hit, ti):
                for qid, strand, ss in table[int(h[pos])]:
                    if len(ss) > k and joined[pos:pos + len(ss)] != ss:
                        continue
                    out.append((qid, strand, start + int(t), int(pos - offs[t])))
    hits = pd.DataFrame(out, columns=["query", "strand", "tx_index", "pos"])
    return hits.join(tx.reset_index(drop=True), on="tx_index").drop(columns=["tx_index"])


def genes_of_groups(hits, group_of, size_of, share=0.5, oriented=True):
    """Per group of queries (a probe set's probes, a label's guides): the genes holding at least `share` of the group's
    queries on the primary assembly; with `oriented`, only hits in the orientation most of them take (probes measure
    one strand; guides cut either). Returns ({group: genes}, orientation or `both`)."""
    h = hits[hits["primary"]]
    if h.empty:
        return {}, ""
    strand = h["strand"].value_counts().idxmax() if oriented else "both"
    if oriented:
        h = h[h["strand"] == strand]
    h = h.drop_duplicates(["query", "gene"])
    h = h.assign(group=h["query"].map(group_of))
    pg = h.groupby(["group", "gene"]).size().reset_index(name="n")
    pg = pg[pg["n"] >= np.ceil(pg["group"].map(size_of) * share)]
    return pg.groupby("group")["gene"].agg(lambda s: frozenset(s)).to_dict(), strand
