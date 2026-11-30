"""Transcript sequences that Ensembl's FASTA files do not hold, built from the release's GTF and the genome of its
assembly.

Ensembl writes no cDNA or ncRNA file for some biotypes (`TEC`, `artifact`). For a gene of such a biotype the
transcripts are cut from the genome: the exons of each transcript in the release's main GTF, joined in the
transcript's order, the reverse complement on the minus strand. The genome is the assembly's own (the one the
release's GTF is written on), so the sequence is the one Ensembl's model had. A transcript on a sequence the genome
file does not hold (a patch or a haplotype of an assembly whose genome file is the primary assembly) is not built.
The built transcripts are written as a table of the same form as the release's transcript table
(`derived/<organism>/transcripts/<release>.built.tsv.gz`, `file` = the GTF's name) and as a FASTA beside it.
"""
import collections
import gzip
import hashlib
import os
import re

from idtrack_reproducibility.experiments.sequence import fasta as FA

ATTR = re.compile(r'(\S+) "([^"]*)"')
COMPLEMENT = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv", "TGCANtgcanYRMKSWVHDByrmkswvhdb")


def exons_of(gtf, genes):
    """{transcript: dict(gene, gene_version, transcript_version, biotypes, seq, strand, exons)} of the given genes."""
    out = {}
    with gzip.open(gtf, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "exon":
                continue
            a = dict(ATTR.findall(p[8]))
            g = a.get("gene_id")
            if g not in genes:
                continue
            t = a.get("transcript_id")
            r = out.setdefault(t, dict(gene=g, gene_version=a.get("gene_version", ""),
                                       transcript_version=a.get("transcript_version", ""),
                                       gene_biotype=a.get("gene_biotype") or a.get("gene_type") or p[1],
                                       transcript_biotype=a.get("transcript_biotype") or a.get("transcript_type") or p[1],
                                       seq=p[0], strand=p[6], exons=[]))
            r["exons"].append((int(p[3]), int(p[4])))
    return out


def genome_sequences(genome, names):
    """{sequence name: sequence} of the named sequences of a gzipped genome FASTA (the first word of a header)."""
    out, cur, buf = {}, None, []
    with gzip.open(genome, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    out[cur] = "".join(buf)
                name = line[1:].split()[0]
                cur, buf = (name, []) if name in names else (None, [])
            elif cur is not None:
                buf.append(line.strip())
    if cur is not None:
        out[cur] = "".join(buf)
    return out


def build(tx, genome_seqs):
    """The sequence of a transcript from its exons, or None if its sequence is not in the genome."""
    s = genome_seqs.get(tx["seq"])
    if s is None:
        return None
    ex = sorted(tx["exons"])
    seq = "".join(s[a - 1:b] for a, b in ex)
    if tx["strand"] == "-":
        seq = seq.translate(COMPLEMENT)[::-1]
    return seq.upper()


def built_paths(org, rel):
    base = FA.table_path(org, rel)[: -len(".tsv.gz")]
    return base + ".built.tsv.gz", base + ".built.fa.gz"


def make(org, rel, genes, gtf, genome, force=False):
    """Build the transcripts of `genes` at `rel`; returns (table path, FASTA path, genes built, genes not built).
    Kept if they exist, unless `force`."""
    from idtrack_reproducibility.harness import harness_lib as H

    table, fa = built_paths(org, rel)
    if os.path.exists(table) and os.path.exists(fa) and not force:
        have = {r["gene_id"] for r in H.read_tsv(table)}
        return table, fa, have, set(genes) - have
    txs = exons_of(gtf, set(genes))
    seqs = genome_sequences(genome, {t["seq"] for t in txs.values()})
    rows, built = [], collections.defaultdict(int)
    with gzip.open(fa + ".tmp", "wt") as fo:
        for t in sorted(txs):
            x = txs[t]
            s = build(x, seqs)
            if not s:
                continue
            ex = sorted(x["exons"])
            rows.append([t, x["transcript_version"], x["gene"], x["gene_version"], x["gene_biotype"],
                         x["transcript_biotype"], x["seq"], ex[0][0], ex[-1][1], x["strand"], len(s),
                         hashlib.sha256(s.encode()).hexdigest(), os.path.basename(gtf)])
            built[x["gene"]] += 1
            fo.write(f">{t}\n")
            for i in range(0, len(s), 80):
                fo.write(s[i:i + 80] + "\n")
    os.replace(fa + ".tmp", fa)
    H.write_tsv_gz(table, FA.COLUMNS, rows)
    return table, fa, set(built), set(genes) - set(built)
