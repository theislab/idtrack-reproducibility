"""The genes of a release's GTF as Ensembl published it, their exons, and the vendor's biotype filters.

`genes(path)`: one row per gene line of the GTF: `gene_id` (without version), `gene_version` (empty before Ensembl
wrote it), `gene_name` (empty where the GTF has none), `gene_biotype`, `seqname`, `start`, `end`, `strand`, and
`order` (the gene's position in the file: the order of the vendor's feature list, which `make_unique` follows).

`transcripts(path)`: each transcript's gene and translation (the second and third tiers of Ensembl's history are
walked on these ids).

`exons(path)`: the merged exonic intervals of each gene (the union of its transcripts' exons): `gene_id`, `seqname`,
`strand`, `start`, `end` (1-based, closed).

Filters (`FILTERS`), each a set of kept gene ids, applied as a labelled sensitivity analysis:

- `vendor_2018`: the vendor's references of 2016 to 2018 (1.2.0, 3.0.0): genes whose `gene_biotype` is one of
  `VENDOR_2018_BIOTYPES`;
- `vendor_2020`: the vendor's rule of 2020 (2020-A, 2024-A): genes with at least one transcript whose gene and
  transcript biotypes are both among `VENDOR_2020_BIOTYPES` and which is tagged neither `readthrough_transcript` nor
  `PAR`. For a release before Ensembl merged its long non-coding biotypes into `lncRNA` (release 99), the biotypes it
  merged (`LNCRNA_BEFORE_99`) count as `lncRNA`, so that one rule means the same genes at every release.
"""
import gzip
import re

import pandas as pd

VENDOR_2018_BIOTYPES = frozenset({
    "protein_coding", "lincRNA", "antisense", "IG_LV_gene", "IG_V_gene", "IG_V_pseudogene", "IG_D_gene", "IG_J_gene",
    "IG_J_pseudogene", "IG_C_gene", "IG_C_pseudogene", "TR_V_gene", "TR_V_pseudogene", "TR_D_gene", "TR_J_gene",
    "TR_J_pseudogene", "TR_C_gene"})
VENDOR_2020_BIOTYPES = frozenset({
    "protein_coding", "lncRNA", "IG_C_gene", "IG_D_gene", "IG_J_gene", "IG_LV_gene", "IG_V_gene", "IG_V_pseudogene",
    "IG_J_pseudogene", "IG_C_pseudogene", "TR_C_gene", "TR_D_gene", "TR_J_gene", "TR_V_gene", "TR_V_pseudogene",
    "TR_J_pseudogene"})
# Ensembl's release 99 merged these biotypes into `lncRNA` (its release notes; the GTFs from 99 on have none of them).
LNCRNA_BEFORE_99 = frozenset({"lincRNA", "antisense", "sense_intronic", "sense_overlapping", "3prime_overlapping_ncRNA",
                              "macro_lncRNA", "bidirectional_promoter_lncRNA", "non_coding"})

_ATTR = re.compile(r'(\S+) "([^"]*)"')


def _lines(path, features):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in features:
                continue
            attrs = {}
            tags = []
            for k, v in _ATTR.findall(f[8]):
                if k == "tag":
                    tags.append(v)
                elif k not in attrs:
                    attrs[k] = v
            yield f, attrs, tags


def genes(path):
    rows = []
    for i, (f, a, _) in enumerate(_lines(path, {"gene"})):
        rows.append((a["gene_id"].split(".")[0], a.get("gene_version", ""), a.get("gene_name", ""),
                     a.get("gene_biotype", a.get("gene_type", "")), f[0], int(f[3]), int(f[4]), f[6], i))
    return pd.DataFrame(rows, columns=["gene_id", "gene_version", "gene_name", "gene_biotype", "seqname", "start", "end",
                                       "strand", "order"])


def exons(path):
    by = {}
    for f, a, _ in _lines(path, {"exon"}):
        by.setdefault((a["gene_id"].split(".")[0], f[0], f[6]), []).append((int(f[3]), int(f[4])))
    rows = []
    for (g, s, st), iv in by.items():
        iv.sort()
        cs, ce = iv[0]
        for a, b in iv[1:]:
            if a <= ce + 1:
                ce = max(ce, b)
            else:
                rows.append((g, s, st, cs, ce))
                cs, ce = a, b
        rows.append((g, s, st, cs, ce))
    return pd.DataFrame(rows, columns=["gene_id", "seqname", "strand", "start", "end"])


def transcripts(path):
    """The transcripts and their translations of each gene: `transcript_id`, `gene_id`, `protein_id` (empty for a
    transcript without a translation), all without version."""
    tx, prot = {}, {}
    for f, a, _ in _lines(path, {"transcript", "CDS"}):
        t = a["transcript_id"].split(".")[0]
        if f[2] == "transcript":
            tx[t] = a["gene_id"].split(".")[0]
        elif "protein_id" in a:
            prot[t] = a["protein_id"].split(".")[0]
    return pd.DataFrame([(t, g, prot.get(t, "")) for t, g in tx.items()],
                        columns=["transcript_id", "gene_id", "protein_id"])


def _lnc(b):
    return "lncRNA" if b in LNCRNA_BEFORE_99 else b


def vendor_2018(path):
    g = genes(path)
    return set(g.loc[g["gene_biotype"].isin(VENDOR_2018_BIOTYPES), "gene_id"])


def vendor_2020(path):
    keep = set()
    for _, a, tags in _lines(path, {"transcript"}):
        gb = _lnc(a.get("gene_biotype", a.get("gene_type", "")))
        tb = _lnc(a.get("transcript_biotype", a.get("transcript_type", "")))
        if gb in VENDOR_2020_BIOTYPES and tb in VENDOR_2020_BIOTYPES and "readthrough_transcript" not in tags \
                and "PAR" not in tags:
            keep.add(a["gene_id"].split(".")[0])
    return keep


FILTERS = {"vendor_2018": vendor_2018, "vendor_2020": vendor_2020}


def regions(genes, par):
    """`PAR` for a gene that overlaps a pseudoautosomal region (`par`: (sequence, first, last) on the sequence that
    keeps it), else `main`: the pseudoautosomal genes are reported as rows of their own."""
    import numpy as np
    out = np.full(len(genes), "main", dtype=object)
    for s, a, b in par:
        hit = (genes["seqname"].to_numpy() == s) & (genes["start"].to_numpy() <= b) & (genes["end"].to_numpy() >= a)
        out[hit] = "PAR"
    return out


def make_unique(names):
    """Names made unique as the common single-cell readers do (anndata's `var_names_make_unique`): the first
    occurrence keeps the name, the later ones get `-1`, `-2`, ... in file order (an empty name stays empty)."""
    seen, out = {}, []
    taken = set(names)
    for n in names:
        if not n:
            out.append(n)
            continue
        if n not in seen:
            seen[n] = 0
            out.append(n)
            continue
        k = seen[n]
        while True:
            k += 1
            cand = f"{n}-{k}"
            if cand not in taken:
                break
        seen[n] = k
        taken.add(cand)
        out.append(cand)
    return out
