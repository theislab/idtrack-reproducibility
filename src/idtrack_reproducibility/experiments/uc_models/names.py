"""The tables every route reads, none of them IDTrack's: each release's gene table, the committee's updater, Ensembl's
record walked, and the dating of a list by overlap (docs/experiments/uc_models.md, "Routes").

- **A release's names** (`names_at`): Ensembl's gene table of the release (`truth/<organism>/gtf/genes_<R>.tsv.gz`).
  From release 98 on, Ensembl's tables leave the name of an unnamed gene empty, while GENCODE's files (and the vendor's
  and the portal's tables made from them) name it by its clone or accession; a release for which the stores hold a
  GENCODE-named table of its own has those names filled in from it: GENCODE's annotation where the experiment fetched it
  (`sources.GENCODE_RELEASES`), else the portal's pin or the vendor's list (`GENCODE_TABLES`). Every other empty name stays
  empty: such a gene has no name at that release.
- **The committee's updater** (`Updater`): the nomenclature committee's dated record of symbols
  (`authority_record/tables/symbol_periods_<organism>.tsv.gz`, read only): a symbol the committee approves today is
  kept; otherwise its previous or withdrawn rows are read, and the one symbol approved today that they all lead to is
  taken; several, or none, give no answer. This is what an updater of symbols does (HGNC's multi-symbol checker, MGI's
  batch query).
- **The record walked** (`Walk`): Ensembl's gene-level history from one release to another, every successor kept, by
  the harness's history reader (no graph, no IDTrack).
- **Dating by overlap** (`date_list`): the count of a list's tokens present at every release, by the vocabularies
  experiment's instrument (its presence tables, its rule of the range), with no graph.
"""
import collections
import csv
import gzip
import os

import pandas as pd

from idtrack_reproducibility.target import TARGET

# GENCODE-named gene tables the stores hold, by organism and Ensembl release: (vocabularies list id, reader)
GENCODE_TABLES = {
    ("homo_sapiens", 98): ("tenx_grch38_2020a", "vendor"),
    ("homo_sapiens", 104): ("cxg_pin_3.1_hs", "pin"),
    ("homo_sapiens", 110): ("cxg_pin_5.0_hs", "pin"),
    ("homo_sapiens", 114): ("cxg_pin_7.0_hs", "pin"),
    ("mus_musculus", 104): ("cxg_pin_3.1_mm", "pin"),
    ("mus_musculus", 110): ("cxg_pin_5.0_mm", "pin"),
    ("mus_musculus", 114): ("cxg_pin_7.0_mm", "pin"),
}
PIN_FILES = {"cxg_pin_3.1_hs": "genes_homo_sapiens.csv.gz", "cxg_pin_5.0_hs": "genes_homo_sapiens.csv.gz",
             "cxg_pin_7.0_hs": "genes_homo_sapiens.csv.gz", "cxg_pin_3.1_mm": "genes_mus_musculus.csv.gz",
             "cxg_pin_5.0_mm": "genes_mus_musculus.csv.gz", "cxg_pin_7.0_mm": "genes_mus_musculus.csv.gz"}


def unversion(x):
    x = str(x)
    return x.split(".")[0] if x.startswith("ENS") else x


def gtf_genes(L, organism, release):
    p = L.truth(organism, "gtf", f"genes_{release}.tsv.gz")
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


def pin_table(L, lid):
    """{gene id: name} of a portal pin (its csv: id, name, version, length, biotype; no header)."""
    p = L.vocab("raw", lid, PIN_FILES[lid])
    out = {}
    with gzip.open(p, "rt") as fh:
        for row in csv.reader(fh):
            if row and row[0].startswith("ENS"):
                out[unversion(row[0])] = row[1]
    return out


def vendor_table(L, lid):
    """{gene id: name} of a vendor's feature list, as the vocabularies experiment read it (token and its pair)."""
    p = L.vocab("derived", "lists", f"{lid}.tsv.gz")
    t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    t = t[t.kind == "gene_id"]
    return dict(zip(t.token.map(unversion), t.paired))


_NAMES = {}


def gencode_table(L, release):
    """{gene id: name} of GENCODE's annotation of a human release (its gene lines), from the store."""
    from idtrack_reproducibility.experiments.uc_models import sources as S
    import re
    out = {}
    rx = re.compile(r'gene_id "([^"]+)";.*?gene_name "([^"]+)";')
    with gzip.open(S.file_of(L, S.gencode_url(release)), "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.split("\t", 8)
            if len(p) > 8 and p[2] == "gene":
                m = rx.search(p[8])
                if m:
                    out[unversion(m.group(1))] = m.group(2)
    return out


def names_at(L, organism, release):
    """{gene id: name} at a release (module docstring); a gene without a name has ''."""
    key = (L.truth_root, organism, release)
    if key not in _NAMES:
        g = gtf_genes(L, organism, release)
        out = dict(zip(g.gene_id, g.gene_name))
        from idtrack_reproducibility.experiments.uc_models import sources as S
        src = GENCODE_TABLES.get((organism, release))
        if organism == "homo_sapiens" and release in S.GENCODE_RELEASES:
            src = ("gencode", "gencode")
        if src:
            fill = (gencode_table(L, release) if src[1] == "gencode" else pin_table(L, src[0]) if src[1] == "pin"
                    else vendor_table(L, src[0]))
            for gid, n in out.items():
                if not n and fill.get(gid):
                    out[gid] = fill[gid]
        _NAMES[key] = out
    return _NAMES[key]


def ids_of_names(names):
    """{name: set of gene ids} from {gene id: name}."""
    out = collections.defaultdict(set)
    for gid, n in names.items():
        if n:
            out[n].add(gid)
    return out


class Updater:
    """The committee's updater of symbols (module docstring)."""

    def __init__(self, L, organism):
        p = L.authority(f"symbol_periods_{organism}.tsv.gz")
        t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
        self.approved = set(t.loc[(t.status_today == "approved") & (t.symbol_today == t.symbol), "symbol"])
        lead = collections.defaultdict(set)
        for s, st, today in zip(t.symbol, t.status_today, t.symbol_today):
            if st == "approved" and today:
                lead[s].add(today)
        self.lead = lead

    def __call__(self, symbol):
        if symbol in self.approved:
            return symbol
        got = self.lead.get(symbol, set())
        return next(iter(got)) if len(got) == 1 else ""


class Walk:
    """Ensembl's gene-level record walked between releases (the harness's reader of the history table)."""

    def __init__(self, organism, last=TARGET):
        from idtrack_reproducibility.harness import make_queries as M
        self.T = M.Truth(organism, last)

    def __call__(self, gene_id, from_release, to_release):
        got = self.T.walk_series(gene_id, from_release, [to_release], strict=False)
        return sorted(got.get(to_release, set()))


def date_list(L, organism, tokens, kind):
    """The overlap dating of one list (the vocabularies experiment's rule; `kind` symbol, gene_id): a dict with the best
    releases, the range and the class."""
    from idtrack_reproducibility.experiments.vocabularies import date as D
    from idtrack_reproducibility.experiments.vocabularies import roster
    from idtrack_reproducibility.experiments.vocabularies.profiles import Presence
    P = presence(L, organism)
    toks = sorted(set(tokens))
    masks = [P.mask(kind, t) for t in toks]
    rels = P.releases
    d = D.dating(masks, rels, P.first, roster.design())
    return d


def dated_release(d):
    """The one release an overlap dating gives a list (`date_list`): the newest of the releases that fit it best (those
    with the best count; the vocabularies experiment's rule), or None where none does."""
    return max(d["best_releases"]) if d and d["best_releases"] else None


_P = {}


def presence(L, organism):
    from idtrack_reproducibility.experiments.vocabularies.profiles import Presence
    if organism not in _P:
        _P[organism] = Presence(L.data_root, organism)
    return _P[organism]
