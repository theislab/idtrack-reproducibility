"""The committee's record and NCBI's record of human gene names: the readers every step uses (nothing of IDTrack).

- `Hgnc(path)`: one HGNC complete set (the current file of the data root, or a dated file of its archive): approved
  symbol -> HGNC id; previous and alias symbols -> HGNC ids (upper-cased keys: HGNC's own search ignores letter
  case); HGNC id -> symbol, location, NCBI gene id, Ensembl gene id, UniProt accessions. Rows of another status
  (`Entry Withdrawn` in older files) are not genes.
- `Ncbi()`: NCBI's `gene_history` (a discontinued GeneID -> the GeneID it was merged into, or nothing) and
  `gene_info` (the current GeneIDs of human), so that a GeneID written years ago is carried to today's gene.
- `classify(symbol, truth, hgnc)`: what a symbol is today with respect to the gene it was written for (`CLASSES`).
"""
import collections
import csv
import gzip

from idtrack_reproducibility.experiments.knowledge import paths as P

csv.field_size_limit(1 << 30)

# What a symbol written for a gene is today, by HGNC's record of today (the coordinator's split of every count):
CLASSES = {
    "current": "the approved symbol of its gene today",
    "renamed_unique": "not approved for any gene today; a previous or alias symbol of its gene only (harmless)",
    "renamed_shared": "not approved for any gene today; a previous or alias symbol of two or more genes today",
    "renamed_other": "not approved for any gene today; a previous or alias symbol of one other gene only (dangerous)",
    "renamed_unrecorded": "not approved for any gene today and recorded for none: today's record does not lead back to its gene",
    "another_gene": "today the approved symbol of another gene (dangerous)",
    "truth_open": "the gene it was written for cannot be carried to a gene of today's record",
}
DANGEROUS = ("another_gene", "renamed_other", "renamed_shared")


def _split(value):
    return [s for s in (value or "").strip('"').split("|") if s]


class Hgnc:
    def __init__(self, path=None):
        path = path or P.truth(*P.HGNC_CURRENT)
        self.path = path
        self.approved = {}  # symbol -> hgnc id
        self.prev = collections.defaultdict(set)  # SYMBOL -> hgnc ids that list it as previous symbol
        self.alias = collections.defaultdict(set)  # SYMBOL -> hgnc ids that list it as alias
        self.symbol, self.location, self.entrez, self.ensembl, self.changed = {}, {}, {}, {}, {}
        self.uniprot = collections.defaultdict(set)
        self.by_entrez, self.by_ensembl = {}, {}
        self.by_uniprot = collections.defaultdict(set)
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r.get("status", "Approved") != "Approved":
                    continue
                h = r["hgnc_id"]
                self.approved[r["symbol"]] = h
                self.symbol[h], self.location[h] = r["symbol"], r.get("location", "")
                self.changed[h] = r.get("date_symbol_changed", "") or ""
                for s in _split(r.get("prev_symbol")):
                    self.prev[s.upper()].add(h)
                for s in _split(r.get("alias_symbol")):
                    self.alias[s.upper()].add(h)
                if r.get("entrez_id"):
                    self.entrez[h] = r["entrez_id"]
                    self.by_entrez[r["entrez_id"]] = h
                if r.get("ensembl_gene_id"):
                    self.ensembl[h] = r["ensembl_gene_id"]
                    self.by_ensembl[r["ensembl_gene_id"]] = h
                for u in _split(r.get("uniprot_ids")):
                    self.uniprot[h].add(u)
                    self.by_uniprot[u].add(h)
        self.approved_upper = collections.defaultdict(set)
        for s, h in self.approved.items():
            self.approved_upper[s.upper()].add(h)

    def recorded(self, symbol):
        """HGNC ids that record `symbol` as a previous or alias symbol (letter case ignored)."""
        u = symbol.upper()
        return self.prev.get(u, set()) | self.alias.get(u, set())

    def synonym_of_other(self, symbol):
        """HGNC ids other than the symbol's own approved gene that record it as a previous or alias symbol."""
        own = self.approved.get(symbol)
        return {h for h in self.recorded(symbol) if h != own}

    def authority(self, symbol):
        """The committee's reading of a symbol today, as its Multi-Symbol Checker orders it: approved, else the one
        gene with it as previous symbol, else the one gene with it as alias; (hgnc ids, how)."""
        if symbol in self.approved:
            return {self.approved[symbol]}, "approved"
        u = symbol.upper()
        if len(self.approved_upper.get(u, ())) == 1:
            return set(self.approved_upper[u]), "approved_case"
        if self.prev.get(u):
            return set(self.prev[u]), "previous"
        if self.alias.get(u):
            return set(self.alias[u]), "alias"
        return set(), "none"


def fold(unit):
    """`sealed` or `open`: the fold of the development data (the unit here: the committee identifier as the committee
    writes it, `HGNC:<n>`; for a unit without one, its second identifier as the collection writes it)."""
    import hashlib

    h = int(hashlib.sha256(("idtrack-fold-2026-11-30:" + unit).encode()).hexdigest()[:8], 16)
    return "sealed" if h % 2 == 1 else "open"


def classify(symbol, truth, hgnc):
    """The class of `symbol` written for the HGNC gene `truth` (None: the truth could not be carried to today)."""
    if truth is None:
        return "truth_open"
    owner = hgnc.approved.get(symbol)
    if owner is None:
        owners = hgnc.approved_upper.get(symbol.upper(), set())
        owner = next(iter(owners)) if len(owners) == 1 else None
    if owner == truth:
        return "current"
    if owner is not None:
        return "another_gene"
    rec = hgnc.recorded(symbol)
    if len(rec) >= 2:
        return "renamed_shared"
    if rec:
        return "renamed_unique" if truth in rec else "renamed_other"
    return "renamed_unrecorded"


class Ncbi:
    def __init__(self):
        self.current = set()
        self.symbol = {}
        with gzip.open(P.truth(*P.NCBI_GENE_INFO), "rt") as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                self.current.add(f[1])
                self.symbol[f[1]] = f[2]
        self.history = {}  # discontinued GeneID -> GeneID it went to ('' when none)
        with gzip.open(P.truth(*P.NCBI_GENE_HISTORY), "rt") as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[0] == "9606":
                    self.history[f[2]] = "" if f[1] == "-" else f[1]

    def carry(self, gene_id):
        """(today's GeneID or None, how): `current`, `merged` (followed through gene_history), `discontinued`,
        `unknown`."""
        g, how, seen = str(gene_id).strip(), "current", set()
        if g.endswith(".0"):
            g = g[:-2]
        while g in self.history and g not in seen:
            seen.add(g)
            g, how = self.history[g], "merged"
            if not g:
                return None, "discontinued"
        if g in self.current:
            return g, how
        return None, "unknown"


def publications():
    """{GeneID: number of PubMed ids} of human from NCBI's gene2pubmed (the store's copy)."""
    n = collections.Counter()
    with gzip.open(P.raw("gene2pubmed.gz"), "rt") as fh:
        next(fh)
        for line in fh:
            if line.startswith("9606\t"):
                n[line.split("\t", 2)[1]] += 1
    return n


def pub_stratum(k):
    if k is None:
        return "unknown"
    return "0-9" if k < 10 else "10-99" if k < 100 else "100-999" if k < 1000 else "1000+"
