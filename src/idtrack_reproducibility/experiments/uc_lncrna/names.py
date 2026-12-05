"""Ensembl's gene tables of every release read as a reader with the archive files would read them, and Ensembl's record
walked from a release to a later one (no graph, no IDTrack).

- `Tables(names)`: for each release of `RELEASES`, the genes whose GTF `gene_name` is each of `names`, exactly as
  written, on the primary assembly and on patches and haplotypes apart (`gtf/genes_<release>.tsv.gz` of the truth
  store). No release after the target release is read.
- `Walk`: the benchmark's strict walk of Ensembl's mapping sessions with living ids (`TruthA.walk_series(...,
  strict=True, living=True)`, the walk of family D3 and of the knowledge experiment's release-aware baseline) from the
  release a name is read at to the releases asked, and, where it ends, the record's second tier (the gene's
  transcripts and translations walked: `authority_record.tiers.TxRecord`), each labelled.
- `release_dates()`: {release: its date} (`families/d/inputs/`), and `era_release`, the release of a paper's date.
- GENCODE's human releases and Ensembl's (`GENCODE_TO_ENSEMBL`): GENCODE 19 is Ensembl 74 (GRCh37); from GENCODE 20
  (Ensembl 76) on, each GENCODE release is one Ensembl release, as GENCODE's own release table states.
"""
import collections
import csv
import datetime
import gzip
import os

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.uc_lncrna import paths as P

RELEASES = tuple(range(54, P.SNAPSHOT + 1))  # every human release of the truth store's GTF tables that may be read
# GENCODE human release -> Ensembl release (GENCODE's release history: v19 = 74 on GRCh37; v20 = 76 ... v49 = 115).
GENCODE_TO_ENSEMBL = {19: 74, 20: 76, 21: 77, 22: 79, 23: 81, 24: 83, 25: 85, 26: 88, 27: 90, 28: 92, 29: 94, 30: 96,
                      31: 97, 32: 98, 33: 99, 34: 100, 35: 101, 36: 102, 37: 103, 38: 104, 39: 105, 40: 106, 41: 107,
                      42: 108, 43: 109, 44: 110, 45: 111, 46: 112, 47: 113, 48: 114, 49: 115}


class Tables:
    """{release: {name: {"primary": {gene ids}, "other": {gene ids}}}} for the names asked (module docstring)."""

    def __init__(self, names, releases=RELEASES):
        want = set(names)
        self.at = {}
        self.biotype = {}
        for r in releases:
            p = P.gene_table(r)
            if not os.path.exists(p):
                continue
            d = collections.defaultdict(lambda: {"primary": set(), "other": set()})
            with gzip.open(p, "rt") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    n = row["gene_name"]
                    if n in want:
                        d[n]["primary" if row["region"] == "primary" else "other"].add(row["gene_id"])
                        self.biotype[(row["gene_id"], r)] = row["gene_biotype"]
            self.at[r] = dict(d)
        self.releases = sorted(self.at)

    def genes(self, name, release, region="primary"):
        e = self.at.get(release, {}).get(name)
        return set(e[region]) if e else set()

    def holders(self, name):
        """The releases whose primary-assembly table holds the name."""
        return [r for r in self.releases if self.genes(name, r)]

    def readings(self, name):
        """{release: frozenset(gene ids)} where the name names primary-assembly genes."""
        return {r: frozenset(self.genes(name, r)) for r in self.holders(name)}


class Walk:
    """Ensembl's record walked forward (module docstring); answers are cached per (gene, release)."""

    def __init__(self, targets=(P.SNAPSHOT,)):
        from idtrack_reproducibility.experiments.authority_record.tiers import TxRecord
        from idtrack_reproducibility.families.astar.truth import TruthA
        self.targets = tuple(sorted(targets))
        self.tr = TruthA(P.ORGANISM, max(self.targets))
        self.tx = TxRecord(self.tr, max(self.targets))
        self.cache = {}

    def walk(self, gene, release, target):
        """(genes at target, tier): tier `gene` (the gene record reaches a gene), `product` (the gene record ends and
        its transcripts or translations continue under these genes; at the snapshot only), `none`."""
        key = (gene, release)
        if key not in self.cache:
            series = self.tr.walk_series(gene, release, list(self.targets), True, living=True)
            self.cache[key] = {t: {x.split(".")[0] for x in v} for t, v in series.items()}
        got = self.cache[key].get(target, set())
        if got:
            return got, "gene"
        if target == max(self.targets):
            g, _ = self.tx.genes(gene, release)
            if g:
                return set(g), "product"
        return set(), "none"

    def walk_all(self, genes, release, target):
        out, tiers = set(), set()
        for g in genes:
            got, tier = self.walk(g, release, target)
            out |= got
            tiers.add(tier)
        tier = "gene" if "gene" in tiers else "product" if "product" in tiers else "none"
        return out, tier


def release_dates():
    """{release: date} from the family D inputs: the GTF's date where `ensembl_gtf_dates.tsv` has it, else the first
    day of the release's month (`ensembl_releases.tsv`); releases after the snapshot are left out."""
    base = os.path.join(CFG.get().families, "d", "inputs")
    out = {}
    with open(os.path.join(base, "ensembl_releases.tsv")) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out[int(row["release"])] = datetime.date.fromisoformat(row["month"] + "-01")
    with open(os.path.join(base, "ensembl_gtf_dates.tsv")) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out[int(row["release"])] = datetime.date.fromisoformat(row["gtf_date"][:10])
    return {r: d for r, d in out.items() if r <= P.SNAPSHOT}


def era_release(published, dates, months=12):
    """The newest release whose month lies at least `months` months before a paper's first publication (ISO date)."""
    if not published:
        return None
    d = datetime.date.fromisoformat(published[:10])
    cut = datetime.date(d.year - months // 12, d.month, 1)
    ok = [r for r, m in dates.items() if m <= cut]
    return max(ok) if ok else None
