"""Ensembl's record of an organism, as the truth of the rebuilding: the history dump of the target release, read whole.

- **The steps.** A step is a mapping session of the target release's core database, crossed between the GTF releases on
  both of its sides as the harness places it (`harness.make_queries.Truth.sides`: where the session's effect appears
  in the GTFs). Consecutive releases without a session have the same gene ids (checked for every pair the pilot reads).
- **Three tiers.** For a gene id that a step retires (in the GTF of the old side, not of the new): *tier 1*, the
  gene-level record: the other gene ids its gene events of the session lead to; *tier 2*, the transcript- and
  translation-level record: the genes that hold, at the new side, a transcript or a translation into which one of the
  retired gene's transcripts or translations at the old side leads by an event of the session, or which keeps its id
  there (GTF transcript tables of both sides); a retired gene without a tier-1 successor but with a tier-2 one has a
  successor that Ensembl itself records. An id is "without a recorded successor" only when both tiers are empty.
- **The fold** (the plan's sealed half): the unit of a gene id is the smallest unversioned gene id of its lineage, the
  ids joined by gene-level recorded links between two different ids anywhere in the dump; a unit is `sealed` when
  the first eight hexadecimal digits of sha256("idtrack-fold-2026-11-30:" + unit) give an odd number.
"""
import collections
import gzip
import os

from idtrack_reproducibility.experiments.rebuild import store as S
from idtrack_reproducibility.harness import harness_lib as H
from idtrack_reproducibility.target import TARGET

SNAPSHOT = TARGET  # the release of the history dump read: the target release
def dump_path(organism, table):
    d = os.path.join(H.truth_dir(organism), "core")
    found = [f for f in os.listdir(d) if f.startswith(f"{organism}_core_{SNAPSHOT}_") and f.endswith(f".{table}.txt.gz")]
    if len(found) != 1:
        raise SystemExit(f"expected one {table} of release {SNAPSHOT} in {d}: {found}")
    return os.path.join(d, found[0])


def events(organism, force=False):
    """Every row of the target release's `stable_id_event` (all types) as a data frame, cached in `derived/` under the
    release of the dump it holds (`force`: made again from the dump)."""
    import pandas as pd

    cache = os.path.join(S.root(), "derived", organism, f"stable_id_event_{SNAPSHOT}.parquet")
    if os.path.exists(cache) and not force:
        return pd.read_parquet(cache)
    rows = []
    with gzip.open(dump_path(organism, "stable_id_event"), "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows.append((None if f[0] == "\\N" else f[0], f[1], None if f[2] == "\\N" else f[2], f[3], int(f[4]), f[5],
                         float(f[6])))
    df = pd.DataFrame(rows, columns=["old_id", "old_version", "new_id", "new_version", "session", "type", "score"])
    os.makedirs(os.path.dirname(cache), exist_ok=True)
    df.to_parquet(cache + ".tmp", index=False)
    os.replace(cache + ".tmp", cache)
    return df


def units(gene_events):
    """{gene id: unit}: the smallest gene id of each lineage joined by gene-level links between different ids."""
    parent = {}

    def find(x):
        while parent.setdefault(x, x) != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for o, n in zip(gene_events["old_id"], gene_events["new_id"]):
        o, n = (o if isinstance(o, str) else None), (n if isinstance(n, str) else None)  # a missing id: None or NaN
        if o is None or n is None:
            if o is not None:
                find(o)
            if n is not None:
                find(n)
            continue
        a, b = find(o), find(n)
        if a != b:
            parent[max(a, b)] = min(a, b)
    groups = collections.defaultdict(list)
    for x in list(parent):
        groups[find(x)].append(x)
    return {x: min(members) for members in groups.values() for x in members}


class Record:
    """The record of one organism: sessions and their sides, events by type, lineage units."""

    def __init__(self, organism, force=False):
        from idtrack_reproducibility.harness import make_queries as M

        self.organism = organism
        self.truth = M.Truth(organism, SNAPSHOT)
        ev = events(organism, force)
        self.gene = ev[ev["type"] == "gene"]
        self.tx = ev[ev["type"] == "transcript"]
        self.tl = ev[ev["type"] == "translation"]
        self.unit = units(self.gene)
        self.sessions = self.truth.sessions
        self.steps = [s for s in self.truth.order if None not in self.truth.sides(s)]

    def unit_of(self, gene_id):
        return self.unit.get(gene_id, gene_id)

    def sides(self, s):
        return self.truth.sides(s)

    def assemblies(self, s):
        b0, a0 = self.sides(s)
        return self.truth.assembly.get(b0, ""), self.truth.assembly.get(a0, "")

    def successors(self, table, s):
        """{old id: {new ids}} of one session's events of one type (an event to nothing is left out)."""
        out = collections.defaultdict(set)
        t = table[table["session"] == s]
        for o, n in zip(t["old_id"], t["new_id"]):
            if isinstance(o, str) and isinstance(n, str):
                out[o].add(n)
        return out

    def retired_by_events(self, s):
        """Gene ids with an event of the session to nothing."""
        t = self.gene[(self.gene["session"] == s) & self.gene["new_id"].isna()]
        return set(t["old_id"])

    def scores(self, s):
        """{(old id, new id): Ensembl's score} of the session's gene events between two ids."""
        t = self.gene[(self.gene["session"] == s) & self.gene["new_id"].notna() & self.gene["old_id"].notna()]
        return {(o, n): sc for o, n, sc in zip(t["old_id"], t["new_id"], t["score"])}


def tier2(retired, tx_old, tx_new, tx_succ, tl_succ, gene_of_new):
    """{retired gene: {genes at the new side}} through transcripts and translations (`Record` docstring, tier 2).

    `tx_old`: {gene: [(transcript, translation)]} at the old side; `tx_new`: {transcript: gene} and {translation:
    gene} at the new side (one dict for both kinds of id); `tx_succ`, `tl_succ`: {old id: {new ids}} of the session."""
    out = {}
    for g in retired:
        hits = set()
        for t, p in tx_old.get(g, ()):
            for x in {t} | tx_succ.get(t, set()):
                y = gene_of_new.get(x)
                if y and y != g:
                    hits.add(y)
            if p:
                for x in {p} | tl_succ.get(p, set()):
                    y = gene_of_new.get(x)
                    if y and y != g:
                        hits.add(y)
        if hits:
            out[g] = hits
    return out
