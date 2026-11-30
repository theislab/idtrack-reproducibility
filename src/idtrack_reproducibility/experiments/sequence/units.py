"""The units of the sequence experiment, read from Ensembl's own files (the truth store's GTF gene tables and the
history tables of the release-115 core database, through the harness's `Truth`), never from IDTrack.

- **Retired ids**: every gene id whose last release listing it (`L`) is before the target, taken at `L`; its region
  there (`primary` or `patch`); its lineage (the ids Ensembl's events join to it, as one cluster).
- **Recorded links**: every event of the history between two different ids, `x` at the release before the session
  takes effect (`L`) and `y` at the first release after it (`T`), with Ensembl's score.
- **The record's second tier**: the transcripts and translations of a retired gene at `L` (the truth store's
  transcript tables of the GTF) followed through the transcript- and translation-level events of the sessions
  between `L` and the next release (the same history dump): the genes of the next release that hold an id Ensembl's
  record carries them to are successors Ensembl itself states, though not at the gene level.
- **Folds**: every unit belongs to the open or the sealed half by its lineage (`fold`).
- **Controls**: genes listed under the same id at `L` and at a later release, no event joining them to another id in
  between, with the same version (`unchanged`) or another (`version_changed`: the model changed, the gene is the
  same by Ensembl's own statement; where a GTF writes no versions, the events say which), drawn per
  biotype group with a recorded seed; each paired with its nearest neighbour at the target (the gene of the target
  whose span is closest to the control's without sharing an exon base with it, either strand), with its tandem
  neighbour (the nearest such gene on the same strand), with an antisense gene (a gene on the other strand whose
  span overlaps the control's, the nearest if several), with a random gene of its biotype group at the target, and,
  in a step of its own (`paralogs`), with its nearest paralogue by Ensembl's own homology (the paralogue of highest
  identity in the release's BioMart).
"""
import bisect
import collections
import gzip
import hashlib
import os
import random

from idtrack_reproducibility.harness import harness_lib as H
from idtrack_reproducibility.harness.make_queries import Truth

FOLD_SALT = "idtrack-fold-2026-11-30:"


def fold(unit):
    """`open` or `sealed`: the half of the development data a unit belongs to (the unit of this experiment is a
    lineage, named by its smallest gene id). IDTrack's accuracy is read on the open half only until the freeze; the
    instrument's controls, which hold no answer of IDTrack, use both."""
    return "sealed" if int(hashlib.sha256((FOLD_SALT + unit).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"

SMALL_RNA = {"miRNA", "snRNA", "snoRNA", "scaRNA", "misc_RNA", "rRNA", "rRNA_pseudogene", "Mt_tRNA", "Mt_rRNA",
             "ribozyme", "sRNA", "scRNA", "vault_RNA", "Y_RNA", "tRNA", "piRNA", "vaultRNA"}
LNC = {"lncRNA", "lincRNA", "antisense", "antisense_RNA", "sense_intronic", "sense_overlapping", "processed_transcript",
       "3prime_overlapping_ncRNA", "3prime_overlapping_ncrna", "macro_lncRNA", "bidirectional_promoter_lncRNA",
       "non_coding", "known_ncrna", "ncrna_host"}


def group(biotype):
    """The biotype group a rate is reported by: protein_coding, lncrna, pseudogene, small_rna, ig_tr, other.

    By Ensembl's biotype names: IG and TR gene segments (`IG_*`, `TR_*`, their pseudogenes included) apart; then
    every name with `pseudogene`; the small RNAs (`SMALL_RNA`, Ensembl's small non-coding biotypes of every release);
    the long non-coding ones (`LNC`, their names over the releases); protein-coding genes."""
    b = biotype or ""
    if b.startswith(("IG_", "TR_")):
        return "ig_tr"
    if b in SMALL_RNA:
        return "small_rna"
    if "pseudogene" in b:
        return "pseudogene"
    if b in LNC:
        return "lncrna"
    if b == "protein_coding":
        return "protein_coding"
    return "other"


class Units:
    """The units of one organism up to a target release."""

    def __init__(self, org, target=115):
        self.org, self.target = org, target
        self.T = Truth(org, target)
        self.last = {g: max(rr) for g, rr in self.T.present.items()}

    def row(self, gid, rel):
        return self.T.genes[rel][gid]

    def retired(self, lo, hi):
        """[(gene id, L)] of the ids last listed at L in [lo, hi] (L before the target)."""
        return sorted((g, L) for g, L in self.last.items() if lo <= L <= hi and L < self.target)

    def links(self, lo, hi):
        """[dict(x, y, L, T, session, score, x_lives)] of the events between two different ids whose session takes
        effect between L in [lo, hi] and the release after it."""
        out = []
        scores = {}
        _, ev, _ = self._events()
        for o, ov, n, nv, s, sc in ev:
            if o and n and o != n:
                scores[(s, o, n)] = max(sc, scores.get((s, o, n), 0.0))
        for s in self.T.order:
            a, b = self.T.sides(s)
            if a is None or b is None or not (lo <= a <= hi):
                continue
            for x, ys in self.T.succ[s].items():
                for y in ys:
                    if x and y and x != y:
                        out.append(dict(x=x, y=y, L=a, T=b, session=s, score=scores.get((s, x, y), ""),
                                        x_lives=b in self.T.present.get(x, ()),
                                        x_at_L=a in self.T.present.get(x, ()), y_at_T=b in self.T.present.get(y, ())))
        return out

    def _events(self):
        if not hasattr(self, "_ev"):
            from idtrack_reproducibility.harness import harness_lib as H
            self._ev = H.core_tables(self.org, self.target)
        return self._ev

    def lineages(self):
        """{id: lineage key} where a lineage is a set of ids joined by Ensembl's events (the smallest id names it)."""
        nb = collections.defaultdict(set)
        for s in self.T.succ:
            for x, ys in self.T.succ[s].items():
                for y in ys:
                    if x and y and x != y:
                        nb[x].add(y)
                        nb[y].add(x)
        key = {}
        for g in nb:
            if g in key:
                continue
            comp, todo = {g}, [g]
            while todo:
                for y in nb[todo.pop()]:
                    if y not in comp:
                        comp.add(y)
                        todo.append(y)
            k = min(comp)
            for y in comp:
                key[y] = k
        return key

    def version_events(self, L, T):
        """(ids whose version an event changes, ids an event joins to another id) over the sessions crossed between
        L and T (for releases whose GTF writes no versions)."""
        _, ev, _ = self._events()
        crossed = set(self.T.sessions_between(L, T))
        changed, joined = set(), set()
        for o, ov, n, nv, s, sc in ev:
            if s in crossed and o:
                if n != o:
                    joined.add(o)
                elif nv != ov:
                    changed.add(o)
        return changed, joined

    def controls(self, L, per_group, seed, target_models, region="primary", T=None, kind="unchanged"):
        """[dict(gene, L, T, kind, group, negatives)] of genes listed at L and at T (default: the target) under the
        same id, no event joining them to another id in between: `unchanged` (the same version) or
        `version_changed` (another version: Ensembl's own statement that the gene's model changed but it is the same
        gene); at most `per_group` per biotype group, drawn with `seed`; the negative partners are genes of T's
        models."""
        T = T or self.target
        at_l, at_t = self.T.genes[L], self.T.genes[T]
        changed, joined = self.version_events(L, T)
        pool = collections.defaultdict(list)
        for g, r in at_l.items():
            t = at_t.get(g)
            if not t or g in joined or g not in target_models.genes:
                continue
            if r["gene_version"] and t["gene_version"]:
                differs = t["gene_version"] != r["gene_version"]
            else:
                differs = g in changed
            if differs != (kind == "version_changed"):
                continue
            if r.get("region", "primary") == region and t.get("region", "primary") == region:
                pool[group(r["gene_biotype"])].append(g)
        # the seed's text: the pilot's controls (unchanged genes, to the target) were drawn with the shorter one
        extra = "" if (T == self.target and kind == "unchanged") else f":{T}:{kind}"
        rng = random.Random(f"{self.org}:{L}:{seed}{extra}")
        by_group = collections.defaultdict(list)
        for g, m in target_models.genes.items():
            by_group[group(m["biotype"])].append(g)
        for v in by_group.values():
            v.sort()
        out = []
        for grp in sorted(pool):
            genes = sorted(pool[grp])
            pick = sorted(rng.sample(genes, min(per_group, len(genes))))
            for g in pick:
                others = [x for x in by_group[grp] if x != g]
                out.append(dict(gene=g, L=L, T=T, kind=kind, group=grp, neighbour=nearest(target_models, g),
                                random=rng.choice(others) if others else "",
                                tandem=nearest(target_models, g, strand="same"), antisense=antisense(target_models, g)))
        return out


def nearest(models, gid, strand=None):
    """The gene of `models` whose span is closest to gid's on its sequence (either strand, or with `strand="same"` on
    gid's strand) and that shares no exon base with it; '' if none."""
    g = models.genes[gid]
    if not hasattr(models, "_by_seq"):
        by = collections.defaultdict(list)
        for k, m in models.genes.items():
            by[m["seq"]].append((m["start"], m["end"], k))
        models._by_seq = {s: sorted(v) for s, v in by.items()}
    row = models._by_seq.get(g["seq"], [])
    starts = [r[0] for r in row]
    i = bisect.bisect_left(starts, g["start"])
    best = None
    for j in range(max(0, i - 60), min(len(row), i + 60)):
        s, e, k = row[j]
        if k == gid:
            continue
        if _shares(models.genes[k], g) or (strand == "same" and models.genes[k]["strand"] != g["strand"]):
            continue
        d = max(0, max(s, g["start"]) - min(e, g["end"]))
        if best is None or (d, k) < best:
            best = (d, k)
    return best[1] if best else ""


def antisense(models, gid):
    """The gene on the other strand whose span overlaps gid's span (the one sharing most of the span); '' if none."""
    g = models.genes[gid]
    other = "-" if g["strand"] == "+" else "+"
    best = None
    for k in models.spans(g["seq"], other, g["start"], g["end"]):
        m = models.genes[k]
        ov = min(m["end"], g["end"]) - max(m["start"], g["start"]) + 1
        if best is None or (-ov, k) < best:
            best = (-ov, k)
    return best[1] if best else ""


def _shares(a, b):
    if a["seq"] != b["seq"]:
        return False
    i = j = 0
    ea, eb = a["exons"], b["exons"]
    while i < len(ea) and j < len(eb):
        if max(ea[i][0], eb[j][0]) <= min(ea[i][1], eb[j][1]):
            return True
        if ea[i][1] < eb[j][1]:
            i += 1
        else:
            j += 1
    return False


class SecondTier:
    """The transcript- and translation-level record of the release-115 history dump, for a retired gene's step
    from its last release to the next."""

    def __init__(self, org, truth):
        self.org, self.T = org, truth
        core, _, _ = H.core_tables(org, truth.T)
        path = os.path.join(H.truth_dir(org), "core", core + ".stable_id_event.txt.gz")
        self.succ = collections.defaultdict(lambda: collections.defaultdict(set))  # session -> old id -> new ids
        with gzip.open(path, "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[5] not in ("transcript", "translation") or f[0] == "\\N" or f[2] == "\\N":
                    continue
                self.succ[int(f[4])][f[0]].add(f[2])
        self.tx = {}

    def tables(self, rel):
        """({transcript or translation id: gene}) of a release's GTF."""
        if rel not in self.tx:
            m = {}
            for r in H.gtf_tx(self.org, rel) or []:
                m[r["transcript_id"]] = r["gene_id"]
                if r.get("protein_id"):
                    m[r["protein_id"]] = r["gene_id"]
            self.tx[rel] = m
        return self.tx[rel]

    def successors(self, gid, L):
        """(the next release, the genes there other than gid that hold an id Ensembl's transcript- or
        translation-level events carry gid's transcripts or translations to)."""
        later = [r for r in self.T.rels if r > L]
        if not later:
            return None, set()
        nxt = later[0]
        own = {k for k, g in self.tables(L).items() if g == gid}
        ids = set(own)
        for s in self.T.sessions_between(L, nxt):
            step = set()
            for x in ids:
                step |= self.succ[s].get(x, set())
            ids = step
        at = self.tables(nxt)
        return nxt, {at[x] for x in ids if x in at} - {gid}
