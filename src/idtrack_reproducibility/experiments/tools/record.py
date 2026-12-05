"""Ensembl's record in three tiers, the lineages, and the sealed fold (docs/experiments/tools.md, "The record" and
"The fold").

- **Lineage**: gene ids joined by a recorded link (an event of the target release's core's `stable_id_event` between
  two different gene ids), over every session; the lineage's unit is its smallest gene id, unversioned, as drawn with
  the fold on Ensembl's record of `fold.RECORD_RELEASE` (`lineage_units`). An id no event joins is its own lineage.
- **Fold**: a unit is sealed when `int(sha256("idtrack-fold-2026-11-30:" + unit)[:8], 16) % 2 == 1`, else open.
  IDTrack's accuracy is computed and read on the open half only; the routes that use no answer of IDTrack may be read on
  both.
- **Tier 1**, the gene-level record: the gene's events walked from the line's release to the target (`Truth.walk_fwd`,
  strict). **Tier 2**, the transcript- and translation-level record: the transcripts the gene had at the line's
  release (Ensembl's GTF of that release), and their translations, walked through the transcript and translation
  events of the same core (the same sessions, the same strict step) to the target; the genes of the target whose
  transcripts or translations they reach. A gene with no tier-1 successor and a tier-2 one has a successor that
  Ensembl's record states one tier down; only a gene with neither is "without a recorded successor".
"""
import collections
import copy
import gzip
import os

from idtrack_reproducibility.harness import harness_lib as H


def events(org, release, kind):
    """(old, new, session, score) rows of one kind (`gene`, `transcript`, `translation`) of the core's
    `stable_id_event` (the dump of the truth store; versions dropped)."""
    raw = os.path.join(H.truth_dir(org), "core")
    f = [x for x in os.listdir(raw) if x.endswith(".stable_id_event.txt.gz") and f"_core_{release}_" in x]
    if len(f) != 1:
        raise FileNotFoundError(f"no single stable_id_event of release {release} for {org}: {f}")
    out = []
    with gzip.open(os.path.join(raw, f[0]), "rt") as fh:
        for line in fh:
            x = line.rstrip("\n").split("\t")
            if x[5] != kind:
                continue
            out.append((None if x[0] == "\\N" else x[0], None if x[2] == "\\N" else x[2], int(x[4]), float(x[6])))
    return out


def lineage_units(organism, truth=None, gene_events=None, sessions=None):
    """{gene id: its lineage's unit} over every id the history (or a GTF, with `truth`) names: the fold's lineage
    units (`fold.lineage_units`, drawn on the organism's record of `fold.RECORD_RELEASE`) of the gene events, a
    `Truth`'s or the rows of `events(org, release, "gene")` with the core's `sessions` (default: the `Truth`'s); an
    id no event names is its own unit."""
    from idtrack_reproducibility.experiments import fold as FO

    sessions = sessions if sessions is not None else truth.sessions
    if gene_events is None:
        rows = ((o, n, s) for s in truth.succ for o, ns in truth.succ[s].items() for n in ns)
    else:
        rows = ((o, n, s) for o, n, s, _ in gene_events)
    units = FO.lineage_units(((o, n, H.rel_int(sessions[s]["new_release"])) for o, n, s in rows),
                             FO.drawn_pairs(organism))
    ids = (set(truth.present) if truth is not None else set()) | set(units)
    return {x: units.get(x, x) for x in ids}


class Tier2:
    """The transcript- and translation-level record of one organism, walked as the gene-level one (`Truth`'s sessions
    and strict step), from a release to the target."""

    def __init__(self, truth, release=None):
        self.truth, self.T = truth, truth.T
        release = self.T if release is None else release  # the core database whose events are walked
        self.walkers = {}
        tx_t = H.gtf_tx(truth.org, self.T) or []
        self.gene_of_tx = {r["transcript_id"]: r["gene_id"] for r in tx_t}
        self.gene_of_tl = {r["protein_id"]: r["gene_id"] for r in tx_t if r.get("protein_id")}
        for kind, present in (("transcript", self.gene_of_tx), ("translation", self.gene_of_tl)):
            w = copy.copy(truth)
            w.succ = collections.defaultdict(lambda: collections.defaultdict(set))
            w.pred = collections.defaultdict(lambda: collections.defaultdict(set))
            w.mito_cut = False
            for o, n, s, _ in events(truth.org, release, kind):
                if o:
                    w.succ[s][o].add(n)
                if n:
                    w.pred[s][n].add(o)
            w.present = {x: {self.T} for x in present}
            self.walkers[kind] = w
        self._tx = {}

    def members(self, gene, rel):
        """(transcripts, translations) of the gene in Ensembl's GTF of the release."""
        if rel not in self._tx:
            by = collections.defaultdict(lambda: (set(), set()))
            for r in H.gtf_tx(self.truth.org, rel) or []:
                t, p = by[r["gene_id"]]
                t.add(r["transcript_id"])
                if r.get("protein_id"):
                    p.add(r["protein_id"])
            self._tx = {rel: dict(by)}  # one release held at a time: the lines are walked release by release
        return self._tx[rel].get(gene, (set(), set()))

    def successors(self, gene, rel):
        """(genes of the target reached through transcripts, through translations)."""
        txs, tls = self.members(gene, rel)
        if rel >= self.T:
            return set(), set()
        gt = {self.gene_of_tx[t] for x in txs for t in self.walkers["transcript"].walk_fwd(x, rel, self.T, True)}
        gp = {self.gene_of_tl[p] for x in tls for p in self.walkers["translation"].walk_fwd(x, rel, self.T, True)}
        return gt, gp
