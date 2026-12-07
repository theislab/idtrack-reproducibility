"""The answers of every route that reads no IDTrack, for every question the units ask (no graph, no IDTrack).

Usage: python -m idtrack_reproducibility.experiments.uc_gwas.routes

A question is a reported string, and for the routes that read a release, the release at the paper's date. Every
answer is a set of Ensembl gene ids of the target release (several: a tie; an answered committee gene without an
Ensembl gene of the target is written `HGNC:<n>`, which no truth of place can judge).

Routes (what a careful analyst can do without IDTrack; each source as its maker documents it):

- `exact`: the string as an approved symbol of the committee's complete set of today (letter case as written);
- `committee`: the committee's Multi-Symbol Checker's order: approved (also in another letter case), else the genes
  that list it as a previous symbol, else as an alias (several: a tie). The two-line recipe of the experiments
  (by id, else by symbol after an updater) is this route here: the catalogue's column holds no id;
- `ncbi_today`: NCBI's gene table of today as an updater: its official symbol, else the genes that list the string as
  a synonym; the GeneID to Ensembl by NCBI's `gene2ensembl`, else the committee's Ensembl column;
- `loc_ncbi`: a string `LOC<n>` read as NCBI GeneID n (NCBI's own provisional name), carried to today by NCBI's
  `gene_history`, then to Ensembl as above;
- `ensembl_id`: a string that is an Ensembl gene id (`ENSG` and eleven digits, a version ignored) walked through
  Ensembl's record in three tiers (below) from the release at the paper's date, or where the id is not a gene there,
  from the nearest release at which it is (before the date first);
- `release_aware`: the string as the GTF `gene_name` of a gene of the primary assembly at the release at the paper's
  date (exactly as written, else without letter case), each gene walked to the target through Ensembl's record in three
  tiers: the gene's own history (the benchmark's strict walk with living ids, `TruthA.walk_fwd`); where that ends, the
  history of the gene's transcripts and then of its translations (`stable_id_event` rows of type `transcript` and
  `translation`, crossed from the release on), to the genes of the target that hold the ids reached; `how` says the
  tier;
- `release_prev`: the same with the table of the release before (one release off);
- `archive_nearest`: the same with the table nearest to the paper's date that holds the string as a gene name
  (before the date first, else after): the release found by hand, by looking for the name in every archived table;
- `archive_alive`: the newest table of any release that holds the string as a gene name, its genes kept where they
  are genes of the target (no walk of the record): a second form of the release found by hand;
- `composite`: the careful recipe, each source for the names its maker wrote: `ensembl_id`, else `committee`, else
  `loc_ncbi`, else `release_aware`, else `archive_nearest`; `how` names the step that answered;
- `composite_alive`: `committee`, else `archive_alive`, else `loc_ncbi` (the order of an earlier reading of these
  data, kept so that its numbers can be checked).

Writes `routes/answers.tsv.gz`: route, string, release (empty for routes that read no release), answer, how.
"""
import collections
import gzip
import os
import re

from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.uc_gwas import paths as P
from idtrack_reproducibility.harness import harness_lib as H

LOC = re.compile(r"^LOC(\d+)$")
ENSG = re.compile(r"^(ENSG\d{11})(\.\d+)?$")
SYMBOL_ROUTES = ("exact", "committee", "ncbi_today", "loc_ncbi")
RELEASE_ROUTES = ("ensembl_id", "release_aware", "release_prev", "archive_nearest", "archive_alive", "composite", "composite_alive")
ROUTES = SYMBOL_ROUTES + RELEASE_ROUTES
ROUTE_SOURCES = {
    "exact": ("committee",), "committee": ("committee",),
    # NCBI's GeneID carried to Ensembl by `gene2ensembl`, else by the committee's Ensembl column: two sources in turn
    "ncbi_today": ("ncbi", "committee"), "loc_ncbi": ("ncbi", "committee"),
    "ensembl_id": ("ensembl",), "release_aware": ("ensembl",), "release_prev": ("ensembl",),
    "archive_nearest": ("ensembl",), "archive_alive": ("ensembl",),
    "composite": ("ensembl", "committee", "ncbi", "ensembl", "ensembl"),
    "composite_alive": ("committee", "ensembl", "ncbi"),
}
"""The sources each route draws its answers from, in the order it tries them (`experiments/composed.py`): `ncbi_today`,
`loc_ncbi`, `composite` and `composite_alive` are composed."""


def _read_units():
    with gzip.open(P.tables("units.tsv.gz"), "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(head, line.rstrip("\n").split("\t")))


class Committee:
    """The committee's reading of a string today, and its genes as Ensembl genes of the target."""

    def __init__(self, at_target):
        self.hg = N.Hgnc()
        self.h_target = N.Hgnc(P.hgnc_target())
        self.at_target = at_target

    def ensembl(self, h):
        for t in (self.h_target, self.hg):
            e = t.ensembl.get(h)
            if e and e in self.at_target:
                return e
        return h

    def exact(self, s):
        return {self.ensembl(self.hg.approved[s])} if s in self.hg.approved else set()

    def read(self, s):
        ids, how = self.hg.authority(s)
        return {self.ensembl(h) for h in ids}, how


class NcbiRecord:
    """NCBI's gene table of today, its history of GeneIDs and its links to Ensembl."""

    def __init__(self, committee):
        self.ncbi = N.Ncbi()
        self.c = committee
        self.syn = collections.defaultdict(set)
        self.official = collections.defaultdict(set)
        with gzip.open(P.truth("ncbi", "Homo_sapiens.gene_info.gz"), "rt") as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                self.official[f[2]].add(f[1])
                for s in f[4].split("|"):
                    if s and s != "-":
                        self.syn[s].add(f[1])
        self.ens = collections.defaultdict(set)
        with gzip.open(P.truth("ncbi", "gene2ensembl.tsv.gz"), "rt") as fh:
            next(fh)
            for line in fh:
                f = line.split("\t", 3)
                if f[0] == "9606":
                    self.ens[f[1]].add(f[2])

    def to_ensembl(self, gid):
        e = {x for x in self.ens.get(gid, ()) if x in self.c.at_target}
        if e:
            return e
        h = self.c.hg.by_entrez.get(gid)
        return {self.c.ensembl(h)} if h else set()

    def links(self, gid):
        """Every Ensembl gene of the target that NCBI's `gene2ensembl` or the committee's columns link to the GeneID."""
        e = {x for x in self.ens.get(gid, ()) if x in self.c.at_target}
        h = self.c.hg.by_entrez.get(gid)
        if h:
            x = self.c.ensembl(h)
            if x in self.c.at_target:
                e.add(x)
        return e

    def today(self, s):
        ids = self.official.get(s) or self.syn.get(s) or set()
        return set().union(*(self.to_ensembl(g) for g in ids)) if ids else set()

    def loc(self, s):
        m = LOC.match(s)
        if not m:
            return set(), ""
        g, how = self.ncbi.carry(m.group(1))
        return (self.to_ensembl(g), how) if g else (set(), how)


class Record:
    """Ensembl's archived gene tables and recorded history: a name at a release, walked to the target in 3 tiers."""

    def __init__(self, names):
        from idtrack_reproducibility.families.astar.truth import TruthA

        self.tr = TruthA(P.ORG, P.TARGET)
        self.rels = sorted(r for r in self.tr.genes if r <= P.TARGET)
        want, want_low = set(names), {s.lower() for s in names}
        self.exact = collections.defaultdict(dict)  # name -> {release: genes}
        self.low = collections.defaultdict(dict)
        for r in self.rels:
            for gid, row in self.tr.genes[r].items():
                n = row.get("gene_name") or ""
                if row.get("region") != "primary" or not n:
                    continue
                if n in want:
                    self.exact[n].setdefault(r, set()).add(gid)
                if n.lower() in want_low:
                    self.low[n.lower()].setdefault(r, set()).add(gid)
        self.walks = {}
        self._tx = None

    def genes_at(self, s, r):
        g = self.exact.get(s, {}).get(r)
        if g:
            return set(g), "exact"
        g = self.low.get(s.lower(), {}).get(r)
        return (set(g), "case") if g else (set(), "")

    def _transcript_history(self):
        """Transcript and translation events of the target's core database, by session; the target's ids, their genes."""
        if self._tx is None:
            succ = {"transcript": collections.defaultdict(lambda: collections.defaultdict(set)),
                    "translation": collections.defaultdict(lambda: collections.defaultdict(set))}
            core = [f for f in os.listdir(P.truth("core")) if f.endswith(f"_core_{P.TARGET}_38.stable_id_event.txt.gz")][0]
            with gzip.open(P.truth("core", core), "rt") as fh:
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if f[5] in succ and f[0] != "\\N":
                        succ[f[5]][int(f[4])][f[0]].add(None if f[2] == "\\N" else f[2])
            t_target, p_target = {}, {}
            for row in H.gtf_tx(P.ORG, P.TARGET):
                t_target[row["transcript_id"]] = row["gene_id"]
                if row.get("protein_id"):
                    p_target[row["protein_id"]] = row["gene_id"]
            self._tx = (succ, t_target, p_target)
        return self._tx

    def _ids_at(self, r):
        """{gene: (transcript ids, translation ids)} of release r."""
        by_gene = collections.defaultdict(lambda: (set(), set()))
        for row in H.gtf_tx(P.ORG, r) or ():
            t, p = by_gene[row["gene_id"]]
            t.add(row["transcript_id"])
            if row.get("protein_id"):
                p.add(row["protein_id"])
        return by_gene

    def _walk_ids(self, ids, kind, r):
        succ, t_target, p_target = self._transcript_history()
        at = t_target if kind == "transcript" else p_target
        fr = set(ids)
        for s in self.tr.order:
            if not (r < self.tr.eff[s] <= P.TARGET):
                continue
            ev = succ[kind].get(s)
            if not ev:
                continue
            nxt = set()
            for x in fr:
                if x in ev:
                    nxt |= {y for y in ev[x] if y}
                else:
                    nxt.add(x)
            fr = nxt
        return {at[x] for x in fr if x in at}

    def gene_walk(self, gid, r):
        """The genes of the target that the gene's own record reaches (first tier)."""
        if (gid, r) not in self.walks:
            self.walks[(gid, r)] = {x.split(".")[0] for x in (self.tr.walk_fwd(gid, r, P.TARGET, True, living=True)
                                                              if r < P.TARGET else {gid})}
        return self.walks[(gid, r)]

    def prepare(self, reads, extra=()):
        """Walk every (string, release) of `reads`: the genes' own record first; for the genes whose record ends, the
        record of their transcripts, then of their translations (second and third tiers), one release at a time."""
        pending = collections.defaultdict(set)
        for g, r in extra:
            if not self.gene_walk(g, r) and r < P.TARGET:
                pending[r].add(g)
        for s, r in reads:
            for g in self.genes_at(s, r)[0]:
                if not self.gene_walk(g, r) and r < P.TARGET:
                    pending[r].add(g)
        self.lower = {}
        for r, genes in sorted(pending.items()):
            ids = self._ids_at(r)
            for g in genes:
                t, p = ids.get(g, (set(), set()))
                got = self._walk_ids(t, "transcript", r)
                if got:
                    self.lower[(g, r)] = (got, "transcript")
                    continue
                got = self._walk_ids(p, "translation", r)
                self.lower[(g, r)] = (got, "translation" if got else "")

    def walk(self, gid, r):
        """(genes of the target, tier): `gene` (the gene's own record), `transcript`, `translation`, or `` (none)."""
        got = self.gene_walk(gid, r)
        if got:
            return got, "gene"
        return self.lower.get((gid, r), (set(), ""))

    def read(self, s, r):
        genes, match = self.genes_at(s, r)
        if not genes:
            return set(), "not_a_name"
        out, tiers = set(), set()
        for g in genes:
            got, tier = self.walk(g, r)
            out |= got
            if tier:
                tiers.add(tier)
        order = ("gene", "transcript", "translation")
        return out, (f"{match}:" + ",".join(t for t in order if t in tiers)) if out else f"{match}:ends"

    def id_release(self, s, r):
        """(id, release to read it at) for a string that is an Ensembl gene id, else (None, None)."""
        m = ENSG.match(s)
        if not m:
            return None, None
        rels = sorted(x for x in self.tr.present.get(m.group(1), ()) if x <= P.TARGET)
        before = [x for x in rels if x <= r]
        after = [x for x in rels if x > r]
        return m.group(1), (before[-1] if before else after[0] if after else None)

    def read_id(self, s, r):
        gid, at = self.id_release(s, r)
        if gid is None:
            return set(), ""
        if at is None:
            return set(), "not_a_gene"
        got, tier = self.walk(gid, at)
        return got, f"r{at}:{tier or 'ends'}"

    def nearest(self, s, r):
        """The release nearest to r whose table holds s as a gene name (r or before first, else after)."""
        rels = sorted(self.exact.get(s, {}))
        before = [x for x in rels if x <= r]
        after = [x for x in rels if x > r]
        return before[-1] if before else (after[0] if after else None)

    def newest_alive(self, s, at_target):
        rels = sorted(self.exact.get(s, {}))
        if not rels:
            return set(), ""
        r = rels[-1]
        g = {x for x in self.exact[s][r] if x in at_target}
        return g, f"r{r}"


def main():
    units = list(_read_units())
    qs = sorted({(u["string"], int(u["release_at_date"])) for u in units})
    strings = sorted({s for s, _ in qs})
    at_target = set(H.gtf_genes(P.ORG, P.TARGET) or {})
    com = Committee(at_target)
    nc = NcbiRecord(com)
    rec = Record(strings)
    os.makedirs(P.routes(), exist_ok=True)
    out = P.routes("answers.tsv.gz")
    sym = {}
    with gzip.open(out + ".part", "wt") as fh:
        fh.write("route\tstring\trelease\tanswer\thow\n")

        def put(route, s, r, ans, how):
            fh.write(f"{route}\t{s}\t{r}\t{'|'.join(sorted(ans))}\t{how}\n")

        for s in strings:
            e = com.exact(s)
            c, chow = com.read(s)
            t = nc.today(s)
            lo, lhow = nc.loc(s)
            sym[s] = dict(committee=(c, chow), loc=(lo, lhow))
            put("exact", s, "", e, "approved" if e else "")
            put("committee", s, "", c, chow if c else "")
            put("ncbi_today", s, "", t, "")
            put("loc_ncbi", s, "", lo, lhow)
        alive = {s: rec.newest_alive(s, at_target) for s in strings}
        reads = set(qs) | {(s, max(r - 1, rec.rels[0])) for s, r in qs}
        reads |= {(s, rec.nearest(s, r)) for s, r in qs if rec.nearest(s, r) is not None}
        ids = {rec.id_release(s, r) for s, r in qs}
        rec.prepare(reads, extra={(g, at) for g, at in ids if g and at is not None})
        for s, r in sorted(qs, key=lambda q: (q[1], q[0])):
            ei, ehow = rec.read_id(s, r)
            put("ensembl_id", s, r, ei, ehow)
            ra, rhow = rec.read(s, r)
            put("release_aware", s, r, ra, rhow)
            rp, phow = rec.read(s, max(r - 1, rec.rels[0])) if r > rec.rels[0] else (ra, rhow)
            put("release_prev", s, r, rp, phow)
            n = rec.nearest(s, r)
            an, nhow = rec.read(s, n) if n is not None else (set(), "not_a_name")
            put("archive_nearest", s, r, an, f"r{n}:{nhow}" if n is not None else nhow)
            put("archive_alive", s, r, *alive[s])
            c, chow = sym[s]["committee"]
            lo, _ = sym[s]["loc"]
            for ans, how in ((ei, "ensembl_id"), (c, "committee"), (lo, "loc_ncbi"), (ra, "release_aware"),
                             (an, "archive_nearest")):
                if ans:
                    break
            put("composite", s, r, ans, how if ans else "")
            for ans, how in ((c, "committee"), (alive[s][0], "archive_alive"), (lo, "loc_ncbi")):
                if ans:
                    break
            put("composite_alive", s, r, ans, how if ans else "")
    os.replace(out + ".part", out)
    print(len(qs), "questions", len(strings), "strings")


if __name__ == "__main__":
    main()
