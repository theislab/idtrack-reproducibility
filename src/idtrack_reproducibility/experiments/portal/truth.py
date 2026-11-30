"""What Ensembl's record, the place, the portal's own rule and the committees say of every removed id
(docs/experiments/portal.md, "The readings"). Imports nothing of `idtrack`.

    python -m idtrack_reproducibility.experiments.portal.truth [--organisms homo_sapiens,mus_musculus]

Reads `<derived>/lists.tsv` (the lists step), the store's GTFs of the pins, and the data root's truth (read only):
the gene and transcript tables of every release's GTF and the history tables of the release-115 core database
(`harness.make_queries.Truth`), HGNC's and MGI's files. Writes `<derived>/truth_<organism>.tsv`, one row per removed
id of the organism (columns `COLUMNS`), and `<derived>/exons_<organism>_<release>.tsv.gz`, the merged exons of each
gene of a stored GTF (family D's reading, `families.d.fetch_exons.models`), checked against the release's CHECKSUMS.

- **The record**: the strict walk with living ids (an id that lives in the GTF on both sides of a session is kept) from
  the old pin's release to the new pin's, and on to 115; the broad walk (every successor) beside it. The class follows
  `classes.tsv` (kind `record`).
- **The place**: the old model (the removed id's merged exons in the old pin's GTF) against every gene of the new pin's
  GTF on the same sequence and strand, by shared exonic bases; `place_one` from half of the old model's bases.
- **The portal's rule** (`two_file`): a gene of the new pin with the same set of transcript ids (versions removed) or
  the same sequence, start, end and strand, absent from the old pin; `two_file_any` without that condition.
- **The committees**: HGNC (human) and MGI (mouse), their current files: an approved entry that names the removed id as
  its Ensembl gene; an approved entry whose symbol is the id's name at the old pin, with its Ensembl gene; the name
  among withdrawn symbols.
"""
import argparse
import bisect
import collections
import csv
import gzip
import os
import subprocess

from idtrack_reproducibility.experiments.portal import lists as L
from idtrack_reproducibility.experiments.portal import store as P
from idtrack_reproducibility.harness import harness_lib as H

COLUMNS = [
    "migration", "organism", "feature_id", "renamed_to", "old_release", "new_release",
    "name", "biotype", "seqname", "start", "end", "strand", "exon_bases", "last_release", "in_old_gtf", "in_new_gtf",
    "region", "fold", "lineage_unit",
    "record_class", "record_tier", "record_successors", "record_successors_115", "broad_successors", "record_ever",
    "tx_successors", "tx_how", "successor_biotype",
    "place_class", "place_gene", "place_share", "place_genes", "place_gene_name", "place_gene_biotype",
    "symbol_exact",
    "two_file", "two_file_how", "two_file_any", "two_file_any_how",
    "committee", "committee_symbol", "committee_ensembl", "committee_ensembl_in_new_pin", "committee_note",
]
TARGET = 115  # the walk reads the release-115 core database; nothing of a later release is read


def bsd_sum(path):
    out = subprocess.run(["sum", "-r", path], capture_output=True, text=True, check=True).stdout.split()
    return int(out[0]), int(out[1])


def exons(store, organism, release):
    """{gene_id: dict(seq, strand, exons [(s, e)], bases, name, biotype)} of the stored GTF of a release (cached in
    `<derived>`)."""
    from idtrack_reproducibility.families.d.fetch_exons import models
    cache = os.path.join(P.derived_root(), f"exons_{organism}_{release}.tsv.gz")
    if not os.path.exists(cache):
        from idtrack_reproducibility.experiments.portal.fetch import ENSEMBL_GTFS
        name = ENSEMBL_GTFS[(organism, release)]
        base = f"ensembl/release-{release}/gtf/{organism}/"
        path = store.path(store.by_name[base + name]["file"])
        sums = {}
        for line in store.read(base + "CHECKSUMS").decode().splitlines():
            f = line.split()
            if len(f) == 3:
                sums[f[2]] = (int(f[0]), int(f[1]))
        got = bsd_sum(path)
        if got != sums.get(name):
            raise SystemExit(f"{name}: BSD sum {got} differs from the release's CHECKSUMS {sums.get(name)}")
        rows = models(path)
        os.makedirs(os.path.dirname(cache), exist_ok=True)
        with gzip.open(cache + ".tmp", "wt") as fh:
            fh.write("gene_id\tgene_version\tgene_name\tgene_biotype\tseqname\tstrand\tstart\tend\tbases\texons\tplaces\n")
            for r in rows:
                fh.write("\t".join(map(str, r)) + "\n")
        os.replace(cache + ".tmp", cache)
    out = {}
    for r in H.read_tsv(cache):
        ex = [tuple(map(int, x.split("-"))) for x in r["exons"].split(",") if x]
        out[r["gene_id"]] = dict(seq=r["seqname"], strand=r["strand"], exons=ex, bases=int(r["bases"]),
                                 name=r["gene_name"], biotype=r["gene_biotype"])
    return out


class PlaceIndex:
    """The genes of one GTF by sequence and strand, sorted by start, for shared exonic bases."""

    def __init__(self, models):
        self.models = models
        self.by = collections.defaultdict(list)
        for g, m in models.items():
            self.by[(m["seq"], m["strand"])].append((m["exons"][0][0], m["exons"][-1][1], g))
        for k in self.by:
            self.by[k].sort()
        self.starts = {k: [x[0] for x in v] for k, v in self.by.items()}
        self.longest = {k: max(e - s for s, e, _ in v) for k, v in self.by.items()}

    def shared(self, model):
        """{gene: exonic bases shared with `model`} on its sequence and strand."""
        k = (model["seq"], model["strand"])
        if k not in self.by:
            return {}
        s0, e0 = model["exons"][0][0], model["exons"][-1][1]
        lo = bisect.bisect_left(self.starts[k], s0 - self.longest[k] - 1)
        hi = bisect.bisect_right(self.starts[k], e0)
        out = {}
        for s, e, g in self.by[k][lo:hi]:
            if e < s0 or s > e0:
                continue
            n = overlap(model["exons"], self.models[g]["exons"])
            if n:
                out[g] = n
        return out


def overlap(a, b):
    """Bases shared by two sorted lists of disjoint closed intervals."""
    i = j = n = 0
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if s <= e:
            n += e - s + 1
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return n


def place_of(model, index):
    """(class, the one gene or '', its share of the old model, every gene sharing bases 'g:share;...')."""
    if model is None:
        return "place_unknown", "", "", ""
    sh = index.shared(model)
    if not sh:
        return "place_none", "", "", ""
    shares = {g: n / model["bases"] for g, n in sh.items()}
    listed = ";".join(f"{g}:{shares[g]:.3f}" for g in sorted(shares, key=lambda g: -shares[g]))
    half = [g for g, x in shares.items() if x >= 0.5]
    if len(half) == 1:
        return "place_one", half[0], f"{shares[half[0]]:.3f}", listed
    if len(shares) == 1:
        (g,) = shares
        return "place_partial", "", f"{shares[g]:.3f}", listed
    return "place_several", "", "", listed


def tx_sets(organism, release):
    """{gene: frozenset of transcript ids} of a release's GTF (primary region)."""
    out = collections.defaultdict(set)
    for r in H.gtf_tx(organism, release):
        if r["region"] == "primary":
            out[r["gene_id"]].add(r["transcript_id"])
    return {g: frozenset(t) for g, t in out.items()}


def two_file(gid, old_genes, new_genes, old_tx, new_tx, by_tx, by_coord):
    """The portal's rule (issue 572): genes of the new pin with exactly the same transcript ids, or exactly the same
    sequence, start, end and strand; (portal's: those absent from the old pin, any: all of them) as (gene, how)."""
    hits = collections.defaultdict(set)
    t = old_tx.get(gid)
    if t:
        for g in by_tx.get(t, ()):
            hits[g].add("transcripts")
    o = old_genes.get(gid)
    if o:
        for g in by_coord.get((o["seqname"], o["start"], o["end"], o["strand"]), ()):
            hits[g].add("coordinates")
    hits.pop(gid, None)
    out = {}
    for kind, keep in (("portal", lambda g: g not in old_genes), ("any", lambda g: True)):
        gs = sorted(g for g in hits if keep(g))
        out[kind] = (gs[0] if len(gs) == 1 else ("|".join(gs) if gs else ""),
                     "|".join("+".join(sorted(hits[g])) for g in gs))
    return out


class Committees:
    """The nomenclature committees' current files of the data root (HGNC for human, MGI for mouse)."""

    def __init__(self, organism):
        self.organism = organism
        self.by_ensembl, self.by_symbol, self.withdrawn = collections.defaultdict(list), {}, {}
        d = H.truth_dir(organism)
        if organism == "homo_sapiens":
            for r in H.read_tsv(os.path.join(d, "hgnc", "hgnc_complete_set.txt")):
                if r["status"] != "Approved":
                    continue
                e = r.get("ensembl_gene_id") or ""
                self.by_symbol[r["symbol"]] = (r["hgnc_id"], e)
                if e:
                    self.by_ensembl[e].append((r["hgnc_id"], r["symbol"]))
            for r in H.read_tsv(os.path.join(d, "hgnc", "withdrawn.txt")):
                self.withdrawn[r["WITHDRAWN_SYMBOL"]] = f"{r['STATUS']} {r.get('MERGED_INTO_REPORT(S) (i.e HGNC_ID|SYMBOL|STATUS)', '')}".strip()
        elif organism == "mus_musculus":
            ens = collections.defaultdict(set)
            with open(os.path.join(d, "mgi", "MRK_ENSEMBL.rpt")) as fh:
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if len(f) > 5 and f[5]:
                        ens[f[0]].add(f[5])
                        self.by_ensembl[f[5]].append((f[0], f[1]))
            with open(os.path.join(d, "mgi", "MRK_List1.rpt")) as fh:
                for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
                    sym, st = r["Marker Symbol"], r["Status"]
                    if st == "O" and r["Marker Type"] == "Gene":
                        self.by_symbol[sym] = (r["MGI Accession ID"], "|".join(sorted(ens.get(r["MGI Accession ID"], ()))))
                    elif st == "W":
                        self.withdrawn.setdefault(sym, f"withdrawn, now {r.get('Current Marker Symbol (if withdrawn)', '')}")

    def read(self, gid, name, new_genes):
        """(class, symbol, its Ensembl gene(s), whether one is a gene of the new pin, a note)."""
        if gid in self.by_ensembl:
            acc, sym = self.by_ensembl[gid][0]
            return "living_same_id", sym, gid, "0", acc
        if name and name in self.by_symbol:
            acc, e = self.by_symbol[name]
            inpin = any(x in new_genes for x in e.split("|") if x)
            return ("living_other_id" if e else "living_no_ensembl"), name, e, str(int(inpin)), acc
        if name and name in self.withdrawn:
            return "withdrawn", name, "", "", self.withdrawn[name]
        return ("no_record" if name else "no_name"), name or "", "", "", ""


def record_class(gid, walk_new, walk_ever, old_genes, new_genes, place_cls, tx_genes=()):
    """(class, tier): the gene-level record first, then the transcript- and translation-level record, then the place."""
    if gid in new_genes:
        return "same_id_present", "gene"
    succ = sorted(walk_new)
    if len(succ) == 1:
        return ("merged_into_present" if succ[0] in old_genes else "replaced"), "gene"
    if len(succ) > 1:
        return "split", "gene"
    tx = sorted(tx_genes)
    if len(tx) == 1:
        return ("tx_merged_into_present" if tx[0] in old_genes else "tx_replaced"), "transcript_or_translation"
    if len(tx) > 1:
        return "tx_split", "transcript_or_translation"
    if walk_ever:
        return "successor_not_in_pin", "gene"
    return {"place_one": "no_successor_place_one", "place_several": "no_successor_place_several",
            "place_partial": "no_successor_place_partial"}.get(place_cls, "no_successor_place_none"), "none"


FOLD_SALT = "idtrack-fold-2026-11-30:"


def fold_of(unit):
    """`sealed` or `open`: the fold of the development data (EXPERIMENTS.md, the sealed fold)."""
    import hashlib
    return "sealed" if int(hashlib.sha256((FOLD_SALT + unit).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"


class Lineages:
    """Gene ids joined by Ensembl's recorded gene events (every session of the release-115 core database): the
    lineage's unit is its smallest gene id."""

    def __init__(self, events):
        self.parent = {}
        for o, _, n, _, _, _ in events:
            if o and n and o != n:
                self.union(o, n)

    def find(self, x):
        p = self.parent.setdefault(x, x)
        while p != self.parent.setdefault(p, p):
            self.parent[p] = self.parent[self.parent[p]]
            p = self.parent[p]
        self.parent[x] = p
        return p

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            if rb < ra:
                ra, rb = rb, ra
            self.parent[rb] = ra  # the root is the smallest id of the lineage

    def unit(self, x):
        return self.find(x)


class SubGeneRecord:
    """Ensembl's transcript- and translation-level events of the release-115 core database, walked across the
    sessions the gene walk crosses (`Truth.sessions_between`): an id with no event in a session stays; an id with
    events goes to its successors (and stays where the session maps it to itself)."""

    def __init__(self, organism, T):
        self.T = T
        self.succ = {k: collections.defaultdict(lambda: collections.defaultdict(set)) for k in ("transcript", "translation")}
        raw = os.path.join(H.truth_dir(organism), "core")
        name = [f for f in os.listdir(raw) if f.endswith(".stable_id_event.txt.gz") and f"_core_{TARGET}_" in f]
        with gzip.open(os.path.join(raw, name[0]), "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[5] in self.succ and f[0] != "\\N":
                    self.succ[f[5]][int(f[4])][f[0]].add(None if f[2] == "\\N" else f[2])

    def walk(self, kind, ids, a, b):
        fr = set(ids)
        for s in self.T.sessions_between(a, b):
            moves = self.succ[kind].get(s, {})
            nxt = set()
            for x in fr:
                if x in moves:
                    nxt |= moves[x] - {None}
                else:
                    nxt.add(x)
            fr = nxt
        return fr


def tx_tables(organism, release):
    """(transcript -> gene, protein -> gene, gene -> transcripts, gene -> proteins) of a release's GTF (primary)."""
    t2g, p2g = {}, {}
    gt, gp = collections.defaultdict(set), collections.defaultdict(set)
    for r in H.gtf_tx(organism, release):
        if r["region"] != "primary":
            continue
        t2g[r["transcript_id"]] = r["gene_id"]
        gt[r["gene_id"]].add(r["transcript_id"])
        if r.get("protein_id"):
            p2g[r["protein_id"]] = r["gene_id"]
            gp[r["gene_id"]].add(r["protein_id"])
    return t2g, p2g, gt, gp


def build(organism, store=None, rows=None):
    from idtrack_reproducibility.harness.make_queries import Truth
    store = store or P.Store()
    rows = rows if rows is not None else [r for r in L.read_tsv(os.path.join(P.derived_root(), "lists.tsv"))
                                          if r["organism"] == organism]
    T = Truth(organism, TARGET)
    _, events, _ = H.core_tables(organism, TARGET)
    lineages = Lineages(events)
    sub = SubGeneRecord(organism, T)
    com = Committees(organism)
    out = []
    by_mig = collections.defaultdict(list)
    for r in rows:
        by_mig[r["migration"]].append(r)
    for mig, rr in by_mig.items():
        a, b = L.MIGRATIONS[mig]["old_release"], L.MIGRATIONS[mig]["new_release"]
        old_genes = H.gtf_genes(organism, a, "primary")
        new_genes = H.gtf_genes(organism, b, "primary")
        all_old = H.gtf_genes(organism, a)  # every region: a removed id on a patch is a row of its own
        old_models, new_models = exons(store, organism, a), exons(store, organism, b)
        index = PlaceIndex({g: m for g, m in new_models.items() if g in new_genes})
        old_tx, new_tx = tx_sets(organism, a), tx_sets(organism, b)
        _, _, old_gt, old_gp = tx_tables(organism, a)
        new_t2g, new_p2g, _, _ = tx_tables(organism, b)
        by_tx = collections.defaultdict(list)
        for g, t in new_tx.items():
            if g in new_genes:
                by_tx[t].append(g)
        by_coord = collections.defaultdict(list)
        for g, x in new_genes.items():
            by_coord[(x["seqname"], x["start"], x["end"], x["strand"])].append(g)
        by_name = collections.defaultdict(list)
        for g, x in new_genes.items():
            if x["gene_name"]:
                by_name[x["gene_name"]].append(g)
        between = [r_ for r_ in T.rels if a < r_ <= TARGET]
        for r in rr:
            gid = r["feature_id"]
            g = old_genes.get(gid) or {}
            m = old_models.get(gid)
            last = max(T.present.get(gid, {0}))
            strict = T.walk_series(gid, a, between, strict=True, living=True)
            broad = T.walk_series(gid, a, [b], strict=False, living=True)
            ever = set().union(*(strict[t] for t in between)) - {gid} if between else set()
            # the transcript- and translation-level record: the removed gene's own transcripts and proteins
            txg, how = set(), set()
            for kind, ids, to_gene in (("transcript", old_gt.get(gid, ()), new_t2g),
                                       ("translation", old_gp.get(gid, ()), new_p2g)):
                for x in sub.walk(kind, ids, a, b):
                    y = to_gene.get(x)
                    if y and y != gid and y in new_genes:
                        txg.add(y)
                        how.add(kind)
            pc, pg, ps, pl = place_of(m, index)
            walk_new = strict.get(b, set()) - {gid} if gid not in new_genes else {gid}
            rc, tier = record_class(gid, walk_new, ever, old_genes, new_genes, pc, txg)
            tf = two_file(gid, old_genes, new_genes, old_tx, new_tx, by_tx, by_coord)
            cc = com.read(gid, g.get("gene_name", ""), new_genes)
            succ = sorted(walk_new) if tier == "gene" and walk_new else sorted(txg)
            unit = lineages.unit(gid)
            region = "primary" if gid in old_genes else (all_old.get(gid, {}).get("region") or "absent")
            nm = g.get("gene_name", "")
            sym = sorted(x for x in by_name.get(nm, ()) if x != gid) if nm else []
            out.append(dict(
                migration=mig, organism=organism, feature_id=gid, renamed_to=r["renamed_to"], old_release=a,
                new_release=b, name=nm, biotype=g.get("gene_biotype", ""),
                seqname=g.get("seqname", ""), start=g.get("start", ""), end=g.get("end", ""),
                strand=g.get("strand", ""), exon_bases=m["bases"] if m else "", last_release=last,
                in_old_gtf=int(gid in old_genes), in_new_gtf=int(gid in new_genes),
                region=region, fold=fold_of(unit), lineage_unit=unit, record_class=rc, record_tier=tier,
                record_successors="|".join(sorted(walk_new - {gid})),
                record_successors_115="|".join(sorted(strict.get(TARGET, set()))),
                broad_successors="|".join(sorted(broad.get(b, set()) - {gid})),
                record_ever="|".join(sorted(ever)),
                tx_successors="|".join(sorted(txg)), tx_how="+".join(sorted(how)),
                successor_biotype="|".join(new_genes[x]["gene_biotype"] for x in succ if x in new_genes),
                place_class=pc, place_gene=pg, place_share=ps, place_genes=pl,
                place_gene_name=new_genes.get(pg, {}).get("gene_name", "") if pg else "",
                place_gene_biotype=new_genes.get(pg, {}).get("gene_biotype", "") if pg else "",
                symbol_exact=sym[0] if len(sym) == 1 else "|".join(sym),
                two_file=tf["portal"][0], two_file_how=tf["portal"][1], two_file_any=tf["any"][0],
                two_file_any_how=tf["any"][1],
                committee=cc[0], committee_symbol=cc[1], committee_ensembl=cc[2], committee_ensembl_in_new_pin=cc[3],
                committee_note=cc[4]))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--organisms", default=",".join(L.ORGANISMS))
    a = ap.parse_args(argv)
    for o in a.organisms.split(","):
        rows = build(o)
        L.write_tsv(os.path.join(P.derived_root(), f"truth_{o}.tsv"), rows, COLUMNS)
        print(o, len(rows), collections.Counter((r["migration"], r["record_class"]) for r in rows), flush=True)


if __name__ == "__main__":
    main()
