"""One organism's gene sets of every release and Ensembl's record of their changes, as experiments `record` and `joins`
read them (docs/experiments/record.md, "The tables read"). Imports nothing of `idtrack`.

The gene sets are the GTF tables of the truth store (`truth/<organism>/gtf/genes_<release>.tsv.gz`); the record is the
stable-id history of one core database (`stable_id_event`, `mapping_session` of release `target`, 115 by default),
walked by the harness's reading (`harness.make_queries.Truth`): sessions placed where their effect appears, the strict
walk, an id that lives on is kept (`id_lives_on`), an id brought back is kept (`resurrection`), no step between the
mitochondrial genome and a nuclear sequence (`no_mito_nuclear_step`). Places across assemblies go through Ensembl's
chain files (`harness.assembly_map`).

Everything fixed in advance that a count depends on is a constant of this module: the classes of names (`name_class`),
the groups of biotypes (`biotype_group`), the vendor filter (`VENDOR_KEEP`), the tax ids for NCBI's tables.
"""
import bisect
import collections
import datetime
import gzip
import os
import re

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.harness import assembly_map as AM
from idtrack_reproducibility.harness import harness_lib as H
from idtrack_reproducibility.harness import make_queries as MQ

TARGET = 115
ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis")
TAX_ID = {"homo_sapiens": "9606", "mus_musculus": "10090", "sus_scrofa": "9823", "macaca_mulatta": "9544",
          "macaca_fascicularis": "9541"}
# The nomenclature committee whose symbols Ensembl files a gene's name under (core_display's db_name).
COMMITTEE_DBS = {"HGNC", "MGI", "VGNC", "HGNC_curated_gene", "HGNC_automatic_gene", "MGI_curated_gene",
                 "MGI_automatic_gene"}

# ---------- names ----------
# A name is `unnamed` (empty, the gene's own id, or any string of Ensembl's stable-id form), a `placeholder` (a name
# that only stands for a clone, an accession or a serial number: the patterns below, which a list alone can be read
# with), else `named`. A bare UniProt accession is not among them: its form matches 77 of HGNC's approved and previous
# symbols (H2AC11, O3FAR1); Ensembl displayed UniProt names as entry names (Q8N507_HUMAN). The patterns, in order:
PLACEHOLDER_PATTERNS = (
    ("accession", re.compile(r"^[A-Z]{1,2}\d{5,8}(\.\d+)+(-\d+)?$")),  # a GenBank accession with its version: AC012345.1,
    # AC016722.4.1 (a further serial), AB019438.1-6
    ("clone", re.compile(r"^[A-Za-z0-9]+-[A-Za-z0-9]+(\.\d+)+$")),  # a clone and a serial: RP11-34P13.7, CTB-51A17.1.1
    ("refseq", re.compile(r"^[NXYAW][MRPC]_\d+(\.\d+)?$")),         # a RefSeq accession: NP_071745.1
    ("uniprot_entry_name", re.compile(r"^[A-Z0-9]{1,11}_(HUMAN|MOUSE|PIG|MACMU|MACFA)$")),  # Q8N507_HUMAN
    ("authority_accession", re.compile(r"^[A-Z]+:\d+$")),           # a committee's accession: MGI:1914127, HGNC:7481
    ("ncbi_loc", re.compile(r"^LOC\d+$")),                         # NCBI's interim name of a gene id: LOC100287102
    ("gene_model", re.compile(r"^Gm\d+$")),                        # MGI's name for a gene model: Gm12345
    ("riken", re.compile(r"^[0-9A-Z]+Rik\d*$")),                   # a RIKEN cDNA clone: 1700001C19Rik
)
STABLE_ID = re.compile(rf"^{H.STABLE_ID_FORM}(\.\d+)?$")


def name_class(name, gene_id=""):
    """`unnamed`, `placeholder` or `named` (module docstring)."""
    if not name or name == gene_id or STABLE_ID.match(name):
        return "unnamed"
    for _, pat in PLACEHOLDER_PATTERNS:
        if pat.match(name):
            return "placeholder"
    return "named"


# ---------- biotypes ----------
LNC = frozenset({"lncRNA", "lincRNA", "antisense", "antisense_RNA", "sense_intronic", "sense_overlapping",
                 "3prime_overlapping_ncRNA", "3prime_overlapping_ncrna", "bidirectional_promoter_lncRNA",
                 "macro_lncRNA", "non_coding", "known_ncrna"})
SMALL = frozenset({"miRNA", "snRNA", "snoRNA", "misc_RNA", "rRNA", "scaRNA", "scRNA", "sRNA", "ribozyme", "vault_RNA",
                   "vaultRNA", "Y_RNA", "Mt_tRNA", "Mt_rRNA", "tRNA", "piRNA", "siRNA"})


def biotype_group(b):
    """protein_coding, lncRNA, pseudogene, small_RNA, IG_TR, other."""
    if b == "protein_coding":
        return "protein_coding"
    if b.startswith(("IG_", "TR_")) and "pseudogene" not in b:
        return "IG_TR"
    if "pseudogene" in b:
        return "pseudogene"
    if b in LNC:
        return "lncRNA"
    if b in SMALL:
        return "small_RNA"
    return "other"


# The biotypes a gene list made with the single-cell vendor's reference tool keeps (Cell Ranger's `mkgtf` filter as
# its reference builds list it: protein-coding, the long non-coding biotypes of each era, IG and TR genes and the
# pseudogenes of those segments). The 2024 builds also drop readthrough genes by a transcript tag the gene tables do
# not carry; that part of the filter is not applied here (docs/experiments/joins.md, "The vendor filter").
VENDOR_KEEP = frozenset({"protein_coding", "lncRNA", "lincRNA", "antisense", "antisense_RNA", "sense_intronic",
                         "sense_overlapping", "3prime_overlapping_ncRNA", "3prime_overlapping_ncrna",
                         "bidirectional_promoter_lncRNA", "macro_lncRNA", "IG_C_gene", "IG_D_gene", "IG_J_gene",
                         "IG_LV_gene", "IG_V_gene", "IG_V_pseudogene", "IG_J_pseudogene", "IG_C_pseudogene",
                         "TR_C_gene", "TR_D_gene", "TR_J_gene", "TR_V_gene", "TR_V_pseudogene", "TR_J_pseudogene"})


def out_dir(experiment, *parts):
    """Where an experiment writes: `<data root>/experiments/<experiment>/...` (made when missing)."""
    p = os.path.join(CFG.get().root, "experiments", experiment, *parts)
    os.makedirs(p, exist_ok=True)
    return p


def release_dates(org, sessions=None):
    """{release: (date, source)}: the month of Ensembl's archive index (its first day), else the date of the human GTF
    file plus one month (both in the data root: families/d/inputs), else the day the 115 dump's mapping session into
    that release was created (`mapping_session.created`; the mapping is made before the release, so this date is
    early by weeks)."""
    out = {}
    d = os.path.join(CFG.get().families, "d", "inputs")
    p1, p2 = os.path.join(d, "ensembl_releases.tsv"), os.path.join(d, "ensembl_gtf_dates.tsv")
    if os.path.exists(p1):
        for line in open(p1).read().splitlines()[1:]:
            r, m = line.split("\t")
            out[int(r)] = (datetime.date.fromisoformat(m + "-01"), "archive index")
    if os.path.exists(p2):
        for line in open(p2).read().splitlines()[1:]:
            r, dd = line.split("\t")
            if dd and int(r) not in out:
                out[int(r)] = (datetime.date.fromisoformat(dd) + datetime.timedelta(days=31), "GTF file date + 1 month")
    made = {}
    for s in (sessions or {}).values():
        r = H.rel_int(s["new_release"])
        if r > 0 and r not in out and s["created"][:4].isdigit():
            day = datetime.date.fromisoformat(s["created"][:10])
            made[r] = min(made.get(r, day), day)
    for r, day in made.items():
        out[r] = (day, "mapping_session.created")
    return out


class Places:
    """The genes of one release on one assembly, indexed by sequence and strand for overlap queries."""

    def __init__(self, genes):
        by = collections.defaultdict(list)
        for gid, g in genes.items():
            by[(g["seqname"], g["strand"])].append((int(g["start"]), int(g["end"]), gid))
        self.idx = {}
        for k, v in by.items():
            v.sort()
            self.idx[k] = ([x[0] for x in v], v, max(x[1] - x[0] for x in v))

    def overlapping(self, seqname, start, end, strand):
        k = (seqname, strand)
        if k not in self.idx:
            return []
        starts, rows, longest = self.idx[k]
        i = bisect.bisect_right(starts, end)
        out = []
        while i > 0:
            i -= 1
            s, e, gid = rows[i]
            if s < start - longest:
                break
            if e >= start:
                out.append(gid)
        return out


class History:
    """Gene sets of every release up to `target` and the walk of Ensembl's record (module docstring)."""

    def __init__(self, org, target=TARGET):
        self.org, self.T = org, target
        self.tr = MQ.Truth(org, target, mito_cut=True)
        self.rels = self.tr.rels
        self.genes = self.tr.genes
        self.assembly = self.tr.assembly
        # The primary assembly: the genes of the GTF's main file, without those on a sequence that Ensembl's assembly
        # exceptions of the release name as a haplotype or patch (the main GTFs of human 76 to 81 hold such genes).
        self.primary = {r: {x for x, g in self.genes[r].items() if g["region"] == "primary"
                            and g["seqname"] not in self.exceptions(r)["types"]} for r in self.rels}
        self.dates = release_dates(org, self.tr.sessions)
        self._mapper = None
        self._places = {}
        self._mito = None

    # ----- one gene -----
    def row(self, gid, r):
        return self.genes[r].get(gid)

    def name(self, gid, r):
        g = self.genes[r].get(gid)
        n = g["gene_name"] if g else ""
        return "" if name_class(n, gid) == "unnamed" else n

    def walk(self, gid, a, targets):
        """{target: ids of the target's GTF that Ensembl's record carries gid (a gene of release a) to}."""
        tt = [t for t in targets if t != a]
        if self._mito is None:
            self._mito = self.tr.mito_steps()
        if gid not in self._mito and all(t > a for t in tt) and all(t in self.tr.present.get(gid, ()) for t in self.rels if a <= t <= max(tt or [a])):
            return {t: {gid} for t in targets}  # present at every release between: the strict walk keeps it (id_lives_on)
        return self.tr.walk_series(gid, a, list(targets), strict=True, living=True, resurrect=True)

    def returned(self, gid, a, b):
        """The id is in the GTFs of a and b and missing from one between (Ensembl brought it back)."""
        pr = self.tr.present.get(gid, set())
        return any(r not in pr for r in self.rels if a < r < b)

    def display_db(self, r):
        """{gene id: the database Ensembl files the gene's displayed name under at release r} (core_display; {} where
        the truth store has no extract of r)."""
        if not hasattr(self, "_display"):
            self._display = {}
        if r not in self._display:
            p = os.path.join(H.truth_dir(self.org), "core_display", f"{r}.tsv.gz")
            out = {}
            if os.path.exists(p):
                for row in H.read_tsv(p):
                    out[row["gene_id"].split(".")[0]] = row["db_name"]
            self._display[r] = out
        return self._display[r]

    # ----- lineages and the fold -----
    def lineages(self):
        if not hasattr(self, "_lineages"):
            _, ev, _ = H.core_tables(self.org, self.T)
            self._lineages = Lineages(ev)
        return self._lineages

    def fold(self, gid):
        """`open` or `sealed` (fold_of) by the smallest id of gid's lineage of recorded links."""
        return fold_of(self.lineages().find(gid))

    # ----- regions -----
    def region_class(self, gid, r):
        """REGIONS: the region of gene gid at release r, by the GTF's region and Ensembl's assembly exceptions of r
        (`truth/<organism>/exceptions/<r>.tsv`): a primary gene inside a pseudoautosomal segment is `par_x` or `par_y`
        by its chromosome; a gene of another sequence takes the type of that sequence's exception (`hap`,
        `patch_fix`, `patch_novel`), else `nonprimary_other`."""
        g = self.genes[r][gid]
        ex = self.exceptions(r)
        if g["region"] == "primary" and g["seqname"] not in ex["types"]:
            for seq, a, b in ex["par"]:
                if g["seqname"] == seq and int(g["start"]) <= b and int(g["end"]) >= a:
                    return "par_y" if seq == "Y" else "par_x"
            return "primary"
        return ex["types"].get(g["seqname"], "nonprimary_other")

    def exceptions(self, r):
        if not hasattr(self, "_ex"):
            self._ex = {}
        if r not in self._ex:
            p = os.path.join(H.truth_dir(self.org), "exceptions", f"{r}.tsv")
            par, types = [], {}
            if os.path.exists(p):
                for row in H.read_tsv(p):
                    t = row["type"]
                    if t == "PAR":
                        par.append((row["seqname"], int(row["start"]), int(row["end"])))
                        par.append((row["ref_seqname"], int(row["ref_start"]), int(row["ref_end"])))
                    else:
                        types[row["seqname"]] = {"HAP": "hap", "PATCH_FIX": "patch_fix",
                                                 "PATCH_NOVEL": "patch_novel"}.get(t, "nonprimary_other")
            self._ex[r] = dict(par=par, types=types)
        return self._ex[r]

    def tier2(self):
        if not hasattr(self, "_tier2"):
            self._tier2 = TierTwo(self)
        return self._tier2

    # ----- places -----
    def places(self, r):
        if r not in self._places:
            self._places[r] = Places({x: self.genes[r][x] for x in self.primary[r]})
        return self._places[r]

    def mapper(self):
        if self._mapper is None:
            self._mapper = AM.Mapper(self.org)
        return self._mapper

    def genes_at_place(self, gid, a, b):
        """(verdict, genes): the primary genes of release b at the place gene gid had at release a, on its strand.
        verdict: `gene_there`, `no_gene_there`, or `undecided` (no chain between the two assemblies, or the place is
        not mapped through it)."""
        g = self.genes[a].get(gid)
        if g is None or gid not in self.primary[a]:
            return "undecided", []  # a copy on a patch or haplotype is not projected here
        pa, pb = self.assembly.get(a, ""), self.assembly.get(b, "")
        place = dict(assembly=pa, seqname=g["seqname"], start=int(g["start"]), end=int(g["end"]), strand=g["strand"])
        if pa != pb:
            m = self.mapper().map(place, pb) if pa and pb else dict(unmapped="no assembly")
            if "unmapped" in m:
                return "undecided", []
            place = m
        hits = self.places(b).overlapping(place["seqname"], int(place["start"]), int(place["end"]), place["strand"])
        return ("gene_there" if hits else "no_gene_there"), sorted(hits)


# ---------- how studied a gene is ----------

def read_pubs(tax_id, path=None):
    """{NCBI GeneID: number of distinct PubMed ids} of one taxon from NCBI's gene2pubmed (the pilot store's copy)."""
    path = path or os.path.join(out_dir("record", "raw"), "gene2pubmed.gz")
    cache = os.path.join(CFG.get().cache, "record", f"pubs_{tax_id}_{os.path.getsize(path)}.tsv")
    if os.path.exists(cache):  # the counts of one taxon from this copy of the file (its size names the copy)
        with open(cache) as fh:
            return collections.Counter({g: int(k) for g, k in (line.rstrip("\n").split("\t") for line in fh)})
    n = collections.Counter()
    with gzip.open(path, "rt") as fh:
        fh.readline()
        for line in fh:
            if not line.startswith(tax_id + "\t"):
                continue
            t, g, _ = line.rstrip("\n").split("\t")
            if t == tax_id:
                n[g] += 1
    os.makedirs(os.path.dirname(cache), exist_ok=True)
    with open(cache + ".tmp", "w") as fo:
        fo.write("".join(f"{g}\t{k}\n" for g, k in n.items()))
    os.replace(cache + ".tmp", cache)
    return n


def entrez_links(org, rel):
    """{gene id (no version): {NCBI GeneID}} of Ensembl's EntrezGene cross-references of genes at release rel
    (`truth/<organism>/core_xref/<rel>.tsv.gz`); {} where the extract has none."""
    p = os.path.join(H.truth_dir(org), "core_xref", f"{rel}.tsv.gz")
    out = collections.defaultdict(set)
    if not os.path.exists(p):
        return out
    with gzip.open(p, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        i_t, i_g, i_db, i_acc = head.index("object_type"), head.index("gene_id"), head.index("db_name"), head.index("acc")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[i_t] == "Gene" and f[i_db] == "EntrezGene":
                out[f[i_g].split(".")[0]].add(f[i_acc])
    return out


STUDIED_STRATA = ("all", "top1000", "top5000", "pubs_gt100")


class Studied:
    """How studied a gene is: the publications NCBI's gene2pubmed links to the NCBI genes that Ensembl links to it.

    A gene of release R is read through its continuation at the target release (the gene itself, or its recorded
    successors there: Ensembl's EntrezGene cross-references of the target release); a gene with no continuation through
    the cross-references of the last release it is in (from the first release whose extract holds EntrezGene links;
    none before). Its count is the largest of its NCBI genes'; its rank that NCBI gene's rank among the taxon's genes
    by publications (1 = the most published)."""

    def __init__(self, hist, pubs=None):
        self.h = hist
        self.pubs = pubs if pubs is not None else read_pubs(TAX_ID[hist.org])
        order = sorted(self.pubs.items(), key=lambda kv: (-kv[1], int(kv[0]) if kv[0].isdigit() else 0))
        self.rank = {g: i + 1 for i, (g, _) in enumerate(order)}
        self._links = {}

    def links(self, rel):
        if rel not in self._links:
            self._links[rel] = entrez_links(self.h.org, rel)
        return self._links[rel]

    def ncbi_of(self, gid, rel, continuation):
        """The NCBI genes of gene gid of release rel, given its continuation at the target ({ids})."""
        T = self.h.T
        out = set()
        for c in continuation:
            out |= self.links(T).get(c, set())
        if not out and not continuation:
            last = max(r for r in self.h.tr.present.get(gid, {rel}) if r <= T)
            out = set(self.links(last).get(gid, set()))
        return out

    def of(self, gid, rel, continuation):
        """(publications, rank or None, linked: whether any NCBI gene is linked)."""
        ids = self.ncbi_of(gid, rel, continuation)
        if not ids:
            return 0, None, False
        best = max(ids, key=lambda g: (self.pubs.get(g, 0), -int(g) if g.isdigit() else 0))
        return self.pubs.get(best, 0), self.rank.get(best), True


def studied_strata(pubs, rank):
    """The strata a gene falls in (STUDIED_STRATA)."""
    out = ["all"]
    if rank is not None and rank <= 1000:
        out.append("top1000")
    if rank is not None and rank <= 5000:
        out.append("top5000")
    if pubs > 100:
        out.append("pubs_gt100")
    return out


REGIONS = ("primary", "par_x", "par_y", "hap", "patch_fix", "patch_novel", "nonprimary_other")


# ---------- lineages and the sealed fold ----------
FOLD_SALT = "idtrack-fold-2026-11-30:"


def fold_of(unit):
    """`sealed` when the first 8 hex digits of sha256(salt + unit) are odd, else `open` (the pilots' rule)."""
    import hashlib
    return "sealed" if int(hashlib.sha256((FOLD_SALT + unit).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"


class Lineages:
    """Union-find over the gene ids that recorded links (gene events between two different ids) join; the root of a
    lineage is its smallest id."""

    def __init__(self, ev):
        self.p = {}
        for o, ov, n, nv, s, sc in ev:
            if o and n and o != n:
                self.union(o, n)

    def find(self, x):
        p = self.p
        if x not in p:
            return x
        root = x
        while p[root] != root:
            root = p[root]
        while p[x] != root:
            p[x], x = root, p[x]
        return root

    def union(self, a, b):
        self.p.setdefault(a, a)
        self.p.setdefault(b, b)
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[max(ra, rb)] = min(ra, rb)


# ---------- the second tier of the record: transcripts and translations ----------

class TierTwo:
    """Ensembl's transcript-level and translation-level history (the `transcript` and `translation` rows of the same
    dump's stable_id_event), walked as the gene-level record is (sessions where their effect appears, strict, an id
    that the transcript tables list on both sides of a session is kept), from a gene's transcripts and translations
    at one release to the genes whose transcripts or translations they are at another
    (`truth/<organism>/gtf/tx_<release>.tsv.gz`)."""

    def __init__(self, hist):
        self.h = hist
        tr = hist.tr
        self.bit = {r: i for i, r in enumerate(hist.rels)}
        self.present = collections.defaultdict(int)  # id -> bitmask of releases whose tx table lists it
        self.runs = collections.defaultdict(list)    # id -> [(release, gene)] where its gene changes
        for r in hist.rels:
            for row in self._rows(r):
                g = row["gene_id"]
                for x in (row["transcript_id"], row.get("protein_id", "")):
                    if not x:
                        continue
                    self.present[x] |= 1 << self.bit[r]
                    rr = self.runs[x]
                    if not rr or rr[-1][1] != g:
                        rr.append((r, g))
        raw = os.path.join(H.truth_dir(hist.org), "core")
        core = [f for f in os.listdir(raw) if f.endswith(".stable_id_event.txt.gz") and f"_core_{hist.T}_" in f][0]
        self.succ = collections.defaultdict(lambda: collections.defaultdict(set))
        self.events = collections.Counter()
        with gzip.open(os.path.join(raw, core), "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[5] not in ("transcript", "translation"):
                    continue
                self.events[f[5]] += 1
                o = None if f[0] == "\\N" else f[0]
                n = None if f[2] == "\\N" else f[2]
                if o:
                    self.succ[int(f[4])][o].add(n)
        self._members = {}

    def _rows(self, r):
        p = os.path.join(H.truth_dir(self.h.org), "gtf", f"tx_{r}.tsv.gz")
        return H.read_tsv(p) if os.path.exists(p) else []

    def members(self, r):
        """{gene: [transcript and translation ids]} at release r (the last two releases asked are kept)."""
        if r not in self._members:
            if len(self._members) >= 2:
                self._members.pop(next(iter(self._members)))
            out = collections.defaultdict(list)
            for row in self._rows(r):
                out[row["gene_id"]].append(row["transcript_id"])
                if row.get("protein_id"):
                    out[row["gene_id"]].append(row["protein_id"])
            self._members[r] = out
        return self._members[r]

    def lives(self, x, s):
        b0, a0 = self.h.tr.sides(s)
        m = self.present.get(x, 0)
        return b0 is not None and a0 is not None and bool(m >> self.bit[b0] & 1) and bool(m >> self.bit[a0] & 1)

    def gene_at(self, x, r):
        if not (self.present.get(x, 0) >> self.bit[r] & 1):
            return None
        g = None
        for rr, gg in self.runs[x]:
            if rr <= r:
                g = gg
        return g

    def successors(self, gid, a, targets):
        """{target: genes of the target whose transcripts or translations the record carries gid's (at a) to}."""
        tr = self.h.tr
        fr = set(self.members(a).get(gid, ()))
        out = {}
        tt = sorted(t for t in targets if t > a)
        if not fr or not tt:
            return {t: set() for t in targets}
        ss = tr.sessions_between(a, tt[-1])
        i = 0
        for t in tt:
            while i < len(ss) and tr.eff[ss[i]] <= t:
                s = ss[i]
                moves = self.succ.get(s, {})
                nxt = set()
                for x in fr:
                    if x not in moves:
                        nxt.add(x)
                        continue
                    others = moves[x] - {None}
                    if x in others or self.lives(x, s):
                        nxt.add(x)
                    else:
                        nxt |= others
                fr = nxt
                i += 1
            out[t] = {g for g in (self.gene_at(x, t) for x in fr) if g}
        return out
