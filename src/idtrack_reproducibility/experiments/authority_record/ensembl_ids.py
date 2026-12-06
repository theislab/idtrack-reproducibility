"""Truth table (c): every Ensembl gene id that carried a committee's symbol at some release, the committee id it
carried, and where that committee id sits today. Nothing here reads IDTrack.

Usage: python -m idtrack_reproducibility.experiments.authority_record.ensembl_ids --organism <o>
       (writes `tables/ensembl_ids_<organism>.tsv.gz`)

**Population.** Every gene id of Ensembl's GTF of any release from the first to the target (`truth/<o>/gtf`; a later
release is not read) that one of two readings names (below). The counts of the experiment take the ids whose place at
their last release is on the reference assembly (`reference_at_last`, `NonReference`: not on a sequence that Ensembl's
assembly exceptions of that release name a haplotype or a patch; the GTF's own `region` marks patches only from release
82); an id last seen on a haplotype or a patch is kept with its place.

**Two readings**, each in columns of its own (`d_*`, `a_*`): `d`, the committee's own dated files (`dated.py`: an HGNC
record whose archived file names the gene id as its Ensembl gene; the record of the latest such file); `a`, Ensembl's
attachment: the committee accession of the gene's display cross-reference (`core_display/<R>.tsv.gz`, Ensembl's
`gene.display_xref_id`, `display_db`) at the last release where it had one. For each: the committee identifier and
symbol, its status today (approved, withdrawn, merged), the committee's gene today (HGNC's `ensembl_gene_id`, MGI's
`MRK_ENSEMBL.rpt`) and whether the target lists it, its biotype at the target, the genes of the target that Ensembl
displays that identifier on, coexistence, place (`Place`: the committee's gene against the retired id's place:
`overlaps`, `elsewhere`, `unmapped`) and the class. `fold`: the half of the committee identifier (`d`, else `a`).

**Ensembl's record**, in two tiers (`record_tier`): `record_walk`, every id of the target the gene-level history
reaches (walked as the harness walks it: every successor, an id present on both sides of a session kept;
`make_queries.Truth.walk_fwd(strict=False, living=True)`; `record_one_step`: the ids of the first session after the
last release); where it reaches none, `record_tx_genes`, the genes of the target that the gene's transcripts and
translations reach by Ensembl's transcript and translation events (`tiers.TxRecord`). `place_record`: the place verdict
of each.

**Coexisting duplicates** (decided before any count): the committee's gene `G` coexisted with the retired id `X` when
`G` is listed by the GTF of `X`'s last release; `coexist_named` adds that Ensembl displayed the same committee id on
`G` at that release (two Ensembl genes for one committee gene at the same release, one of them then retired). A
retired id whose committee gene coexisted with it is a removed duplicate: "no successor" is then right, and the gene
lives on under the other id.

**Classes of a retired id** (`cls`, fixed in advance): `committee_withdrawn`, `committee_merged` (the committee
withdrew the record or merged it into another), `committee_absent` (the committee's current file does not hold the
id: MGI writes no accession of a withdrawn marker), `committee_no_ensembl` (approved, the committee names no Ensembl
gene), `committee_dead_id` (the committee names an id that the target does not list), and, where the committee names a
gene alive at the target: `agree` (the walk reaches it), `ensembl_silent` (the walk reaches no gene of the target),
`disagree` (the walk reaches genes of the target, not the committee's). A record the committee merged into one other
record takes that record's gene (its status stays `merged`); `committee_merged` is a merge into several records or into
one without a gene. `coexisting` splits the last two. Ids alive at the target are `alive_same` (the committee names the
id itself), `alive_other` (another gene alive at the target), or one of the committee classes above: the instrument's
control.
"""
import argparse
import collections
import gzip
import os
import re
import sys
import time

from idtrack_reproducibility.experiments.authority_record import committees as K
from idtrack_reproducibility.experiments.authority_record import dated as DT
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.authority_record.tiers import TxRecord
from idtrack_reproducibility.experiments.authority_record import store as S
from idtrack_reproducibility.families import common as C
from idtrack_reproducibility.harness import harness_lib as H
from idtrack_reproducibility.target import TARGET

T = TARGET  # the target release (target.py)
COMMITTEE = {"homo_sapiens": "HGNC", "mus_musculus": "MGI"}
DISPLAY_DB = re.compile(r"^(HGNC|MGI|VGNC)(?:_curated_gene|_automatic_gene)?$")
BASE_COLUMNS = ["gene_id", "fold", "first_release", "last_release", "region_at_last", "reference_at_last",
                "biotype_at_last", "retired", "assembly_at_last", "across_assembly", "committee", "record_one_step",
                "record_one_step_session", "record_walk", "record_tx_genes", "record_tx_products", "record_tier",
                "place_record"]
READING_COLUMNS = ["id", "label", "first", "last", "source", "n_ids", "status", "symbol", "merged_into", "gene",
                   "gene_alive", "gene_first", "gene_biotype_target", "ensembl_target_genes", "coexist",
                   "coexist_named", "place", "cls"]
COLUMNS = BASE_COLUMNS + [f"{p}_{c}" for p in ("d", "a") for c in READING_COLUMNS]


def committee_files(org):
    """The committee's current files of the truth store (relative paths) for `store.record_inputs`."""
    if org == "homo_sapiens":
        return ["hgnc/hgnc_complete_set.txt", "hgnc/withdrawn.txt"]
    if org == "mus_musculus":
        return ["mgi/MRK_List2.rpt", "mgi/MRK_List1.rpt", "mgi/MRK_ENSEMBL.rpt"]
    raise SystemExit(f"{org}: no committee table for this organism")


class Committee:
    """The committee's current reading of one organism: `status(cid, label)` and `gene(cid)`."""

    def __init__(self, org):
        self.org = org
        f = [S.truth_file(org, p) for p in committee_files(org)]
        if org == "homo_sapiens":
            self.cur, self.wd = K.hgnc_set(f[0]), K.hgnc_withdrawn(f[1])
        else:
            self.cur, self.wd, self.ens = K.mgi_markers(f[0]), K.mgi_withdrawn(f[1]), K.mgi_ensembl(f[2])

    def norm(self, acc):
        return K.hgnc_norm(acc) if self.org == "homo_sapiens" else (acc if acc and acc.startswith("MGI:") else None)

    def status(self, cid, label):
        """(status, current symbol, merged into "id|symbol;...", committee gene or "")."""
        if self.org == "homo_sapiens":
            if cid in self.cur:
                r = self.cur[cid]
                return "approved", r["symbol"], "", r.get("ensembl_gene_id", "")
            if cid in self.wd:
                w = self.wd[cid]
                into = ";".join(f"{i}|{s}" for i, s, _ in w["merged_into"])
                genes = {self.cur[i].get("ensembl_gene_id", "") for i, _, _ in w["merged_into"] if i in self.cur} - {""}
                return ("merged" if w["status"].startswith("Merged") else "withdrawn"), w["symbol"], into, \
                    (genes.pop() if len(genes) == 1 else "")
            return "absent", "", "", ""
        if cid in self.cur:
            return "approved", self.cur[cid]["symbol"], "", self.ens.get(cid, "")
        into = self.wd.get(label, [])
        if into:
            genes = {self.ens.get(i, "") for i, _ in into} - {""}
            return "merged", label, ";".join(f"{i}|{s}" for i, s in into), (genes.pop() if len(genes) == 1 else "")
        return "absent", "", "", ""


def display_db(name):
    """The committee a display's database is of: Ensembl files a committee's symbol under the committee's name, and
    from release 49 to 61 under `<committee>_curated_gene` or `<committee>_automatic_gene` (the accession is the
    committee's in all three)."""
    m = DISPLAY_DB.match(name)
    return m.group(1) if m else None


def display_series(org, rels, db):
    """{gene id: [(release, committee accession, label)]} of the genes whose display is of `db` at a release."""
    out = collections.defaultdict(list)
    for R in rels:
        p = os.path.join(H.truth_dir(org), "core_display", f"{R}.tsv.gz")
        if not os.path.exists(p):
            continue
        with gzip.open(p, "rt") as fh:
            next(fh)
            for line in fh:
                c = line.rstrip("\n").split("\t")
                if len(c) >= 5 and display_db(c[1]) == db:
                    out[C.base_id(c[0])].append((R, c[3], c[4]))
    return out


def classify(retired, st, cgene, alive, walk, coexist):
    """The class of one row (module docstring, "Classes")."""
    if st == "withdrawn":
        return "committee_withdrawn"
    if st == "merged" and not cgene:
        return "committee_merged"
    if st == "absent":
        return "committee_absent"
    if not cgene:
        return "committee_no_ensembl"
    if not alive:
        return "committee_dead_id"
    if not retired:
        return "alive_same" if cgene in walk else "alive_other"
    if cgene in walk:
        return "agree"
    if not walk:
        return "ensembl_silent"
    return "disagree"


class NonReference:
    """The sequences of a release that are not the reference assembly: those Ensembl's assembly exceptions
    (`exceptions/<R>.tsv`, the core database's `assembly_exception`) name an alternative haplotype (`HAP`) or a patch
    (`PATCH_FIX`, `PATCH_NOVEL`); a pseudo-autosomal region (`PAR`) is the reference chromosome Y."""

    KINDS = ("HAP", "PATCH_FIX", "PATCH_NOVEL")

    def __init__(self, org):
        self.org, self._by = org, {}

    def seqs(self, R):
        if R not in self._by:
            p = os.path.join(H.truth_dir(self.org), "exceptions", f"{R}.tsv")
            out = set()
            if os.path.exists(p):
                for r in H.read_tsv(p):
                    if r["type"] in self.KINDS:
                        out.add(r["seqname"])
            self._by[R] = out
        return self._by[R]

    def on_reference(self, gene_row, R):
        return bool(gene_row.get("seqname")) and gene_row["seqname"] not in self.seqs(R)


class Place:
    """Rule `place` (the harness's): the retired id's span at its last release, mapped to the assembly of the target
    through Ensembl's chain files where the assemblies differ (`assembly_map.Mapper`), overlaps a gene of the target's
    span on the same sequence and strand (`assembly_map.overlaps`)."""

    def __init__(self, tr):
        from idtrack_reproducibility.harness import assembly_map as AM
        self.tr, self.AM, self.mapper = tr, AM, AM.Mapper(tr.org)
        self.asm = tr.assembly.get(T, "")

    def of(self, gid, L):
        loc = self.tr.locus(gid, L)
        if not loc:
            return None, "no place"
        if loc["assembly"] != self.asm:
            m = self.mapper.map(loc, self.asm)
            if "unmapped" in m:
                return None, "unmapped"
            loc = m
        return loc, ""

    def verdict(self, loc, why, gene):
        """overlaps / elsewhere / unmapped (or no place) of one gene of the target."""
        if loc is None:
            return why
        return "overlaps" if self.AM.overlaps(loc, self.tr.genes[T].get(gene)) else "elsewhere"


def first_session_after(tr, L):
    """The first mapping session crossed after release L (the session that retires an id last listed at L)."""
    ss = [s for s in tr.order if tr.eff[s] > L]
    return ss[0] if ss else None


def build(org, log=print):
    from idtrack_reproducibility.families.astar.truth import TruthA
    t0 = time.time()
    db = COMMITTEE[org]
    tr = TruthA(org, T)
    rels = [r for r in tr.rels if r <= T]
    log(f"{org}: history read ({len(rels)} releases, {len(tr.sessions)} sessions) in {time.time() - t0:.0f} s")
    com = Committee(org)
    disp = display_series(org, rels, db)
    log(f"{org}: {len(disp):,} gene ids with a {db} display at some release ({time.time() - t0:.0f} s)")
    at_target = collections.defaultdict(set)
    for gid, ser in disp.items():
        for R, acc, lab in ser:
            if R == T:
                at_target[com.norm(acc)].add(gid)
    alive_target = set(tr.genes[T])
    place = Place(tr)
    nonref = NonReference(org)
    txr = TxRecord(tr, T)
    links = DT.read(org)
    log(f"{org}: {sum(len(v) for v in links.values()):,} dated links of {len(links):,} gene ids "
        f"({time.time() - t0:.0f} s)")
    rows = []
    for gid in sorted(set(disp) | set(links)):
        pres = sorted(tr.present.get(gid, ()))
        if not pres:
            continue
        L, F = pres[-1], pres[0]
        retired = T not in tr.present.get(gid, ())
        g = tr.genes[L][gid]
        nxt = [r for r in rels if r > L]
        across = bool(nxt) and tr.assembly.get(nxt[0], "") != tr.assembly.get(L, "")
        walk = tr.walk_fwd(gid, L, T, strict=False, living=True) if retired else {gid}
        s1 = first_session_after(tr, L) if retired else None
        one = sorted((tr.succ[s1].get(gid, set()) - {None})) if s1 else []
        txg, nprod = txr.genes(gid, L) if retired and not walk else (set(), 0)
        tier = ("gene" if walk else "transcript" if txg else "none") if retired else "alive"
        loc, why = place.of(gid, L) if retired else (None, "")
        row = dict(gene_id=gid, first_release=F, last_release=L, region_at_last=g["region"],
                   reference_at_last=int(nonref.on_reference(g, L)), biotype_at_last=g["gene_biotype"],
                   retired=int(retired), assembly_at_last=tr.assembly.get(L, ""), across_assembly=int(across),
                   committee=db, record_one_step=",".join(one),
                   record_one_step_session=f"{tr.sessions[s1]['old_release']}->{tr.sessions[s1]['new_release']}" if s1 else "",
                   record_walk=",".join(sorted(walk)) if retired else "", record_tx_genes=",".join(sorted(txg)),
                   record_tx_products=nprod, record_tier=tier,
                   place_record=",".join(place.verdict(loc, why, y) for y in sorted(walk | txg)) if retired else "")
        readings = {}
        # d: the committee's own dated files
        lk = links.get(gid, [])
        for src in ("hgnc_archive",):
            mine = [r for r in lk if r["source"] == src]
            if mine:
                best = max(mine, key=lambda r: (r["last_date"], r["n_files"], r["committee_id"]))
                readings["d"] = dict(id=best["committee_id"], label=best["symbol_last"], first=best["first_date"],
                                     last=best["last_date"], source=src, n_ids=len({r["committee_id"] for r in mine}))
                break
        # a: Ensembl's attachment (the display cross-reference at the last release that had one)
        ser = disp.get(gid)
        if ser:
            Rl, acc, lab = ser[-1]
            readings["a"] = dict(id=com.norm(acc), label=lab, first=ser[0][0], last=Rl, source="ensembl_display",
                                 n_ids=len({com.norm(a) for _, a, _ in ser}))
        for p_ in ("d", "a"):
            rd = readings.get(p_)
            if not rd:
                row.update({f"{p_}_{c}": "" for c in READING_COLUMNS})
                row[f"{p_}_cls"] = "no_reading"
                continue
            cid = rd["id"]
            st, csym, into, cgene = com.status(cid, rd["label"])
            cgene = C.base_id(cgene) if cgene else ""
            alive = bool(cgene) and cgene in alive_target
            coexist = bool(retired and cgene and cgene != gid and cgene in tr.genes[L])
            named = coexist and any(
                R == L and com.norm(a) == cid for R, a, _ in disp.get(cgene, ()))
            rd.update(status=st, symbol=csym, merged_into=into, gene=cgene, gene_alive=int(alive),
                      gene_first=min(tr.present[cgene]) if cgene and tr.present.get(cgene) else "",
                      gene_biotype_target=tr.genes[T][cgene]["gene_biotype"] if alive else "",
                      ensembl_target_genes=",".join(sorted(at_target.get(cid, ()))), coexist=int(coexist),
                      coexist_named=int(bool(named)), place=place.verdict(loc, why, cgene) if retired and alive else "",
                      cls=classify(retired, st, cgene, alive, walk | txg, coexist))
            row.update({f"{p_}_{c}": rd[c] for c in READING_COLUMNS})
        row["fold"] = FO.fold_or_none(row["d_id"] or row["a_id"])
        rows.append(row)
    log(f"{org}: {len(rows):,} rows ({time.time() - t0:.0f} s)")
    return rows


def write(rows, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with gzip.open(tmp, "wt") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in COLUMNS) + "\n")
    os.replace(tmp, path)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--organism", required=True, choices=sorted(COMMITTEE))
    a = ap.parse_args(argv)
    S.record_inputs([(a.organism, p) for p in committee_files(a.organism)], f"ensembl_ids_{a.organism}")
    rows = build(a.organism, log=lambda *x: print(*x, file=sys.stderr, flush=True))
    out = os.path.join(S.tables_dir(), f"ensembl_ids_{a.organism}.tsv.gz")
    write(rows, out)
    print(out)


if __name__ == "__main__":
    main()
