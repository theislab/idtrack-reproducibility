"""Experiment `joins`, part A: for every pair of releases R1 < R2 of one organism, what a join of R1's gene list to R2's
keeps, loses and swaps, route by route, each loss in one class; and the swap counted from the two lists alone
(docs/experiments/joins.md).

Usage: python -m idtrack_reproducibility.experiments.joins.pairs --organism <o> --label <IDTrack's version label>
           [--target <release>] [--only <releases>] [--shard i/n]

**Lists.** A release's list is the genes of its GTF on the primary assembly (`all`), or those whose biotype the vendor
filter keeps (`vendor`, history.VENDOR_KEEP), each written as the gene id without version and the gene's name.

**Truth by record, in two tiers.** The right partners of a gene a of R1 in R2's list: the genes of the list that the
gene-level record carries a to (history.History.walk); where it carries a to none, the genes whose transcripts or
translations the transcript- and translation-level record carries a's to (history.TierTwo; classes marked `_t2`). Where
both are empty a matched gene is judged by place (history.History.genes_at_place: at a's place on its strand, across
assemblies through the chain files; elsewhere; undecided where no chain exists). Judgements by place are not
independent of place-based inference and are kept in classes of their own.

**Routes** (M(a): the genes of R2's list put in a's row): `id` (the same id), `vid` (the same id and version, where both
GTFs carry versions), `symbol` (every gene of R2's list with a's name), `upd_hgnchelper`, `upd_limma` (both lists' names
replaced by the updater's symbol where it gives one, then joined by equal strings), `release_aware` (the list read at
its own release, joined by gene id, and the gene-level record walked to R2: the benchmark's walk), `hybrid` (by id; where
a's id is not in R2's list, by a's exact name among the genes of R2's list whose ids are not in R1's list), `recipe` (the
two-line recipe: by id; where a's id is not in R2's list, by the updater's symbol, HGNChelper's where the organism has
it, else limma's, else the exact name), `idtrack` (IDTrack 0.1.3's best answer with inferred links, record/answers.py,
where the pair was asked), `idtrack_recorded` (recorded links only, where asked).

**Classes** of a gene a under a route: `kept` (M(a) not empty, within the right partners), `kept_with_others` (a right
partner and a wrong gene), `swapped` (no right partner although the record names one), `_t2` forms of these three where
the partners are the second tier's; where the record names none: `matched_same_place`, `swapped_by_place`,
`matched_undecided`; lost (M(a) empty): `lost_left_out_by_filter`, `lost_renamed` (a's id is in R2's list),
`lost_no_symbol` (a has no name and its id is in R2's list), `lost_other_version` (route `vid`: the id is in R2's
list with another version), `lost_replaced` / `lost_replaced_t2` (the record names a
partner the route missed), `lost_retired_gene_there`, `lost_retired_no_gene_there`, `lost_retired_undecided`. Per pair,
`new`: the genes of R2's list that no gene of R1's list reaches by either tier. `restored`: a route's kept genes (any
tier) whose id is not in R2's list; `harm`: the genes it puts in a wrong row (swapped in any form, kept_with_others).

**Strata**: `all:all` (every gene of the list), `names:<class>`, `studied:<stratum>`, `region:<class>` (primary,
pseudoautosomal copies), `fold:<open|sealed|both>` (the halves of `fold.halves` by the lineage's unit: the sealed half
and both leave out the units seen before the freeze); each for all genes and protein-coding genes, with the stratum's
lineage units (`units`) and, for the sealed half and both, the units left out as seen (`left_out`).

**The fold**: every route is written on every half (`fold:open`, `fold:sealed`, `fold:both`). IDTrack's rows of a
half held out (`fold.held_out`: the sealed half and both, every half of an organism on which nothing was developed)
and of every stratum that is not a half (which mixes both) are written apart (`pairs_sealed.tsv.gz`, read by no table
until the fold is opened: docs/reproduce.md, "The sealed half"); `pairs.tsv.gz` holds every other row.

**Lists alone** (no tool, no record): the names written in both lists under disjoint sets of gene ids, split by whether
an older id is still in the newer list (with another name, or with none) or absent from it; by the name's class
(history.name_class) and the older gene's biotype.

Reads IDTrack's answers from `experiments/record/answers/<label>/<organism>/`. Writes
`experiments/joins/<organism>/<label>/`: `pairs.tsv.gz` (one row per pair, list, gene set, stratum and route;
IDTrack's routes on `fold:open` only) and `pairs_sealed.tsv.gz` (IDTrack's routes on the other strata),
`lines.tsv.gz` (one line per gene of R1's list for the pairs among `NAMED_RELEASES` and every pair to the target, list
`all`: the truth's tier and ids and every route's class and answer), `lists_alone.tsv.gz`, `lists_alone_symbols.tsv.gz`
(the symbols themselves for the pairs among `NAMED_RELEASES`), `run.json`. Within a pair, the rows follow the genes,
the strata and the symbols in sorted order, and no gzip header holds a time: two runs on the same data write the same
bytes.
"""
import argparse
import collections
import gzip
import io
import json
import os
import time

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.joins import updaters as UP
from idtrack_reproducibility.experiments.record import fates as FA
from idtrack_reproducibility.experiments.record import history as HI
from idtrack_reproducibility.target import TARGET

NAMED_RELEASES = (75, 84, 93, 98, 110, TARGET)  # the releases behind the vendor's references, and the target
ROUTES = ("id", "vid", "symbol", "upd_hgnchelper", "upd_limma", "release_aware", "hybrid", "recipe", "idtrack",
          "idtrack_recorded")
IDTRACK_ROUTES = ("idtrack", "idtrack_recorded")


def half_of(stratum):
    """The half a stratum counts: `open`, `sealed` or `both` for the halves' strata; `both` for every other (it mixes
    the halves)."""
    kind, _, value = stratum.partition(":")
    return value if kind == "fold" else "both"


def sealed_row(row, organism=None):
    """Whether a row of the pairs counts IDTrack's answers on a half held out (module docstring, The fold)."""
    return row["route"] in IDTRACK_ROUTES and FO.held_out(half_of(row["stratum"]), row.get("organism", organism))

CLASSES = ("kept", "kept_with_others", "swapped", "kept_t2", "kept_with_others_t2", "swapped_t2",
           "matched_same_place", "swapped_by_place", "matched_undecided", "lost_left_out_by_filter", "lost_renamed",
           "lost_other_version",
           "lost_no_symbol", "lost_replaced", "lost_replaced_t2", "lost_retired_gene_there",
           "lost_retired_no_gene_there", "lost_retired_undecided")
WRONG = ("swapped", "swapped_t2", "swapped_by_place", "kept_with_others", "kept_with_others_t2")
KEPT = ("kept", "kept_with_others", "kept_t2", "kept_with_others_t2")
PAIR_COLS = (["organism", "r1", "r2", "releases_apart", "years_apart", "assembly_change", "list", "gene_set", "stratum",
              "route", "genes", "units", "left_out", "asked"] + list(CLASSES) + ["restored", "harm", "new", "list_b"])
LINE_COLS = ["organism", "r1", "r2", "gene_id", "name", "group", "region", "fold", "truth_tier", "truth"] + list(ROUTES)
ALONE_COLS = ["organism", "r1", "r2", "releases_apart", "years_apart", "assembly_change", "list", "gene_set", "names",
              "shared_names", "on_other_ids", "old_id_present_other_name", "old_id_present_unnamed", "old_id_absent"]
ALONE_SYM_COLS = ["organism", "r1", "r2", "list", "symbol", "name_class", "group", "ids_r1", "ids_r2", "old_id_in_r2",
                  "names_of_old_id_in_r2", "record_says", "fold"]


class Lists:
    """The two forms of one release's list."""

    def __init__(self, h, r):
        g = h.genes[r]
        self.all = h.primary[r]
        self.vendor = {x for x in self.all if g[x]["gene_biotype"] in HI.VENDOR_KEEP}
        self.name = {x: h.name(x, r) for x in self.all}
        self.version = {x: g[x].get("gene_version", "") for x in self.all}

    def of(self, which):
        return self.all if which == "all" else self.vendor


def by_string(ids, key):
    out = collections.defaultdict(set)
    for x in ids:
        k = key(x)
        if k:
            for s in (k if isinstance(k, tuple) else (k,)):
                out[s].add(x)
    return out


def read_answers(path):
    if not os.path.exists(path):
        return None
    out = {}
    with gzip.open(path, "rt") as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out[f[0]] = set(filter(None, f[4].split(";")))
    return out


def classify(m, truth, tier, a, LB, Cfull, nm, place, route=""):
    """The class of one gene under one route (module docstring)."""
    t2 = "_t2" if tier == "transcript" else ""
    if m:
        if truth:
            if m <= truth:
                return "kept" + t2
            if m & truth:
                return "kept_with_others" + t2
            return "swapped" + t2
        verdict, there = place()
        if verdict == "undecided":
            return "matched_undecided"
        return "matched_same_place" if m & set(there) else "swapped_by_place"
    if Cfull and not truth:
        return "lost_left_out_by_filter"
    if a in LB:
        if route == "vid":
            return "lost_other_version"
        return "lost_renamed" if nm else "lost_no_symbol"
    if truth:
        return "lost_replaced" + t2
    verdict, _ = place()
    return {"gene_there": "lost_retired_gene_there", "no_gene_there": "lost_retired_no_gene_there"}.get(
        verdict, "lost_retired_undecided")


def short(m, a):
    if not m:
        return ""
    if m == {a}:
        return "="
    return ";".join(sorted(m))


class Pairs:
    def __init__(self, h, studied, answers_dir=None, upd=None):
        self.h, self.studied, self.ans_dir = h, studied, answers_dir
        self.upd = upd
        self.lists = {r: Lists(h, r) for r in h.rels}
        self._place = {}

    def place(self, a, r1, r2):
        k = (a, r1, r2)
        if k not in self._place:
            self._place[k] = self.h.genes_at_place(a, r1, r2)
        return self._place[k]

    def conts(self, r1):
        """{a: {r2: (gene-level ids, transcript-level genes)}} for the genes of r1 that are not in every later GTF
        (the others are themselves throughout)."""
        h = self.h
        later = [r for r in h.rels if r > r1]
        if h._mito is None:
            h._mito = h.tr.mito_steps()
        todo = []
        for a in self.lists[r1].all:
            pr = h.tr.present.get(a, ())
            if all(r in pr for r in later) and a not in h._mito:
                continue
            todo.append(a)
        return FA.continuations(h, r1, todo, later) if later else {}

    def updated(self, which, r):
        table = (self.upd or {}).get(which)
        L = self.lists[r]
        if not table:
            return None
        return {x: table.get(L.name[x], (L.name[x],)) if L.name[x] else None for x in L.all}

    def pair(self, r1, r2, cont, info, lines_out=None):
        h = self.h
        A, B = self.lists[r1], self.lists[r2]
        rows, alone, alone_syms = [], [], []
        ans = {}
        if self.ans_dir:
            ans["idtrack"] = read_answers(os.path.join(self.ans_dir, f"R{r1}_T{r2}_bridges.tsv.gz"))
            ans["idtrack_recorded"] = read_answers(os.path.join(self.ans_dir, f"R{r1}_T{r2}_recorded.tsv.gz"))
        versions = bool(next(iter(A.version.values()), "")) and bool(next(iter(B.version.values()), ""))
        upd1 = {u: info["upd"][u][r1] for u in UP.UPDATERS if info["upd"].get(u)}
        upd2 = {u: info["upd"][u][r2] for u in UP.UPDATERS if info["upd"].get(u)}
        rec_upd = "hgnchelper" if "hgnchelper" in upd1 else ("limma" if "limma" in upd1 else None)
        dist_y = round((h.dates[r2][0] - h.dates[r1][0]).days / 365.25, 2) if r1 in h.dates and r2 in h.dates else ""
        asm_change = int(h.assembly.get(r1) != h.assembly.get(r2))
        for which in ("all", "vendor"):
            LA, LB = A.of(which), B.of(which)
            nameB = by_string(LB, lambda x: B.name[x])
            onlyB = {x for x in LB if x not in LA}
            nameB_new = {s: xs & onlyB for s, xs in nameB.items() if xs & onlyB}
            updB = {u: by_string(LB, lambda x, u=u: upd2[u][x]) for u in upd2}
            reached = set()
            cnt, full = collections.Counter(), collections.Counter()
            asked = collections.Counter()
            for a in sorted(LA):  # in a fixed order: the lines and the rows never follow a set's order
                c = cont.get(a)
                if c is None:
                    C1, C2 = {a} & B.all, set()
                else:
                    C1, C2 = c[r2]
                    C1, C2 = (C1 | {a}) & B.all, C2 & B.all  # an id still listed is its own gene (Ensembl's rule)
                    if a in B.all:
                        C2 = set()
                tier = "gene" if C1 else ("transcript" if C2 else "none")
                Cfull = C1 or C2
                truth = Cfull & LB
                reached |= truth
                nm = A.name[a]
                M = {"id": {a} & LB}
                if versions:
                    M["vid"] = {a} if a in LB and A.version[a] == B.version[a] else set()
                M["symbol"] = nameB.get(nm, set()) if nm else set()
                for u in upd1:
                    us = upd1[u][a]
                    M["upd_" + u] = set().union(*(updB[u].get(s, set()) for s in us)) if us else set()
                M["release_aware"] = C1 & LB if tier == "gene" else set()
                M["hybrid"] = M["id"] or (nameB_new.get(nm, set()) if nm else set())
                if rec_upd:
                    us = upd1[rec_upd][a]
                    M["recipe"] = M["id"] or (set().union(*(updB[rec_upd].get(s, set()) for s in us)) if us else set())
                else:
                    M["recipe"] = M["id"] or M["symbol"]
                for k, t in ans.items():
                    if t is not None:
                        M[k] = t.get(a, set()) & LB
                pc = h.genes[r1][a]["gene_biotype"] == "protein_coding"
                place = lambda a=a: self.place(a, r1, r2)  # noqa: E731
                line = {}
                for route, m in M.items():
                    k = classify(m, truth, tier, a, LB, Cfull, nm, place, route)
                    extra = (["restored"] if k in KEPT and a not in LB else []) + (["harm"] if k in WRONG else [])
                    if lines_out is not None and which == "all":
                        line[route] = f"{k}:{short(m, a)}"
                    sk = info["skey"][a]
                    cnt[(sk, route, k)] += 1
                    for e in extra:
                        cnt[(sk, route, e)] += 1
                if lines_out is not None and which == "all":
                    lines_out.write("\t".join(str(v) for v in [
                        h.org, r1, r2, a, nm, HI.biotype_group(h.genes[r1][a]["gene_biotype"]),
                        info["region"][a], info["fold"][a], tier, short(truth, a)] + [line.get(r, "") for r in ROUTES]) + "\n")
            new = len(LB - reached)
            for (sk, route, k), n in cnt.items():  # expand each strata signature to its strata and gene sets
                sts, pc_ = info["skeys"][sk]
                for st in sts:
                    if which == "vendor" and st[0] not in ("all", "fold"):
                        continue
                    for gs in (("all", "protein_coding") if pc_ else ("all",)):
                        key = (which, gs, st, route)
                        full[key + (k,)] += n
                        if k in CLASSES:
                            asked[key] += n
            cnt = full
            for key, n in sorted(asked.items(), key=lambda kv: (kv[0][:2], tuple(map(str, kv[0][2])), kv[0][3])):
                which_, gs, st, route = key
                left = len(info["seen"][(which_, gs)]) if st[0] == "fold" and st[1] != "open" else 0
                rows.append(dict(organism=h.org, r1=r1, r2=r2, releases_apart=r2 - r1, years_apart=dist_y,
                                 assembly_change=asm_change, list=which_, gene_set=gs, stratum=f"{st[0]}:{st[1]}",
                                 route=route, genes=info["n"][(which_, gs, st)],
                                 units=len(info["units"][(which_, gs, st)]), left_out=left, asked=n,
                                 **{c: cnt[key + (c,)] for c in CLASSES + ("restored", "harm")},
                                 new=new, list_b=len(LB)))
            # the swap counted from the two lists alone
            nameA = by_string(LA, lambda x: A.name[x])
            ac = collections.Counter()
            for s in sorted(set(nameA) & set(nameB)):
                ia, ib = nameA[s], nameB[s]
                if ia & ib:
                    kind = None
                else:
                    present = [x for x in ia if x in LB]
                    if any(B.name[x] for x in present):
                        kind = "old_id_present_other_name"
                    elif present:
                        kind = "old_id_present_unnamed"
                    else:
                        kind = "old_id_absent"
                nc = HI.name_class(s)
                pc = any(h.genes[r1][x]["gene_biotype"] == "protein_coding" for x in ia)
                for gs in (("all", "protein_coding") if pc else ("all",)):
                    for names in ("all", nc):
                        ac[(gs, names, "shared_names")] += 1
                        if kind:
                            ac[(gs, names, "on_other_ids")] += 1
                            ac[(gs, names, kind)] += 1
                if kind and r1 in NAMED_RELEASES and r2 in NAMED_RELEASES:
                    present = sorted(x for x in ia if x in LB)
                    says = set()
                    for x in ia:
                        cx = cont.get(x)
                        right = ({x} & B.all) if cx is None else (cx[r2][0] or cx[r2][1])
                        says.add("right" if ib & right else ("wrong" if right else "no_record"))
                    alone_syms.append(dict(organism=h.org, r1=r1, r2=r2, list=which, symbol=s, name_class=nc,
                                           group=",".join(sorted({HI.biotype_group(h.genes[r1][x]["gene_biotype"]) for x in ia})),
                                           ids_r1=";".join(sorted(ia)), ids_r2=";".join(sorted(ib)),
                                           old_id_in_r2=";".join(present),
                                           names_of_old_id_in_r2=";".join(B.name[x] or "-" for x in present),
                                           record_says=",".join(sorted(says)), fold=h.fold(min(ia))))
            for gs, names in sorted({(k[0], k[1]) for k in ac}):
                alone.append(dict(organism=h.org, r1=r1, r2=r2, releases_apart=r2 - r1, years_apart=dist_y,
                                  assembly_change=asm_change, list=which, gene_set=gs, names=names,
                                  **{c: ac[(gs, names, c)] for c in ALONE_COLS[9:]}))
        return rows, alone, alone_syms

    def info(self, r1, cont, upd_by_rel):
        """What every pair from r1 shares: the strata of r1's genes, their signatures, the strata's sizes."""
        h = self.h
        strata, region, fold, gone = self.strata_of(r1, cont)
        n, units, seen = collections.Counter(), collections.defaultdict(set), collections.defaultdict(set)
        A = self.lists[r1]
        skeys, skey = {}, {}
        for a, st in strata.items():
            pc = h.genes[r1][a]["gene_biotype"] == "protein_coding"
            u = h.lineages().find(a)
            skey[a] = skeys.setdefault((tuple(st), pc), len(skeys))
            for which in ("all", "vendor"):
                if which == "vendor" and a not in A.vendor:
                    continue
                for gs in (("all", "protein_coding") if pc else ("all",)):
                    if u in gone:
                        seen[(which, gs)].add(u)
                    for s in st:
                        if which == "vendor" and s[0] not in ("all", "fold"):
                            continue
                        n[(which, gs, s)] += 1
                        units[(which, gs, s)].add(u)
        return dict(strata=strata, n=n, units=units, seen=seen, upd=upd_by_rel, region=region, fold=fold, skey=skey,
                    skeys={v: k for k, v in skeys.items()})

    def strata_of(self, r1, cont):
        """{a: [(kind, value)]} for the genes of r1 (module docstring, Strata); their regions and folds; and the units
        seen before the freeze that the halves leave out."""
        h = self.h
        out, region, fold = {}, {}, {}
        halves = collections.defaultdict(list)
        unit = h.lineages().find
        for half, genes, _ in FO.halves(sorted(self.lists[r1].all), "joins", unit):
            for a in genes:
                halves[a].append(half)
        gone = {unit(a) for a in self.lists[r1].all if not halves[a]}
        for a in self.lists[r1].all:
            c = cont.get(a)
            if c is None or r1 == h.T:
                at_t = {a}
            else:
                g1, g2 = c.get(h.T, (set(), set()))
                at_t = g1 or g2
            pubs, rank, _ = self.studied.of(a, r1, at_t) if self.studied else (0, None, False)
            region[a], fold[a] = h.region_class(a, r1), h.fold(a)
            st = [("all", "all"), ("names", HI.name_class(h.genes[r1][a]["gene_name"], a)), ("region", region[a])]
            st += [("fold", x) for x in halves[a]]
            st += [("studied", s) for s in HI.studied_strata(pubs, rank)[1:]]
            out[a] = st
        return out, region, fold, gone


def gz_text(path):
    """A gzip text file to write whose bytes depend on its content alone (no time stamped in its header)."""
    return io.TextIOWrapper(gzip.GzipFile(path, "wb", compresslevel=1, mtime=0), encoding="utf-8")


def run(h, studied, answers_dir=None, log=print, only=None, shard="1/1", label="none"):
    """All pairs (or those among `only`); with `shard` i/n, the pairs whose R1 is the i-th of every n releases, into
    files named `<name>.part<i>of<n>.tsv.gz` (readers take every part)."""
    d = HI.out_dir("joins", h.org, label)
    si, sn = (int(x) for x in shard.split("/"))
    suffix = "" if sn == 1 else f".part{si}of{sn}"
    upd = UP.load(h.org)
    P = Pairs(h, studied, answers_dir, upd)
    upd_by_rel = {u: {r: P.updated(u, r) for r in h.rels} for u in UP.UPDATERS if upd and upd.get(u)}
    t0 = time.time()
    names = tuple(f"{n}{suffix}.tsv.gz" for n in ("pairs", "lists_alone", "lists_alone_symbols", "lines",
                                                   "pairs_sealed"))
    fp, fa, fs, fl, fz = (gz_text(os.path.join(d, n + ".tmp")) for n in names)
    for f, cols in ((fp, PAIR_COLS), (fa, ALONE_COLS), (fs, ALONE_SYM_COLS), (fl, LINE_COLS), (fz, PAIR_COLS)):
        f.write("\t".join(cols) + "\n")
    n_pairs = 0
    for i, r1 in enumerate(h.rels):
        if r1 >= h.T or (only and r1 not in only) or i % sn != si - 1:
            continue
        cont = P.conts(r1)
        info = P.info(r1, cont, upd_by_rel)
        for r2 in h.rels:
            if r2 <= r1 or (only and r2 not in only):
                continue
            per_line = (r1 in NAMED_RELEASES and r2 in NAMED_RELEASES) or r2 == h.T
            rows, alone, syms = P.pair(r1, r2, cont, info, fl if per_line else None)
            for f, cols, rr in ((fp, PAIR_COLS, [r for r in rows if not sealed_row(r)]), (fa, ALONE_COLS, alone),
                                (fs, ALONE_SYM_COLS, syms), (fz, PAIR_COLS, [r for r in rows if sealed_row(r)])):
                for r in rr:
                    f.write("\t".join("" if r[c] is None else str(r[c]) for c in cols) + "\n")
            n_pairs += 1
        P._place.clear()
        log(f"joins {h.org} r1={r1}: done, {n_pairs} pairs, {time.time() - t0:.0f} s")
    for f in (fp, fa, fs, fl, fz):
        f.close()
    for name in names:
        os.replace(os.path.join(d, name + ".tmp"), os.path.join(d, name))
    with open(os.path.join(d, f"run{suffix}.json"), "w") as fo:
        json.dump(dict(organism=h.org, target=h.T, pairs=n_pairs, seconds=round(time.time() - t0), label=label,
                       updaters=sorted(upd_by_rel)), fo, indent=1)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--target", type=int, default=HI.TARGET)
    ap.add_argument("--label", required=True, help="IDTrack's version label of the answers read")
    ap.add_argument("--only", default="", help="comma-separated releases: only pairs among them (a quick look)")
    ap.add_argument("--shard", default="1/1")
    a = ap.parse_args(argv)
    h = HI.History(a.organism, a.target)
    ans = HI.out_dir("record", "answers", a.label, a.organism)
    run(h, HI.Studied(h), ans, only={int(x) for x in a.only.split(",") if x} or None, shard=a.shard, label=a.label)


if __name__ == "__main__":
    main()
