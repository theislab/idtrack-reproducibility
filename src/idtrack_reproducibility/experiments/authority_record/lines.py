"""The questions asked of every route, their truth, and the answers of the routes that are not IDTrack.

Usage: python -m idtrack_reproducibility.experiments.authority_record.lines --organism <o> --release-dates <csv> [--unchanged 1000]
       (writes `lines/<task>_<organism>.tsv.gz`, `queries/<task>_<organism>.tsv` for IDTrack, and
       `routes/<task>_<organism>.tsv.gz`; tasks `retired` and `symbols`)

Lines of both halves of the fold (`experiments/fold.py`) are asked, each with its `fold` (the half of its committee
identifier, the unit); a line without a committee identifier is in no half and is not asked. The scoring summarises
the open half, the sealed half and both. Nothing here reads IDTrack.

**Task `retired`** (from table (c)): every retired gene id last listed on the reference assembly that a reading of
table (c) names, asked from its last release to the target. Truth, in two readings kept apart: `d` (the committee's own
dated files) and `a` (Ensembl's display attachment); the truth is the committee's gene of the target where it is alive,
else the committee's class (withdrawn, merged, no gene): rows of their own, never scored as right or wrong.

**Task `symbols`** (from tables (a) and the NCBI dated table): at fixed dates, one per year (the first dated file of
each year: HGNC's archive from 2020-07-01 on for human, NCBI's table as packaged before that and for mouse throughout),
every symbol that the dated file gives as a gene's approved symbol, asked from the Ensembl release current at that date
(`symbols.release_at`) to the target. Truth: that gene's Ensembl gene today (HGNC: the record's current Ensembl gene,
the genes of the records a merged one went into, none for a withdrawn one; NCBI: the gene id followed through NCBI's
history to today, its committee identifier, the committee's Ensembl gene, else NCBI's own). Stratum `changed`: the
gene's symbol today differs from the symbol asked (renamed, merged, withdrawn or discontinued); `unchanged` otherwise.
A line whose gene has no Ensembl gene today (`no_ensembl_gene`), or one not listed at the target
(`gene_not_at_target`), is asked and kept as a class of its own, never scored as right or wrong. Every changed line is
asked, and of the unchanged ones a seeded sample of `--unchanged` per date and half, with its weight (each half
draws from its own seeded generator, so that one half's sample does not depend on the other's).

**Routes that are not IDTrack** (answers per line, never rates alone):

- `by_id` (retired): the gene id as written, at the target (a retired id is never there: the first line of the two-line recipe);
- `release_aware` (both): the identifier read with the gene table of its own release (for a symbol: the genes whose
  `gene_name` it is in that release's GTF), joined by gene id, and Ensembl's record walked to the target (the
  benchmark's own walk: every successor, an id present on both sides of a session kept); for an id this is the
  gene-level record;
- `record_tiers` (retired): the gene-level record and, where it reaches nothing, the transcript- and translation-level
  record (table (c), `record_tx_genes`);
- `exact_symbol` (symbols): the genes of the target whose `gene_name` is the symbol;
- `updater` (both): the symbol after the committee's current file (approved symbol, else the one record whose
  previous symbol it is, else the one record whose alias it is; MGI: current symbol, withdrawn symbol to its current
  marker, else one synonym), to the committee's Ensembl gene; for a retired id, its display name at its last release.
  It reads a name, so the committee's record does not judge it in the task `retired` (the plan's rule that a truth
  never judges what it is made of); it is the second line of the two-line recipe.
"""
import argparse
import collections
import gzip
import os
import random
import sys

from idtrack_reproducibility.experiments.authority_record import committees as K
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.authority_record import store as S
from idtrack_reproducibility.experiments.authority_record import symbols as SY
from idtrack_reproducibility.target import TARGET

T = TARGET  # the target release (target.py)
SEED = 20261130
HALVES = ("open", "sealed")  # the halves a line belongs to (its committee identifier's `fold`)
LINE_COLUMNS = ["qid", "task", "fold", "unit", "identifier", "date", "date_source", "from_release", "stratum", "weight",
                "d_truth", "d_cls", "a_truth", "a_cls", "truth", "truth_cls", "symbol_today", "detail"]


def read_gz(path):
    with gzip.open(path, "rt") as fh:
        head = next(fh).rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(head, line.rstrip("\n").split("\t")))


class Updater:
    """The committee's current file as a symbol updater (module docstring, `updater`)."""

    def __init__(self, org):
        self.org = org
        if org == "homo_sapiens":
            cur = K.hgnc_set(S.truth_file(org, "hgnc/hgnc_complete_set.txt"))
            self.approved = {r["symbol"]: r.get("ensembl_gene_id", "") for r in cur.values()}
            self.prev, self.alias = collections.defaultdict(set), collections.defaultdict(set)
            for r in cur.values():
                for p in r["prev_symbol"]:
                    self.prev[p].add(r.get("ensembl_gene_id", ""))
                for p in r["alias_symbol"]:
                    self.alias[p].add(r.get("ensembl_gene_id", ""))
        else:
            cur = K.mgi_markers(S.truth_file(org, "mgi/MRK_List2.rpt"))
            ens = K.mgi_ensembl(S.truth_file(org, "mgi/MRK_ENSEMBL.rpt"))
            wd = K.mgi_withdrawn(S.truth_file(org, "mgi/MRK_List1.rpt"))
            self.approved = {m["symbol"]: ens.get(i, "") for i, m in cur.items()}
            self.prev = collections.defaultdict(set)
            for sym, into in wd.items():
                for cid, _ in into:
                    if cid:
                        self.prev[sym].add(ens.get(cid, ""))
            self.alias = collections.defaultdict(set)
            for i, m in cur.items():
                for syn in m["synonyms"]:
                    self.alias[syn].add(ens.get(i, ""))

    def __call__(self, sym):
        if sym in self.approved:
            g = self.approved[sym]
            return {g} if g else set()
        for table in (self.prev, self.alias):
            v = table.get(sym)
            if v:
                return set(v) - {""} if len(v) == 1 else set()
        return set()


def write(path, cols, rows):
    SY.write_tsv(path, cols, rows)


def retired_lines(org, tr, up):
    """Lines, IDTrack queries and route answers of the task `retired`."""
    lines, queries, routes = [], [], []
    for r in read_gz(os.path.join(S.tables_dir(), f"ensembl_ids_{org}.tsv.gz")):
        if r["retired"] != "1" or r["reference_at_last"] != "1":
            continue
        if r["d_cls"] == "no_reading" and r["a_cls"] == "no_reading":
            continue
        if r["fold"] not in HALVES:
            continue
        qid = f"R:{r['gene_id']}"

        def truth(p):
            return (r[f"{p}_gene"] if r[f"{p}_gene_alive"] == "1" else ""), r[f"{p}_cls"]
        dt, dc = truth("d")
        at, ac = truth("a")
        prim = "d" if dc != "no_reading" else "a"
        lines.append(dict(qid=qid, task="retired", fold=r["fold"], unit=r["d_id"] or r["a_id"], identifier=r["gene_id"],
                          date="", date_source="", from_release=r["last_release"], stratum=r["record_tier"], weight=1,
                          d_truth=dt, d_cls=dc, a_truth=at, a_cls=ac, truth=dt if prim == "d" else at,
                          truth_cls=dc if prim == "d" else ac, symbol_today=r[f"{prim}_symbol"],
                          detail=f"reading={prim};coexist={r[prim + '_coexist']}{r[prim + '_coexist_named']};"
                                 f"place={r[prim + '_place']};assembly={r['assembly_at_last']};across={r['across_assembly']}"))
        queries.append(dict(qid=qid, identifier=r["gene_id"], from_release=r["last_release"], to_release=T))
        walk = r["record_walk"]
        tiers = ",".join(sorted(set(filter(None, walk.split(",") + r["record_tx_genes"].split(",")))))
        label = r["a_label"] or r["d_label"]
        routes += [dict(qid=qid, route="by_id", targets=""),
                   dict(qid=qid, route="release_aware", targets=walk),
                   dict(qid=qid, route="record_tiers", targets=tiers),
                   dict(qid=qid, route="updater", targets=",".join(sorted(up(label))) if label else "")]
    return lines, queries, routes


def dates_per_year(dates, start=None):
    """The first date of each year among `dates` (yyyy-mm-dd), from `start` on."""
    out = {}
    for d in sorted(dates):
        if start and d < start:
            continue
        out.setdefault(d[:4], d)
    return sorted(out.values())


def hgnc_symbol_sets(log):
    """[(date, {symbol: truth dict})] of the first HGNC snapshot of each year."""
    snaps, cur_rows, wds, cdate = SY.build_human(log)
    wd_now = wds[cdate]
    keep = set(dates_per_year([s.date for s in snaps if s.date != cdate]))
    out = []
    for s in snaps:
        if s.date not in keep:
            continue
        sym = {}
        for symbol, hid in s.approved.items():
            st, s_now, g = SY.gene_today(cur_rows, wd_now, hid)
            sym[symbol] = dict(unit=hid, truth=g, cls=st, symbol_today=s_now if st == "approved" else "")
        out.append((s.date, "hgnc_archive", sym))
    return out


def ncbi_unit(ncbi_gene_id, fate):
    """The unit of an NCBI gene (`fate`: its row of `ncbi_fate`, or {}): its committee id today, else `NCBIGene:<id>`."""
    return (fate.get("committee_id_today") or "").split(",")[0] or f"NCBIGene:{ncbi_gene_id}"


def ncbi_symbol_sets(org, before=None):
    """[(date, {symbol: truth dict})] of the first NCBI package of each year (before `before`, where given)."""
    fate = {r["ncbi_gene_id"]: r for r in read_gz(os.path.join(S.tables_dir(), f"ncbi_fate_{org}.tsv.gz"))}
    pk = [r["date"] for r in read_tsv(os.path.join(S.tables_dir(), f"ncbi_packages_{org}.tsv"))]
    keep = [d for d in dates_per_year(pk) if not before or d < before]
    by = {d: {} for d in keep}
    multi = {d: collections.Counter() for d in keep}
    for r in read_gz(os.path.join(S.tables_dir(), f"ncbi_symbols_{org}.tsv.gz")):
        if r["kind"] != "symbol":
            continue
        for d in keep:
            if r["first_date"] <= d <= r["last_date"]:
                multi[d][r["symbol"]] += 1
                f = fate.get(r["ncbi_gene_id"], {})
                g = f.get("ensembl_committee_today") or f.get("ensembl_ncbi_today") or ""
                unit = ncbi_unit(r["ncbi_gene_id"], f)
                by[d][r["symbol"]] = dict(unit=unit, truth=g if "," not in g else "", cls=f.get("fate", "unrecorded"),
                                          symbol_today=f.get("symbol_today", ""), ncbi=r["ncbi_gene_id"])
    out = []
    for d in keep:
        sym = {s: v for s, v in by[d].items() if multi[d][s] == 1}  # a symbol of two NCBI genes at once: not asked
        out.append((d, "ncbi_bioc", sym))
    return out


def read_tsv(path):
    with open(path) as fh:
        head = next(fh).rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(head, line.rstrip("\n").split("\t")))


def symbol_lines(org, tr, up, rd, n_unchanged, log):
    sets = (hgnc_symbol_sets(log) + ncbi_symbol_sets(org, before="2020-07-01")) if org == "homo_sapiens" \
        else ncbi_symbol_sets(org)
    by_name = {}
    lines, queries, routes = [], [], []
    rngs = {h: random.Random(SEED if h == "open" else f"{SEED}:{h}") for h in HALVES}
    for date, src, sym in sorted(sets):
        R = SY.release_at(date, rd)
        if R is None or R not in tr.genes:
            continue
        if R not in by_name:
            idx = collections.defaultdict(set)
            for gid, g in tr.genes[R].items():
                if g["gene_name"]:
                    idx[g["gene_name"]].add(gid)
            by_name[R] = idx
        changed, unchanged = {h: [] for h in HALVES}, {h: [] for h in HALVES}
        for s, v in sym.items():
            half = FO.fold_or_none(v["unit"])
            if half in HALVES:
                (unchanged if v["symbol_today"] == s else changed)[half].append(s)
        strata = []
        for half in HALVES:
            un = sorted(unchanged[half])
            take = un if len(un) <= n_unchanged else rngs[half].sample(un, n_unchanged)
            strata += [(half, "changed", sorted(changed[half]), 1.0),
                       (half, "unchanged", sorted(take), len(un) / len(take) if take else 0)]
        for half, stratum, ss, w in strata:
            for s in ss:
                v = sym[s]
                qid = f"S:{date}:{s}"
                tgene = v["truth"] if v["truth"] in tr.genes[T] else ""
                if tgene:
                    tcls = v["cls"]
                elif v["truth"]:
                    tcls = "gene_not_at_target"
                elif v["cls"] in ("approved", "alive", "replaced"):
                    tcls = "no_ensembl_gene"
                else:
                    tcls = v["cls"]
                lines.append(dict(qid=qid, task="symbols", fold=half, unit=v["unit"], identifier=s, date=date,
                                  date_source=src, from_release=R, stratum=stratum, weight=round(w, 4), d_truth=tgene,
                                  d_cls=tcls, a_truth="", a_cls="", truth=tgene, truth_cls=tcls,
                                  symbol_today=v["symbol_today"], detail=f"ncbi={v.get('ncbi', '')}"))
                queries.append(dict(qid=qid, identifier=s, from_release=R, to_release=T))
                at_r = by_name[R].get(s, set())
                walked = set()
                for gid in at_r:
                    walked |= tr.walk_fwd(gid, R, T, strict=False, living=True)
                exact = by_name_target(tr, s)
                routes += [dict(qid=qid, route="release_aware", targets=",".join(sorted(walked))),
                           dict(qid=qid, route="exact_symbol", targets=",".join(sorted(exact))),
                           dict(qid=qid, route="updater", targets=",".join(sorted(up(s))))]
        log(f"{org} {date} ({src}, release {R}): " + "; ".join(
            f"{h} half {len(changed[h]):,} changed, {sum(len(x) for k, _, x, _ in strata if k == h) - len(changed[h]):,} "
            f"of {len(unchanged[h]):,} unchanged" for h in HALVES))
    return lines, queries, routes


_N_TARGET = {}


def by_name_target(tr, s):
    if not _N_TARGET:
        for gid, g in tr.genes[T].items():
            if g["gene_name"]:
                _N_TARGET.setdefault(g["gene_name"], set()).add(gid)
    return _N_TARGET.get(s, set())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--organism", required=True, choices=["homo_sapiens", "mus_musculus"])
    ap.add_argument("--unchanged", type=int, default=1000)
    ap.add_argument("--tasks", default="retired,symbols")
    ap.add_argument("--release-dates", required=True,
                    help="IDTrack's table of Ensembl's release months: docs/release_dates.csv of an IDTrack checkout")
    a = ap.parse_args(argv)
    log = lambda *x: print(*x, file=sys.stderr, flush=True)  # noqa: E731
    from idtrack_reproducibility.families.astar.truth import TruthA
    tr = TruthA(a.organism, T)
    up = Updater(a.organism)
    rd = SY.release_dates(a.release_dates)
    base = S.exp_dir()
    for task in a.tasks.split(","):
        if task == "retired":
            ln, q, ro = retired_lines(a.organism, tr, up)
        else:
            ln, q, ro = symbol_lines(a.organism, tr, up, rd, a.unchanged, log)
        write(os.path.join(base, "lines", f"{task}_{a.organism}.tsv.gz"), LINE_COLUMNS, ln)
        write(os.path.join(base, "queries", f"{task}_{a.organism}.tsv"), ["qid", "identifier", "from_release", "to_release"], q)
        write(os.path.join(base, "routes", f"{task}_{a.organism}.tsv.gz"), ["qid", "route", "targets"], ro)
        log(f"{a.organism} {task}: {len(ln):,} lines (" + ", ".join(
            f"{h} half {sum(x['fold'] == h for x in ln):,}" for h in HALVES) + ")")


if __name__ == "__main__":
    main()
