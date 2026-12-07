"""Every route's answer to every unit, judged by truths IDTrack did not write, from the store alone.

Usage: python -m idtrack_reproducibility.experiments.uc_gwas.score --version <label>

**The truths.**

- *Place* (independent of every naming): the paper's own lead variants (GRCh38, from the catalogue) against the spans
  of the genes of the target release's primary assembly. Three strengths, the strict first: `on` (the answered gene's
  span holds a lead variant of the unit), `nearest` (on, or no gene of the target lies closer to that variant: the
  nearest gene of any biotype), `within_1mb` (within 1 Mb of one of them; the permissive truth of the earlier trial,
  under which a host gene or a neighbour counts as right). A reported gene is the authors' choice of a gene at the
  locus, not always the nearest: the share of approved symbols of today that each truth calls right (read exactly) is
  the ceiling it puts on any route, printed beside the routes.
- *NCBI's official symbol at the paper's date* (a second identifier the authors' community wrote): the GeneIDs whose
  official symbol was the string in the newest of NCBI's dated annotation packages published on or before the date
  (the first package for earlier dates; `authority_record` tables), carried to today by `gene_history`, to the
  Ensembl genes of the target that either NCBI's `gene2ensembl` or the committee's Ensembl column links to it (where
  the two links differ, both count as right: the truth judges the GeneID, not one of its links). It judges only units
  whose string was an official symbol of exactly one GeneID then (`undecided` otherwise), and it is not independent of
  the routes that read NCBI's tables (`ncbi_today`, `loc_ncbi`, and `composite` where its step `loc_ncbi` answered):
  those are marked.

**One rule scores one answer** (a set of Ensembl genes of the target): `none` (empty); `no_place` (no answered gene has
a span on the primary assembly of the target); `tie` (two or more genes: not a single answer; `tie_any_1mb` says
whether one of them lies within 1 Mb); otherwise the single gene's place: `on`, `nearest`, `near` (within 1 Mb, not
nearest), `far`. `right_on`, `right_nearest`, `right_1mb` are the cumulative shares. By NCBI's truth: `right`, `wrong`,
`tie`, `none`, `undecided`.

**Units, folds, intervals.** A unit is a reported string of one paper. Every route is scored for the three halves of the
fold (`fold.halves` by paper; column `scope`): `open` (the units not held out: the open half of the fold, by paper, and
the part of the catalogue added through 2020), `sealed` (the units held out: the sealed half, and the part added from
2021, without the papers seen) and `both`; so every comparison with IDTrack is paired on one set. The routes that are
not sealed (below) are also scored on every unit (`every_unit`) and on the later part apart (`added_2021_on`). Each row
of `rates.tsv` carries its judged units (`judged_units`: the papers of the cell) and the papers left out as seen
(`seen_left_out`). A paper contributes several units to a share, so every share carries the 95 % percentile interval of
a bootstrap that resamples the papers with all their units (`experiments/unit_bootstrap.py`; `N_BOOT`, `SEED`), and
paired differences carry a bootstrap over papers (1,000 resamples, seed 20261130). `chance` scores each route's answers
given to the units in a shuffled order (the same seed): the share a truth calls right by chance. `years.tsv` and
`papers.tsv` carry their judged papers and the papers left out as seen too; `papers.tsv` counts, per subset (`subsets`),
the papers whose every unit a route places within 1 Mb (`every_unit_within_1mb`) and those whose every unit it answers
(`every_unit_answered`: an answer of one gene or several, placed or not). `tiers.tsv` tallies the step or tier that
answered each unit of `release_aware`, `archive_nearest` and `composite`, per half.

**The routes whose rows on held-out units are sealed** (`experiments/composed.py`): IDTrack's, and the routes the
authors composed, which draw on more than one source (`routes.ROUTE_SOURCES`: `composite`, `composite_alive`, and
`ncbi_today` and `loc_ncbi`, which carry NCBI's GeneID to Ensembl by NCBI's links, else by the committee's). The own
scopes (`every_unit`, `added_2021_on`) are written for the other routes alone.

Writes `scores/<label>/lines.tsv.gz` (one row per unit: its columns, each route's answer, place and NCBI outcome),
`rates.tsv`, `paired.tsv`, `years.tsv`, `chance.tsv`, `papers.tsv`, `tiers.tsv`. The rows of the sealed routes (and of
every route compared with them) on the sealed half and both lie in the sealed twins `rates_sealed.tsv`,
`paired_sealed.tsv`, `years_sealed.tsv`, `chance_sealed.tsv`, `papers_sealed.tsv` and `tiers_sealed.tsv`
(`experiments/sealed_twin.py`).
"""
import argparse
import bisect
import collections
import datetime
import gzip
import os

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments import sealed_twin as ST
from idtrack_reproducibility.experiments import unit_bootstrap as UB
from idtrack_reproducibility.experiments.uc_gwas import answers as A
from idtrack_reproducibility.experiments.uc_gwas import paths as P
from idtrack_reproducibility.experiments.uc_gwas import routes as R

MB = 1_000_000
N_BOOT, SEED = 1000, 20261130
EXPERIMENT = "uc_gwas"
IDTRACK = A.ROUTES
OTHER = R.ROUTES
ALL_ROUTES = OTHER + IDTRACK
NCBI_DEPENDENT = ("ncbi_today", "loc_ncbi")
PLACE = ("on", "nearest", "near", "far", "tie", "none", "no_place")
COMPARE = [("idtrack_date", "composite"), ("idtrack_none", "composite"), ("idtrack_self", "composite"),
           ("idtrack_date_recorded", "composite"), ("idtrack_date", "committee"), ("idtrack_date", "release_aware"),
           ("idtrack_date", "archive_nearest"), ("idtrack_date", "composite_alive"), ("idtrack_date", "idtrack_date_recorded"),
           ("idtrack_date", "idtrack_none"), ("composite", "committee")]


class Genes:
    """The spans of the target's genes of the primary assembly, per chromosome, for distances and the nearest gene."""

    def __init__(self, genes=None):
        if genes is None:
            from idtrack_reproducibility.harness import harness_lib as H
            genes = {g: (r["seqname"], int(r["start"]), int(r["end"])) for g, r in
                     H.gtf_genes(P.ORG, P.TARGET, "primary").items()}
        self.span = genes
        by = collections.defaultdict(list)
        for g, (c, a, b) in genes.items():
            by[c].append((a, b, g))
        self.arr = {c: (np.array([x[0] for x in v]), np.array([x[1] for x in v])) for c, v in by.items()}
        self._nearest = {}

    def distance(self, g, c, p):
        s = self.span.get(g)
        if s is None or s[0] != c:
            return None
        return max(s[1] - p, p - s[2], 0)

    def nearest(self, c, p):
        """The distance of the nearest gene of the target to a position (0 inside a gene)."""
        k = (c, p)
        if k not in self._nearest:
            a = self.arr.get(c)
            self._nearest[k] = None if a is None else int(np.maximum(np.maximum(a[0] - p, p - a[1]), 0).min())
        return self._nearest[k]


def positions(text):
    out = []
    for x in text.split("|"):
        c, p = x.rsplit(":", 1)
        out.append((c, int(p)))
    return out


def place(answer, pos, genes):
    """(outcome, tie_any_1mb) of one answer at a unit's positions."""
    if not answer:
        return "none", 0
    placed = [g for g in answer if g in genes.span]
    if not placed:
        return "no_place", 0
    best = {}
    for g in placed:
        ds = [(genes.distance(g, c, p), genes.nearest(c, p)) for c, p in pos]
        ds = [(d, n) for d, n in ds if d is not None]
        if not ds:
            best[g] = "far"
        elif any(d == 0 for d, _ in ds):
            best[g] = "on"
        elif any(d <= n for d, n in ds):
            best[g] = "nearest"
        elif any(d <= MB for d, _ in ds):
            best[g] = "near"
        else:
            best[g] = "far"
    if len(answer) > 1:
        return "tie", int(any(v != "far" for v in best.values()))
    return best[placed[0]], int(best[placed[0]] != "far")


class NcbiDated:
    """NCBI's official symbols at a date: string -> GeneIDs, from the dated packages of the authority_record tables."""

    def __init__(self, record):
        self.pkg = sorted(line.split("\t")[0] for line in open(P.authority_tables("ncbi_packages_homo_sapiens.tsv"))
                          .read().splitlines()[1:])
        self.periods = collections.defaultdict(list)
        with gzip.open(P.authority_tables("ncbi_symbols_homo_sapiens.tsv.gz"), "rt") as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[2] == "symbol":
                    self.periods[f[0]].append((f[3], f[4], f[1]))
        self.record = record

    def package_at(self, date):
        i = bisect.bisect_right(self.pkg, date)
        return self.pkg[max(i - 1, 0)]

    def truth(self, s, date):
        """(Ensembl genes of the target or None, how)."""
        p = self.package_at(date or self.pkg[-1])
        ids = {g for a, b, g in self.periods.get(s, ()) if a <= p <= b}
        if len(ids) != 1:
            return None, "not_official" if not ids else "several"
        g, how = self.record.ncbi.carry(next(iter(ids)))
        if not g:
            return None, how
        e = self.record.links(g)
        return (e or None), (how if e else "no_ensembl")


def ncbi_outcome(answer, truth):
    if truth is None:
        return "undecided"
    if not answer:
        return "none"
    if len(answer) > 1:
        return "tie"
    return "right" if next(iter(answer)) in truth else "wrong"


def _read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def answers_of(version):
    """{route: {(string, release or ''): frozenset of genes}} and {route: {(string, release): how}}."""
    ans, how = collections.defaultdict(dict), collections.defaultdict(dict)
    r = _read(P.routes("answers.tsv.gz"))
    for route, s, rel, a, h in zip(r["route"], r["string"], r["release"], r["answer"], r["how"]):
        ans[route][(s, rel)] = frozenset(x for x in a.split("|") if x)
        how[route][(s, rel)] = h
    i = _read(P.answers(version, "answers.tsv.gz"))
    for route, s, rel, best, st, br, m in zip(i["route"], i["string"], i["release"], i["best"], i["status"], i["bridges"],
                                              i["match"]):
        ans[route][(s, rel)] = frozenset(x for x in best.split("|") if x)
        how[route][(s, rel)] = f"{st}:{m}:b{br}"
    return ans, how


def lines(version):
    units = _read(P.tables("units.tsv.gz"))
    genes = Genes()
    at_target = set(genes.span)
    com = R.Committee(at_target | _all_target())
    rec = R.NcbiRecord(com)
    nd = NcbiDated(rec)
    ans, how = answers_of(version)
    self_rel = {}
    sd = _read(P.answers(version, "self_dating.tsv.gz"))
    for pm, rr in zip(sd["pmid"], sd["release_read"]):
        self_rel[pm] = rr
    rows = []
    for u in units.itertuples(index=False):
        pos = positions(u.positions)
        truth, thow = nd.truth(u.string, u.date)
        row = u._asdict()
        row["ncbi_truth"] = "|".join(sorted(truth)) if truth else ""
        row["ncbi_truth_how"] = thow
        for route in ALL_ROUTES:
            key = (u.string, "" if route in R.SYMBOL_ROUTES or route == "idtrack_none" else
                   self_rel.get(u.pmid, "") if route == "idtrack_self" else u.release_at_date)
            a = ans[route].get(key, frozenset())
            pl, tie1 = place(a, pos, genes)
            row[route] = "|".join(sorted(a))
            row[f"{route}_how"] = how[route].get(key, "")
            row[f"{route}_place"] = pl
            row[f"{route}_tie_1mb"] = tie1
            row[f"{route}_ncbi"] = ncbi_outcome(a, truth)
        rows.append(row)
    df = pd.DataFrame(rows)
    os.makedirs(P.scores(version), exist_ok=True)
    df.to_csv(P.scores(version, "lines.tsv.gz"), sep="\t", index=False)
    return df


def _all_target():
    from idtrack_reproducibility.harness import harness_lib as H
    return set(H.gtf_genes(P.ORG, P.TARGET) or {})


def flags(df, route):
    pl = df[f"{route}_place"]
    return dict(right_on=(pl == "on"), right_nearest=pl.isin(("on", "nearest")), right_1mb=pl.isin(("on", "nearest", "near")),
                far=(pl == "far"), tie=(pl == "tie"), none=(pl == "none"), no_place=(pl == "no_place"),
                ncbi_right=(df[f"{route}_ncbi"] == "right"), ncbi_wrong=(df[f"{route}_ncbi"] == "wrong"),
                ncbi_judged=(df[f"{route}_ncbi"] != "undecided"))


def subsets(df):
    yield "all", df
    yield "changed", df[df["changed"] == "1"]
    yield "approved", df[df["changed"] == "0"]
    for k, d in df[df["changed"] == "1"].groupby("kind"):
        yield f"changed_kind_{k}", d


def rate_rows(df, route, scope, left=0):
    out = []
    for name, d in subsets(df):
        n = len(d)
        f = flags(d, route)
        rec = dict(route=route, scope=scope, subset=name, units=n, papers=d["pmid"].nunique(),
                   judged_units=ST.judged(d, "pmid"), seen_left_out=left)
        places = ("right_on", "right_nearest", "right_1mb", "far", "tie", "none", "no_place")
        ci = UB.share_intervals(d["pmid"], {k: f[k] for k in places}, n=N_BOOT, seed=SEED)
        for k in places:
            c = int(f[k].sum())
            rec[k], rec[f"{k}_share"], rec[f"{k}_lo"], rec[f"{k}_hi"] = c, c / n if n else float("nan"), *ci[k]
        j = int(f["ncbi_judged"].sum())
        ci = UB.share_intervals(d["pmid"], {k: f[k] for k in ("ncbi_right", "ncbi_wrong")}, f["ncbi_judged"],
                                n=N_BOOT, seed=SEED)
        for k in ("ncbi_right", "ncbi_wrong"):
            c = int(f[k].sum())
            rec[k], rec[f"{k}_share"], rec[f"{k}_lo"], rec[f"{k}_hi"] = c, c / j if j else float("nan"), *ci[k]
        rec["ncbi_judged"] = j
        rec["ncbi_independent"] = int(route not in NCBI_DEPENDENT and route not in ("composite", "composite_alive"))
        out.append(rec)
    return out


def boot_diff(d, a, b, flag, seed=SEED, n=N_BOOT):
    """The difference of a flag's share between routes a and b on the units d, with a bootstrap over papers."""
    fa, fb = flags(d, a)[flag].to_numpy(int), flags(d, b)[flag].to_numpy(int)
    papers, idx = np.unique(d["pmid"].to_numpy(), return_inverse=True)
    sa, sb, cnt = (np.bincount(idx, weights=x, minlength=len(papers)) for x in (fa, fb, np.ones_like(fa)))
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(n):
        k = rng.integers(0, len(papers), len(papers))
        draws.append((sa[k].sum() - sb[k].sum()) / cnt[k].sum())
    return (fa.sum() - fb.sum()) / len(d), float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5))


def paired(df):
    out = []
    for name, d in subsets(df):
        if not len(d):
            continue
        for a, b in COMPARE:
            fa, fb = flags(d, a), flags(d, b)
            rec = dict(a=a, b=b, subset=name, units=len(d), papers=d["pmid"].nunique())
            for flag in ("right_1mb", "right_nearest", "right_on", "ncbi_right"):
                rec[f"{flag}_both"] = int((fa[flag] & fb[flag]).sum())
                rec[f"{flag}_a_only"] = int((fa[flag] & ~fb[flag]).sum())
                rec[f"{flag}_b_only"] = int((~fa[flag] & fb[flag]).sum())
                rec[f"{flag}_a_only_papers"] = d.loc[fa[flag] & ~fb[flag], "pmid"].nunique()
                rec[f"{flag}_b_only_papers"] = d.loc[~fa[flag] & fb[flag], "pmid"].nunique()
            for flag in ("right_1mb", "right_nearest"):
                rec[f"{flag}_diff"], rec[f"{flag}_diff_lo"], rec[f"{flag}_diff_hi"] = boot_diff(d, a, b, flag)
            # harm of a against b: a's single answer is far from the variant (or wrong by NCBI) where b was right or silent
            rec["harm_far"] = int((fa["far"] & (fb["right_1mb"] | fb["none"])).sum())
            rec["harm_ncbi"] = int((fa["ncbi_wrong"] & (fb["ncbi_right"] | flags(d, b)["none"])).sum())
            rec["harm_far_b"] = int((fb["far"] & (fa["right_1mb"] | fa["none"])).sum())
            rec["harm_ncbi_b"] = int((fb["ncbi_wrong"] & (fa["ncbi_right"] | fa["none"])).sum())
            out.append(rec)
    return out


def years(df, routes, left=0):
    """Per year of publication, route and truth, on the changed units: the share right with its 95 % interval from a
    bootstrap over the year's papers (`rate_rows`), the year's papers (its judged units) and the papers of the half left
    out as seen."""
    out = []
    d = df[df["changed"] == "1"]
    for y, dy in d.groupby("year"):
        papers = ST.judged(dy, "pmid")
        for route in routes:
            f = flags(dy, route)
            ci = UB.share_intervals(dy["pmid"], {k: f[k] for k in ("right_1mb", "right_nearest")}, n=N_BOOT,
                                    seed=SEED)
            for k in ("right_1mb", "right_nearest"):
                c, n = int(f[k].sum()), len(dy)
                lo, hi = ci[k]
                out.append(dict(year=y, route=route, truth=k, units=n, right=c, share=c / n, lo=lo, hi=hi,
                                papers=papers, seen_left_out=left))
    return out


def chance(df, routes, seed=SEED):
    """Each route's answers given to the changed units in a shuffled order, placed by the same rule."""
    genes = Genes()
    d = df[df["changed"] == "1"]
    pos = [positions(p) for p in d["positions"]]
    rng = np.random.default_rng(seed)
    out = []
    for route in routes:
        a = [frozenset(x for x in s.split("|") if x) for s in d[route]]
        perm = rng.permutation(len(a))
        res = collections.Counter(place(a[perm[i]], pos[i], genes)[0] for i in range(len(a)))
        n = len(a) or float("nan")
        out.append(dict(route=route, units=len(a), on=res["on"] / n, nearest=(res["on"] + res["nearest"]) / n,
                        within_1mb=(res["on"] + res["nearest"] + res["near"]) / n))
    return out


def papers_table(df, routes, left=0):
    """Per subset (`subsets`) and route: the papers, those whose every unit the route places within 1 Mb, and those
    whose every unit it answers (one gene or several, placed or not), with the papers of the half left out as seen."""
    out = []
    for name, d in subsets(df):
        if not len(d):
            continue
        for route in routes:
            within = flags(d, route)["right_1mb"].groupby(d["pmid"]).all()
            answered = (d[f"{route}_place"] != "none").groupby(d["pmid"]).all()
            out.append(dict(route=route, subset=name, papers=len(within), every_unit_within_1mb=int(within.sum()),
                            every_unit_answered=int(answered.sum()), seen_left_out=left))
    return out


TALLIED = ("release_aware", "archive_nearest", "composite")
"""The routes whose step or tier that answered each unit is tallied (`tiers`)."""


def tally(df, route):
    """The units of `df` by the step or tier of `route` that answered them (its `how`; the release of
    `archive_nearest` left out)."""
    c = collections.Counter(h.split(":", 1)[1] if route == "archive_nearest" and h.startswith("r") else h
                            for h in df[f"{route}_how"])
    return [dict(route=route, how=k, units=v) for k, v in c.most_common()]


def tiers(df, scopes):
    """The tally of each route of `TALLIED` for the three halves (`scopes`: `halves`) and, for a route that is not
    sealed, over every unit (`every_unit`)."""
    out = [dict(scope="every_unit", **r, seen_left_out=0) for route in TALLIED if not sealed(route)
           for r in tally(df, route)]
    for scope, d, left in scopes:
        out += [dict(scope=scope, **r, seen_left_out=left) for route in TALLIED for r in tally(d, route)]
    return out


def halves(df):
    """[(scope, its units, papers left out as seen)] by `fold.halves` over the papers: a unit held out (sealed by its
    paper, or of the later part of the catalogue) is of the sealed half."""
    return ST.frame_halves(df.assign(half=np.where(df["held_out"] == "1", "sealed", "open")), EXPERIMENT, "pmid",
                           "half")


def summaries(df):
    """{name of the table: its rows} of every summary, for the three halves and the own scopes of the routes that are
    not sealed."""
    rates, pairs, by_year, by_chance, by_paper = [], [], [], [], []
    for route in OTHER:
        if sealed(route):
            continue
        rates += rate_rows(df, route, "every_unit")
        rates += rate_rows(df[df["part"] == "added_2021_on"], route, "added_2021_on")
    scopes = halves(df)
    for scope, d, left in scopes:
        for route in ALL_ROUTES:
            rates += rate_rows(d, route, scope, left)
        pairs += [dict(scope=scope, **r) for r in paired(d)]
        by_year += [dict(scope=scope, **r) for r in years(d, ("exact", "committee", "release_aware", "composite",
                                                               "idtrack_date", "idtrack_none", "idtrack_self"), left)]
        by_chance += [dict(scope=scope, **r) for r in chance(d, ("committee", "composite", "idtrack_date",
                                                                  "idtrack_none"))]
        by_paper += [dict(scope=scope, **r) for r in papers_table(d, ALL_ROUTES, left)]
    return dict(rates=pd.DataFrame(rates), paired=pd.DataFrame(pairs), years=pd.DataFrame(by_year),
                chance=pd.DataFrame(by_chance), papers=pd.DataFrame(by_paper), tiers=pd.DataFrame(tiers(df, scopes)))


OWN_SCOPES = ("every_unit", "added_2021_on")
"""The scopes of the routes that are not sealed, beside the fold's halves: every unit, and the later part of the
catalogue apart."""


def sealed(route):
    """Whether the rows of `route` on held-out units lie in the sealed twins: it is IDTrack's or composed
    (`experiments/composed.py`, `routes.ROUTE_SOURCES`)."""
    return CO.sealed(R.ROUTE_SOURCES, route)


def sealed_rows(table):
    """Per row of a summary: whether it rests on a sealed route (its route, or either route of a pair)."""
    if "route" in table.columns:
        return table["route"].map(sealed).astype(bool)
    return (table["a"].map(sealed) | table["b"].map(sealed)).astype(bool)


def write_summaries(tables, out):
    """Each summary as its published file and its sealed twin (`experiments/sealed_twin.py`)."""
    for name, t in tables.items():
        kw = {} if name in ("papers", "tiers") else {"float_format": "%.6g"}
        ST.write_pair(t, os.path.join(out, f"{name}.tsv"), sealed_rows(t),
                      lambda d, p, kw=kw: d.to_csv(p, sep="\t", index=False, **kw), half="scope",
                      organism=P.ORG, own_scope=OWN_SCOPES)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", required=True)
    a = ap.parse_args(argv)
    df = lines(a.version)
    out = P.scores(a.version)
    write_summaries(summaries(df), out)
    print(len(df), "units;", int((df["held_out"] == "0").sum()), "open")


if __name__ == "__main__":
    main()
