"""Score every route on every unit, from the store alone.

Usage: python -m idtrack_reproducibility.experiments.knowledge.score --version <label>

**One rule scores one answer.** Every route's answer is read as a set of committee genes (HGNC ids of today): a
returned symbol through today's approved symbols (an answer that is no approved symbol of today is no gene); an
Ensembl gene id through the committee's own Ensembl column (`ensembl_gene_id`) of its quarterly file dated first
after the target release (`paths.hgnc_target_name`), so that the column names the target's genes (today's file names
some genes by ids made after it). `approved_at_target` marks the units whose symbol the committee already approved for
its gene then: a symbol approved after the target cannot be read at the target by any route that reads Ensembl. Against
the
unit's truth (one HGNC id), the outcome is `right` (the set is the truth), `tie_right` (several, the truth among
them), `wrong` (one or several, the truth not among them), `none` (no gene), `undecided` (the truth cannot be carried
to today; for a route answering Ensembl ids also when the truth has no Ensembl id in the committee's file, or one that
is no gene of the target release).
`restored`: the route is right where exact matching is not. `harm`: the route is wrong where exact matching was right
or answered nothing.

**Routes**: `exact` (the symbol as written against today's approved symbols), `upper` (without letter case),
`hgnchelper`, `limma_table` (`alias2SymbolTable`), `limma_all` (`alias2Symbol`: every symbol), `seurat_today`,
`seurat_2019`, `committee` (HGNC's own order: approved, previous, alias; the Multi-Symbol Checker's), `two_line`
(exact, else HGNChelper's suggestion), `release_aware` (the baseline), and IDTrack's `idtrack_none`, `idtrack_date`,
`idtrack_date_recorded`. Routes that read the committee's table are judged by it too: `committee` is listed for what
the record says, not as an independent result.

**The fold**: every unit carries `fold` (`experiments/fold.py`, of its truth's HGNC id, else its second identifier).
Every route's rates are written for the open half, the sealed half and both (`fold.halves`; column `fold`), each row
with its judged units and the units left out of the sealed half as seen (`seen_left_out`).

**Two denominators.** A route's own rows (`stratum_kind` `all`, `cls`, `pub_stratum`, `year`) are of the units it
decides:
a symbol route decides every unit with a truth, a route answering Ensembl ids only those whose truth has an Ensembl
id of the target in the committee's file, so the two kinds of route have different denominators there, and these
rows compare no route with another. The rows of `stratum_kind` `common` are of the units every route decides
(`decided_by_all`), the same units for every route; every comparison of IDTrack's routes or the baseline with a
symbol route reads them, or the paired differences on them (`paired`). Every row counts the half's rows it leaves
out as undecided (`undecided_left_out`).

**Years.** A collection whose entries carry the year of what each cites (`carries_years`: more than one year among
its entries' dates) is rated by bands of that year too (`stratum_kind` `year`, `year_band`: `until_2010`,
`2011_2015`, `since_2016`, `no_year`). A unit of the fold gives such a band many entries, so the intervals of these
rows are the bootstrap over the units, each drawn with all its rows (`unit_bootstrap.share_intervals`, seeded); the
column `interval` says which interval a row carries (`bootstrap_units`, else `wilson_rows`).

Writes `scores/<label>/lines.tsv.gz` (one row per unit: its class, fold, publications, each route's answer and
outcome), `scores/<label>/rates.tsv` (per collection, route, half and stratum: counts and shares with intervals,
Wilson's over rows and for the rows of `year` the bootstrap over units, and a bootstrap over symbols for the harm and
restored shares of the rows `all` and `common`) and `scores/<label>/paired.tsv`
(per collection and half, on the units every route decides: each of IDTrack's routes and the baseline against each
symbol route, the rows right by each and by one only, the paired differences of the right and harm shares with a
bootstrap over symbols). The rows of IDTrack's routes and of the composed `two_line` (`ROUTE_SOURCES`,
`experiments/composed.py`) on the sealed half and both, with those of every route compared with them, lie in the
sealed twins `rates_sealed.tsv` and `paired_sealed.tsv` (`experiments/sealed_twin.py`); the published files hold the
rest.
"""
import argparse
import collections
import gzip
import os

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as ST
from idtrack_reproducibility.experiments import unit_bootstrap as UB
from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.knowledge import paths as P
from idtrack_reproducibility.harness.harness_lib import wilson
from idtrack_reproducibility.target import TARGET

SYMBOL_ROUTES = ("exact", "upper", "hgnchelper", "limma_table", "limma_all", "seurat_today", "seurat_2019", "committee",
                 "two_line")
ENSEMBL_ROUTES = ("release_aware", "idtrack_none", "idtrack_date", "idtrack_date_recorded")
IDTRACK = ("idtrack_none", "idtrack_date", "idtrack_date_recorded")
ROUTES = SYMBOL_ROUTES + ENSEMBL_ROUTES
# The sources each route reads, in the order it tries them (`experiments/composed.py`); IDTrack's routes are
# IDTrack's by name. `truth` is genefu's own join of the signatures (`signatures.py`).
ROUTE_SOURCES = {"exact": ("committee",), "upper": ("committee",), "hgnchelper": ("hgnchelper",),
                 "limma_table": ("limma",), "limma_all": ("limma",), "seurat_today": ("seurat",),
                 "seurat_2019": ("seurat",), "committee": ("committee",), "two_line": ("committee", "hgnchelper"),
                 "release_aware": ("ensembl",), "truth": ("genefu",)}
N_BOOT, SEED = 1000, 20261130
EXPERIMENT = "knowledge"
ORGANISM = "homo_sapiens"
UNTIL, SINCE = 2010, 2016
"""The bands of the year an entry cites (`stratum_kind` `year`): until `UNTIL`, the years between, since `SINCE`."""


def year_band(date):
    """The band of an entry's year (`date` begins with it): `until_2010`, `2011_2015`, `since_2016` (`UNTIL`, `SINCE`),
    or `no_year` for an entry without a date."""
    y = str(date)[:4]
    if not y.isdigit():
        return "no_year"
    y = int(y)
    return f"until_{UNTIL}" if y <= UNTIL else f"since_{SINCE}" if y >= SINCE else f"{UNTIL + 1}_{SINCE - 1}"


def carries_years(d):
    """Whether a collection's entries carry the year of what each cites: more than one year among their dates (a
    collection dated once, by its version or its one publication, carries none)."""
    return "date" in d.columns and d["date"].astype(str).str[:4].loc[lambda x: x.str.isdigit()].nunique() > 1


def unit_of(df):
    """The fold's unit of each row: the truth's committee identifier, else the entry's second identifier."""
    return df["truth"].where(df["truth"] != "", df["second"])


def _read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def symbol_answers(hg):
    """{route: {symbol: tuple of returned symbols}} of the symbol routes."""
    r = _read(P.updaters("r_tools.tsv.gz")).set_index("symbol")
    s = _read(P.updaters("seurat_rules.tsv.gz")).set_index("symbol")
    org_sym = set(_read(P.updaters("org_hs_symbol.tsv.gz"))["symbol"])
    al = _read(P.updaters("org_hs_alias.tsv.gz"))
    alias = collections.defaultdict(set)
    for a, b in zip(al["alias_symbol"], al["symbol"]):
        alias[a].add(b)
    out = collections.defaultdict(dict)
    for sym in r.index:
        h = tuple(x.strip() for x in r.at[sym, "hgnchelper"].split("///") if x.strip())
        out["hgnchelper"][sym] = h
        out["limma_table"][sym] = (r.at[sym, "limma_table"],) if r.at[sym, "limma_table"] else ()
        out["limma_all"][sym] = (sym,) if sym in org_sym else tuple(sorted(alias.get(sym, ())))
        out["seurat_today"][sym] = (s.at[sym, "seurat_today"],)
        out["seurat_2019"][sym] = (s.at[sym, "seurat_2019"],)
        out["exact"][sym] = (sym,)
        out["upper"][sym] = (sym,)
        ids, _ = hg.authority(sym)
        out["committee"][sym] = tuple(sorted(hg.symbol[i] for i in ids))
        out["two_line"][sym] = (sym,) if sym in hg.approved else h
    return out


def to_hgnc_symbols(answer, hg, upper=False):
    got = set()
    for a in answer:
        if upper:
            got |= hg.approved_upper.get(a.upper(), set())
        elif a in hg.approved:
            got.add(hg.approved[a])
    return got


def ensembl_answers():
    """{route: {(symbol, release): tuple of Ensembl ids}}; idtrack_none keyed by (symbol, None)."""
    out = collections.defaultdict(dict)
    b = _read(P.updaters("release_aware.tsv.gz"))
    for s, r, best in zip(b["symbol"], b["from_release"], b["best"]):
        out["release_aware"][(s, int(r))] = tuple(x for x in best.split("|") if x)
    return out


def outcome(got, truth):
    if truth is None:
        return "undecided"
    if not got:
        return "none"
    if truth in got:
        return "right" if len(got) == 1 else "tie_right"
    return "wrong"


def hgnc_target():
    return N.Hgnc(P.hgnc_target_path())


def lines(version):
    from idtrack_reproducibility.harness import harness_lib as H

    hg, h_target = N.Hgnc(), hgnc_target()
    at_target = set(H.gtf_genes("homo_sapiens", TARGET) or {})
    pubs = N.publications()
    e = _read(P.tables("entries.tsv.gz"))
    sym = symbol_answers(hg)
    ens = ensembl_answers()
    ans = _read(P.answers(version, "answers.tsv.gz"))
    idt = {}
    for route, s, r, best in zip(ans["route"], ans["symbol"], ans["from_release"], ans["best"]):
        idt[(route, s, int(r) if r else None)] = tuple(x for x in best.split("|") if x)
    rows = []
    for u in e.itertuples(index=False):
        truth = u.truth or None
        truth_ens = h_target.ensembl.get(truth) if truth else None
        if truth_ens not in at_target:
            truth_ens = None  # the committee's Ensembl id of the gene is no gene of the target: no Ensembl route is judged
        cls = N.classify(u.symbol, truth, hg)
        other = hg.synonym_of_other(u.symbol)
        k = pubs.get(hg.entrez.get(truth)) if truth else None
        row = dict(collection=u.collection, symbol=u.symbol, second=u.second, date=u.date,
                   release_at_date=u.release_at_date, truth=u.truth, truth_how=u.truth_how, uniprot_vote=u.uniprot_vote,
                   n_lists=u.n_lists, fold=FO.fold(u.truth or u.second), cls=cls,
                   approved_at_target=int(bool(truth) and h_target.approved.get(u.symbol) == truth),
                   exposed=int(cls == "current" and bool(other)),
                   other_genes="|".join(sorted(hg.symbol[h] for h in other)),
                   pubs="" if k is None else k, pub_stratum=N.pub_stratum(k) if truth else "unknown")
        rel = int(u.release_at_date)
        for route in ROUTES:
            if route in SYMBOL_ROUTES:
                a = sym[route].get(u.symbol, ())
                got = to_hgnc_symbols(a, hg, upper=(route == "upper"))
                if route == "upper":
                    a = tuple(sorted(hg.symbol[h] for h in got))
                out = outcome(got, truth)
            else:
                if route == "release_aware":
                    a = ens["release_aware"].get((u.symbol, rel), ())
                elif route == "idtrack_none":
                    a = idt.get(("idtrack_none", u.symbol, None), ())
                else:
                    a = idt.get((route, u.symbol, rel), ())
                got = {h_target.by_ensembl.get(x, "ENS:" + x) for x in a}
                out = "undecided" if truth is not None and not truth_ens else outcome(got, truth)
            row[f"{route}_answer"] = "|".join(a)
            row[f"{route}_out"] = out
        rows.append(row)
    df = pd.DataFrame(rows)
    for route in ROUTES:
        ex, ro = df["exact_out"], df[f"{route}_out"]
        df[f"{route}_restored"] = ((ex != "right") & (ro == "right") & (ro != "undecided")).astype(int)
        df[f"{route}_harm"] = (ex.isin(["right", "none"]) & (ro == "wrong")).astype(int)
    os.makedirs(P.scores(version), exist_ok=True)
    df.to_csv(P.scores(version, "lines.tsv.gz"), sep="\t", index=False)
    return df


def boot(df, flag, cluster="symbol", seed=SEED, n=N_BOOT):
    """95 % interval of the share of `flag` by a bootstrap over clusters."""
    g = df.groupby(cluster)[flag].agg(["sum", "count"])
    k, m = g["sum"].to_numpy(float), g["count"].to_numpy(float)
    rng = np.random.default_rng(seed)
    w = rng.multinomial(len(g), np.full(len(g), 1 / len(g)), size=n)
    sh = (w @ k) / (w @ m)
    return float(np.quantile(sh, 0.025)), float(np.quantile(sh, 0.975))


def rates(df, version=None):
    """Per collection, route, half (`fold.halves`) and stratum: the counts and shares of the judged units; written,
    with `version`, as `rates.tsv` and its sealed twin. Two kinds of rows (module docstring, "Two denominators"):
    each route's own judged units (`stratum_kind` `all`, `cls`, `pub_stratum`), and the units every route decides
    (`stratum_kind` `common`); `undecided_left_out` counts the half's rows left out as undecided."""
    df = df.assign(unit=unit_of(df))
    out = []
    for coll, d0 in df.groupby("collection"):
        common = d0[decided_by_all(d0)]
        rows_of = {half: len(d) for half, d, _ in ST.frame_halves(d0, EXPERIMENT, "unit", "fold")}
        years = carries_years(d0)
        for route in ROUTES:
            judged_rows = d0[d0[f"{route}_out"] != "undecided"]
            parts = [(half, d, left, (("all", [("all", d)]), ("cls", list(d.groupby("cls"))),
                                      ("pub_stratum", list(d.groupby("pub_stratum"))))
                      + ((("year", list(d.groupby(d["date"].map(year_band)))),) if years else ()))
                     for half, d, left in ST.frame_halves(judged_rows, EXPERIMENT, "unit", "fold")]
            parts += [(half, d, left, (("common", [("all", d)]),))
                      for half, d, left in ST.frame_halves(common, EXPERIMENT, "unit", "fold")]
            for half, d, left, kinds in parts:
                for stratum_kind, strata in kinds:
                    for st, ds in strata:
                        m = len(ds)
                        if not m:
                            continue
                        rec = dict(collection=coll, route=route, fold=half, stratum_kind=stratum_kind, stratum=st,
                                   n=m, judged_units=ST.judged(ds, "unit"), seen_left_out=left,
                                   undecided_left_out=rows_of[half] - len(d),
                                   interval="bootstrap_units" if stratum_kind == "year" else "wilson_rows")
                        flags = {o: (ds[f"{route}_out"] == o).to_numpy(int) for o in ("right", "tie_right", "wrong",
                                                                                       "none")}
                        flags |= {f: ds[f"{route}_{f}"].to_numpy(int) for f in ("restored", "harm")}
                        over_units = UB.share_intervals(ds["unit"].astype(str).to_numpy(), flags, n=N_BOOT,
                                                        seed=SEED) if stratum_kind == "year" else None
                        for o, x in flags.items():
                            c = int(x.sum())
                            lo, hi = over_units[o] if over_units else wilson(c, m)
                            rec[o], rec[f"{o}_share"], rec[f"{o}_lo"], rec[f"{o}_hi"] = c, c / m, lo, hi
                        if stratum_kind in ("all", "common") and m > 1:
                            for f in ("harm", "restored"):
                                rec[f"{f}_boot_lo"], rec[f"{f}_boot_hi"] = boot(ds, f"{route}_{f}")
                        out.append(rec)
    r = pd.DataFrame(out)
    if version is not None:
        write_halves(r, P.scores(version, "rates.tsv"))
    return r


def decided_by_all(d):
    """Per row: whether every route decides it (no route's outcome is `undecided`)."""
    return (d[[f"{route}_out" for route in ROUTES]] != "undecided").all(axis=1)


def draws(df, cluster="symbol", seed=SEED, n=N_BOOT):
    """(each row's cluster, the rows per cluster, the bootstrap's weights: `n` draws of the clusters with replacement)
    of a frame, drawn once and shared by every pair of routes compared on its rows (`boot_diff`)."""
    codes, uniq = pd.factorize(df[cluster])
    m = np.bincount(codes, minlength=len(uniq)).astype(float)
    rng = np.random.default_rng(seed)
    return codes, m, rng.multinomial(len(uniq), np.full(len(uniq), 1 / len(uniq)), size=n)


def boot_diff(drawn, a, b):
    """95 % interval of the paired difference of the shares of the 0/1 arrays `a` and `b` (one value per row) by the
    bootstrap over clusters `drawn` (`draws`)."""
    codes, m, w = drawn
    k = np.bincount(codes, weights=np.asarray(a, float) - np.asarray(b, float), minlength=len(m))
    sh = (w @ k) / (w @ m)
    return float(np.quantile(sh, 0.025)), float(np.quantile(sh, 0.975))


def paired(df, version=None):
    """Per collection and half, on the units every route decides (`decided_by_all`): each of IDTrack's routes and
    the baseline (`route`) against each symbol route (`against`), paired on the same rows: the rows each gets right
    and those only one gets right, the difference of the right shares and of the harm shares (route minus against)
    with a bootstrap over symbols, one set of draws per collection and half; written, with `version`, as
    `paired.tsv` and its sealed twin."""
    df = df.assign(unit=unit_of(df))
    out = []
    for coll, d0 in df.groupby("collection"):
        rows_of = {half: len(d) for half, d, _ in ST.frame_halves(d0, EXPERIMENT, "unit", "fold")}
        for half, d, left in ST.frame_halves(d0[decided_by_all(d0)], EXPERIMENT, "unit", "fold"):
            m = len(d)
            if not m:
                continue
            drawn = draws(d) if m > 1 else None
            for a in ENSEMBL_ROUTES:
                for b in SYMBOL_ROUTES:
                    ra = (d[f"{a}_out"] == "right").to_numpy(int)
                    rb = (d[f"{b}_out"] == "right").to_numpy(int)
                    ha, hb = d[f"{a}_harm"].to_numpy(int), d[f"{b}_harm"].to_numpy(int)
                    rec = dict(collection=coll, route=a, against=b, fold=half, n=m, judged_units=ST.judged(d, "unit"),
                               seen_left_out=left, undecided_left_out=rows_of[half] - m,
                               a_right=int(ra.sum()), b_right=int(rb.sum()), a_only=int(((ra == 1) & (rb == 0)).sum()),
                               b_only=int(((ra == 0) & (rb == 1)).sum()), right_diff=(ra.sum() - rb.sum()) / m,
                               a_harm=int(ha.sum()), b_harm=int(hb.sum()), harm_diff=(ha.sum() - hb.sum()) / m)
                    if drawn is not None:
                        rec["right_diff_lo"], rec["right_diff_hi"] = boot_diff(drawn, ra, rb)
                        rec["harm_diff_lo"], rec["harm_diff_hi"] = boot_diff(drawn, ha, hb)
                    out.append(rec)
    p = pd.DataFrame(out)
    if version is not None:
        write_halves(p, P.scores(version, "paired.tsv"))
    return p


def sealed(route):
    """Whether the held-out rows of `route` are sealed: IDTrack's routes and the composed ones (`composed.sealed`)."""
    return CO.sealed(ROUTE_SOURCES, route)


def write_halves(r, path, float_format="%.6g", half="fold"):
    """The published file and its sealed twin of a table with a column `route` (and, in a paired table, `against`)
    and a column of the half (one organism): a held-out row is sealed where any route it names is (`sealed`)."""
    names = [c for c in ("route", "against") if c in r.columns]
    rows = pd.Series([CO.sealed_any(ROUTE_SOURCES, *t) for t in r[names].itertuples(index=False)], index=r.index,
                     dtype=bool) if len(r) else pd.Series([], index=r.index, dtype=bool)
    return ST.write_pair(r, path, rows, lambda d, p: d.to_csv(p, sep="\t", index=False, float_format=float_format),
                         half=half, organism=ORGANISM)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", required=True)
    a = ap.parse_args(argv)
    df = lines(a.version)
    rates(df, a.version)
    paired(df, a.version)
    print(len(df), "units scored")


if __name__ == "__main__":
    main()
