"""Score the routes against the truth by expression (docs/experiments/expression_twice.md, "Scoring").

    python -m idtrack_reproducibility.experiments.expression_twice.score [--idtrack <version>] [--boot 2000]
    python -m idtrack_reproducibility.experiments.expression_twice.score --mapping

Reads `prepared/`, `fingerprints/` and `routes/`; writes, in `<experiments>/expression_twice/score/` (the parts that
hold IDTrack's answers in `score/idtrack-<version>/`; `--mapping` writes `mapping_score.tsv` alone):

- `truth.tsv`: every row of the earlier table with its stratum, region, fold, decile, whether it is evaluable, and its
  partners (rows of the later table whose `s_within` reaches the threshold: their number, the best one, its two
  similarities and its biotype);
- `instrument.tsv`: the instrument's own check on both halves: the positive control's false negatives and the hard
  null's false acceptance per kind, by expression decile, and the control by biotype;
- `answers.tsv`: every route's answer for every evaluable row (one schema: `route`, `old_row`, `fold`, `rows`,
  `ids`, `outside`, `s_within` of each row named, `class`);
- `rates.tsv`: per route, fold (`open`, `sealed`, `both`), stratum and decile (`all` or 1 to 10): the count and share
  of each class and harm, each with its 95 % interval (`_lo`, `_hi`: the bootstrap over the fold's units where a gene
  holds a row on each sex chromosome, else Wilson's; `rate_row`), with the genes judged (`judged_units`) and those
  left out as seen (`left_out_seen`);
- `paired.tsv`: on each half (`fold`), each route against the release-aware baseline and against the two-line recipe:
  the paired difference of the shares right and wrong, with a bootstrap interval over genes;
- `mapping_score.tsv`: Ensembl's recorded gene events between the two releases from each evaluable earlier gene, with
  their score and the similarity of the two genes; it reads no answer of IDTrack, so a step of its own that reads
  none writes it (`--mapping`), and it holds the genes of every half;
- `cases.tsv`: the named cases by the rules of `thresholds.toml` (chosen by the routes that use no answer of IDTrack),
  each with every route's answer;
- `score.json`: the headline numbers.

The halves are `fold.halves` over the earlier table's unversioned gene ids: the sealed half leaves out the genes on the
fold's list of what was seen. The rows of IDTrack's routes and of the composed `recipe` (`ROUTE_SOURCES`,
`experiments/composed.py`), and the paired rows against the recipe, of the halves held out (`fold.held_out`) lie in
sealed twins beside `answers.tsv`, `rates.tsv`, `paired.tsv` and `cases.tsv` (`<name>_sealed.tsv`, same columns),
declared sealed; the published files hold their open half and every other route on every half. A row of `cases.tsv`
holds IDTrack's answers beside the other routes', so a case of a half held out lies whole in the twin.

One rule scores one answer of any route (no row, one or several) against a truth of one, several or no partners:
right (every row named is a partner), partly (some are), wrong (none is), lost (no row named), and, where the gene has
no partner, undecided (answered or silent). Harm: wrong where the gene-id join was right or answered nothing.
"""
import argparse
import json
import math
import os
import sys

import numpy as np
import pandas as pd

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import unit_bootstrap as UB
from idtrack_reproducibility.experiments.expression_twice import fingerprints as F
from idtrack_reproducibility.experiments.expression_twice import prepare as P
from idtrack_reproducibility.experiments.expression_twice import sources, store
from idtrack_reproducibility.target import TARGET

CORE = f"homo_sapiens_core_{TARGET}_38"  # Ensembl's core tables of the target release (the truth store)

TABLE_ROUTES = ["vid", "id", "sym", "upd", "recipe", "walk", "walk_tiers"]
IDTRACK_ROUTES = ["idtrack_strict", "idtrack"]
# The sources each route reads, in the order it tries them (`experiments/composed.py`; IDTrack's routes are IDTrack's
# by name): `tables` is the two expression tables' own columns, `hgnchelper` the updater's map, `ensembl` Ensembl's
# record; `nothing` answers no gene. `recipe` (by id, else by the updater's symbol) is composed.
ROUTE_SOURCES = {"vid": ("tables",), "id": ("tables",), "sym": ("tables",), "upd": ("hgnchelper",),
                 "recipe": ("tables", "hgnchelper"), "walk": ("ensembl",), "walk_tiers": ("ensembl",),
                 "nothing": ("none",)}
EXPERIMENT = "expression_twice"  # the fold's list of what was seen (`fold.seen`) is read for this experiment's units
CLASSES = ["right", "partly", "wrong", "lost", "undecided_answered", "undecided_silent"]
DECIDED = ["right", "partly", "wrong", "lost"]
DRAWS, SEED = 1000, 20261130  # the bootstrap over the units of the rates' intervals (`rate_row`)


def out(sub, *parts):
    p = os.path.join(store.base(), "score", *([sub] if sub else []), *parts)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    return p


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def fold(gene_id):
    """`sealed` or `open`: the fold (`fold.fold`) of an unversioned gene id of the earlier table, without GENCODE's
    `_PAR_Y` suffix."""
    return FO.fold(gene_id.replace("_PAR_Y", ""))


def strata(old, new):
    nv = new.set_index("id")
    s = []
    for i, v, sym in zip(old["id"], old["version"], old["symbol"]):
        if i not in nv.index:
            s.append("absent")
        elif nv.at[i, "symbol"] != sym:
            s.append("renamed")
        elif nv.at[i, "version"] != v:
            s.append("new_version")
        else:
            s.append("unchanged")
    return s


def truth_table(old, new, th):
    part = pd.read_csv(F.out("partners.tsv"), sep="\t")
    cnt = pd.read_csv(F.out("partner_counts.tsv"), sep="\t").set_index("old_row")["partners"]
    best = part[part["rank"] == 1].set_index("old_row")
    t = old[["row", "gene", "id", "version", "symbol", "biotype", "chrom", "mean_tpm", "evaluable",
             "best_tissue"]].copy()
    t["stratum"] = strata(old, new)
    t["region"] = np.where(t["gene"].str.endswith("_PAR_Y"), "par_y", "primary")
    t["fold"] = [fold(i) for i in t["id"]]
    ev = t["evaluable"]
    q = min(th["control"]["deciles"], int(ev.sum()))
    t["decile"] = 0
    t.loc[ev, "decile"] = pd.qcut(t.loc[ev, "mean_tpm"].rank(method="first"), q, labels=range(1, q + 1)).astype(int)
    t["partners"] = t["row"].map(cnt)
    t["best_row"] = t["row"].map(best["new_row"])
    t["best_s_within"] = t["row"].map(best["s_within"])
    t["best_s_all"] = t["row"].map(best["s_all"])
    ng = new.set_index("row")
    t["best_gene"] = t["best_row"].map(ng["gene"])
    t["best_symbol"] = t["best_row"].map(ng["symbol"])
    t["best_biotype"] = t["best_row"].map(ng["biotype"])
    t["best_id_in_old"] = t["best_row"].map(ng["id"]).isin(set(old["id"]))
    t["truth"] = np.where(~ev, "not_evaluable", np.where(t["partners"].fillna(0) == 0, "none",
                                                         np.where(t["partners"] == 1, "one", "several")))
    return t


def instrument(truth, threshold):
    """False negatives of the positive control and false acceptance of the hard null per kind, by decile (both
    halves), and the control by biotype. Each share counts pairs of the instrument's own sets (a control gene with
    itself, a null pair of two genes), which check the instrument on both halves and are no route's accuracy over the
    fold's units, so the rule of the units' bootstrap (docs/fold.md, point 1) does not reach them: the interval is
    Wilson's over the pairs, each taken as drawn alone (a gene of the hard null gives a pair with each neighbour)."""
    tv = truth.set_index("row")
    ctl = pd.read_csv(F.out("control.tsv"), sep="\t")
    hard = pd.read_csv(F.out("null_hard.tsv"), sep="\t")
    rnd = pd.read_csv(F.out("null_random.tsv"), sep="\t")
    sets = [("control", ctl, "below")] + [(k, hard[hard[k]], "above") for k in F.KINDS] + [
        ("hard_all", hard, "above"), ("random", rnd, "above")]
    recs = []
    for name, d, side in sets:
        d = d.assign(decile=d["old_row"].map(tv["decile"]), biotype=d["old_row"].map(tv["biotype"]))
        groups = [("all", "all", d)] + [("decile", int(k), g) for k, g in d.groupby("decile")]
        if name == "control":
            groups += [("biotype", k, g) for k, g in d.groupby("biotype")]
        for by, key, g in groups:
            hit = (g["s_within"] < threshold) if side == "below" else (g["s_within"] >= threshold)
            lo, hi = wilson(int(hit.sum()), len(g))
            recs.append(dict(set=name, measure="false_negative" if side == "below" else "false_acceptance", by=by,
                             group=key, pairs=len(g), count=int(hit.sum()), share=hit.mean() if len(g) else np.nan,
                             lo=lo, hi=hi, median_s_within=g["s_within"].median(),
                             q99_s_within=g["s_within"].quantile(0.99) if len(g) else np.nan))
    return pd.DataFrame(recs)


def read_route(path):
    r = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    r["old_row"] = r["old_row"].astype(int)
    return r


def classify(truth, route, threshold):
    ev = truth[truth["evaluable"]].set_index("row")
    r = route.set_index("old_row").loc[ev.index]
    pairs = [(o, int(x)) for o, rows_ in zip(r.index, r["rows"]) for x in rows_.split(";") if x]
    sw = {}
    if pairs:
        st = F.pair_stats([p[0] for p in pairs], [p[1] for p in pairs])
        sw = {p: float(v) for p, v in zip(pairs, st["s_within"])}
    recs = []
    for o, rows_, ids, outside in zip(r.index, r["rows"], r["ids"], r["outside"]):
        named = [int(x) for x in rows_.split(";") if x]
        s = [sw[(o, x)] for x in named]
        ok = [v >= threshold for v in s]
        if not ev.at[o, "partners"] > 0:
            c = "undecided_answered" if named else "undecided_silent"
        elif not named:
            c = "lost"
        elif all(ok):
            c = "right"
        elif any(ok):
            c = "partly"
        else:
            c = "wrong"
        recs.append((o, ev.at[o, "fold"], rows_, ids, outside, ";".join(f"{v:.4f}" for v in s), c))
    return pd.DataFrame(recs, columns=["old_row", "fold", "rows", "ids", "outside", "s_within", "class"])


def rate_row(cl, base, units, **key):
    """One row of `rates`: each class's count and share (of the rows decided for a decided class, of every row else)
    and harm, each with its 95 % interval. A row is a row of the earlier table and its unit of the fold the
    unversioned gene id (`unit`), so a gene with a row on each sex chromosome holds two rows (`units`, one label per
    row): where a unit holds several rows of the cell, the intervals are the bootstrap over the units
    (`unit_bootstrap.share_intervals`, `DRAWS` draws, seed `SEED`, every row of a unit drawn with it; one generator
    for every share of the row); where every unit holds one row, the rows are drawn alone and the intervals are
    Wilson's."""
    n = len(cl)
    decided_rows = cl.isin(DECIDED)
    decided = int(decided_rows.sum())
    row = dict(key, genes=n, decided=decided)
    hits = {c: cl == c for c in CLASSES}
    hits["harm"] = (cl == "wrong") & base.isin(["right", "lost"])
    if len(set(units)) < n:
        ci = UB.share_intervals(units, {c: hits[c].to_numpy() for c in DECIDED + ["harm"]},
                                decided_rows.to_numpy(), n=DRAWS, seed=SEED)
        ci.update(UB.share_intervals(units, {c: hits[c].to_numpy() for c in CLASSES if c not in DECIDED},
                                     n=DRAWS, seed=SEED))
    else:
        ci = {c: wilson(int(hits[c].sum()), decided if c in DECIDED + ["harm"] else n) for c in hits}
    for c in CLASSES:
        k = int(hits[c].sum())
        den = decided if c in DECIDED else n
        lo, hi = ci[c]
        row.update({c: k, f"{c}_share": k / den if den else np.nan, f"{c}_lo": lo, f"{c}_hi": hi})
    harm = int(hits["harm"].sum())
    lo, hi = ci["harm"]
    row.update(harm=harm, harm_share=harm / decided if decided else np.nan, harm_lo=lo, harm_hi=hi)
    return row


def unit(gene_id):
    """The fold's unit of a row: its unversioned gene id of the earlier table (`fold`)."""
    return gene_id.replace("_PAR_Y", "")


def halves(e):
    """[(half, its rows, genes left out)] of evaluable rows indexed by row (`fold.halves`; their `fold` column)."""
    ids, folds = [unit(x) for x in e["id"]], e["fold"].tolist()
    return [(h, e.iloc[list(i)], n) for h, i, n in
            FO.halves(range(len(e)), EXPERIMENT, lambda k: ids[k], lambda k: folds[k])]


def judged(e):
    return FO.judged_units(e["id"], unit)


def rates(truth, answers):
    ev = truth[truth["evaluable"]].set_index("row")
    base = answers["id"].set_index("old_row")["class"]
    recs = []
    for route, a in answers.items():
        a = a.set_index("old_row")
        for fd, e, left in halves(ev.loc[a.index]):
            for stratum in ["all"] + sorted(ev["stratum"].unique()):
                es = e if stratum == "all" else e[e["stratum"] == stratum]
                for dec in ["all"] + list(range(1, 11)):
                    ed = es if dec == "all" else es[es["decile"] == dec]
                    if dec != "all" and stratum not in ("all", "absent", "renamed"):
                        continue
                    recs.append(rate_row(a.loc[ed.index, "class"], base.loc[ed.index], [unit(x) for x in ed["id"]],
                                         route=route, fold=fd, stratum=stratum, decile=dec, judged_units=judged(ed),
                                         left_out_seen=left))
    return pd.DataFrame(recs)


def paired(truth, answers, boot, seed):
    """On each half: each route against the baseline and the recipe, over the genes both decide (partners present),
    the paired difference of the share right and of the share wrong; bootstrap over genes. The open half is drawn
    first, so its draws do not depend on the other halves."""
    evaluable = truth[truth["evaluable"] & (truth["partners"] > 0)].set_index("row")
    rng = np.random.default_rng(seed)
    recs = []
    for fd, ev, left in halves(evaluable):
        for ref in ("walk", "recipe"):
            if ref not in answers:
                continue
            rc = answers[ref].set_index("old_row")["class"]
            for route, a in answers.items():
                if route in (ref, "nothing"):
                    continue
                ac = a.set_index("old_row")["class"]
                for stratum in ["all"] + sorted(evaluable["stratum"].unique()):
                    idx = ev.index if stratum == "all" else ev.index[ev["stratum"] == stratum]
                    idx = idx.intersection(ac.index).intersection(rc.index)
                    if not len(idx):
                        continue
                    for c in ("right", "wrong"):
                        x = (ac.loc[idx] == c).to_numpy(float) - (rc.loc[idx] == c).to_numpy(float)
                        bs = ([x[rng.integers(0, len(x), len(x))].mean() for _ in range(boot)] if len(x) > 1
                              else [x.mean()])
                        recs.append(dict(fold=fd, route=route, against=ref, stratum=stratum, measure=c, genes=len(x),
                                         difference=x.mean(), lo=float(np.quantile(bs, 0.025)),
                                         hi=float(np.quantile(bs, 0.975)),
                                         route_share=float((ac.loc[idx] == c).mean()),
                                         against_share=float((rc.loc[idx] == c).mean()),
                                         judged_units=judged(ev.loc[idx]), left_out_seen=left))
    return pd.DataFrame(recs)


def sealed(route):
    """Whether the held-out rows of `route` are sealed: IDTrack's routes and the composed `recipe`
    (`composed.sealed`)."""
    return CO.sealed(ROUTE_SOURCES, route)


def held(t):
    """The rows of a table that hold the answers of a sealed route (`sealed`) on a half held out (`fold.held_out`):
    they lie in the sealed twin. A table with a column `route` holds them in the rows whose route, or whose reference
    (`against`), is sealed; one without (the cases) in every row."""
    if not len(t):
        return pd.Series(False, index=t.index, dtype=bool)
    names = [c for c in ("route", "against") if c in t]
    ours = (pd.Series([CO.sealed_any(ROUTE_SOURCES, *r) for r in t[names].itertuples(index=False)], index=t.index,
                      dtype=bool) if names else pd.Series(True, index=t.index, dtype=bool))
    return ours & t["fold"].map(lambda h: FO.held_out(h, sources.ORGANISM)).astype(bool)


def write_twins(t, path, **kw):
    """`t` into `path` and its sealed twin `<name>_sealed.tsv` (the rows `held`), in the same columns."""
    h = held(t)
    t[~h].to_csv(path, sep="\t", index=False, **kw)
    t[h].to_csv(path[:-4] + "_sealed.tsv", sep="\t", index=False, **kw)


def mapping_score(truth, new):
    """Ensembl's recorded gene events from an evaluable earlier gene between the two releases (one step each)."""
    core = os.path.join(CFG.get().truth, sources.ORGANISM, "core")
    cols = ["row", "old", "new", "session", "score", "stratum", "fold", "partners", "new_row", "s_within"]
    if not os.path.exists(os.path.join(core, f"{CORE}.stable_id_event.txt.gz")):
        return pd.DataFrame(columns=cols)
    ms = pd.read_csv(os.path.join(core, f"{CORE}.mapping_session.txt.gz"), sep="\t", header=None,
                     usecols=[0, 3, 4], names=["session", "old_release", "new_release"])
    a, b = sources.RELEASES[sources.OLD]["ensembl"], sources.RELEASES[sources.NEW]["ensembl"]
    keep = set(ms.loc[(ms["old_release"] >= a) & (ms["new_release"] <= b), "session"])
    ev = pd.read_csv(os.path.join(core, f"{CORE}.stable_id_event.txt.gz"), sep="\t", header=None,
                     names=["old", "old_version", "new", "new_version", "session", "type", "score"], dtype=str,
                     na_values=["\\N"], keep_default_na=False)
    ev = ev[(ev["type"] == "gene") & ev["session"].astype(int).isin(keep) & ev["old"].notna()]
    ev = ev[ev["old"] != ev["new"]]
    t = truth[truth["evaluable"]][["row", "id", "stratum", "fold", "partners"]]
    m = ev.merge(t, left_on="old", right_on="id")
    m["new_row"] = m["new"].map(dict(zip(new["id"], new["row"])))
    sel = m["new_row"].notna()
    m["s_within"] = np.nan
    if sel.any():
        m.loc[sel, "s_within"] = F.pair_stats(m.loc[sel, "row"].astype(int), m.loc[sel, "new_row"].astype(int))[
            "s_within"]
    m["score"] = m["score"].astype(float)
    return m[cols]


def cases(truth, answers, k):
    tv = truth[truth["evaluable"]].set_index("row")
    lost_one = tv[(tv["stratum"] == "absent") & (tv["partners"] == 1)].sort_values("mean_tpm", ascending=False)
    sym = answers["sym"].set_index("old_row")
    swapped = tv[sym.loc[tv.index, "class"] == "wrong"].sort_values("mean_tpm", ascending=False)
    recs = []
    for rule, frame in (("lost_by_id_one_partner", lost_one.head(k)),
                        ("symbol_join_to_another_fingerprint", swapped.head(k))):
        for rank, (r, x) in enumerate(frame.iterrows(), 1):
            d = dict(rule=rule, rank=rank, old_row=r, fold=x["fold"], gene=x["gene"], symbol=x["symbol"],
                     biotype=x["biotype"], mean_tpm=x["mean_tpm"], best_tissue=x["best_tissue"],
                     stratum=x["stratum"], partners=x["partners"], partner=x["best_gene"],
                     partner_symbol=x["best_symbol"], partner_biotype=x["best_biotype"],
                     partner_s_within=x["best_s_within"], partner_s_all=x["best_s_all"])
            for route, ans in answers.items():
                aa = ans.set_index("old_row")
                if route == "nothing" or r not in aa.index:
                    continue
                d[f"{route}_ids"], d[f"{route}_class"], d[f"{route}_s_within"] = (aa.at[r, "ids"], aa.at[r, "class"],
                                                                                  aa.at[r, "s_within"])
            recs.append(d)
    return pd.DataFrame(recs)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--idtrack", default=None, help="the version of IDTrack whose answers to score, e.g. 0.1.3")
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--mapping", action="store_true",
                    help="write Ensembl's mapping score against the similarity alone (it reads no answer of IDTrack)")
    a = ap.parse_args(argv)
    th = P.thresholds()
    old, new = F.load_genes(sources.OLD), F.load_genes(sources.NEW)
    truth = truth_table(old, new, th)
    if a.mapping:
        mapping_score(truth, new).to_csv(out(None, "mapping_score.tsv"), sep="\t", index=False, float_format="%.5f")
        return 0
    inst = json.load(open(F.out("instrument.json")))
    threshold = inst["threshold_s_within"]
    truth.to_csv(out(None, "truth.tsv"), sep="\t", index=False, float_format="%.5f")
    instrument(truth, threshold).to_csv(out(None, "instrument.tsv"), sep="\t", index=False, float_format="%.5f")
    sub = f"idtrack-{a.idtrack}" if a.idtrack else None
    answers = {}
    for route in TABLE_ROUTES:
        path = os.path.join(store.base(), "routes", f"{route}.tsv")
        if os.path.exists(path):
            answers[route] = classify(truth, read_route(path), threshold)
    if a.idtrack:
        for route in IDTRACK_ROUTES:
            answers[route] = classify(truth, read_route(os.path.join(store.base(), "routes", sub, f"{route}.tsv")),
                                      threshold)
    ev = truth[truth["evaluable"]]
    answers["nothing"] = pd.DataFrame({"old_row": ev["row"], "fold": ev["fold"], "rows": "", "ids": "", "outside": "",
                                       "s_within": "", "class": np.where(ev["partners"] > 0, "lost",
                                                                         "undecided_silent")})
    write_twins(pd.concat([x.assign(route=k) for k, x in answers.items()])[
        ["route", "old_row", "fold", "rows", "ids", "outside", "s_within", "class"]], out(sub, "answers.tsv"))
    write_twins(rates(truth, answers), out(sub, "rates.tsv"), float_format="%.5f")
    write_twins(paired(truth, answers, a.boot, th["null"]["seed"]), out(sub, "paired.tsv"), float_format="%.5f")
    write_twins(cases(truth, answers, th["score"]["cases"]), out(sub, "cases.tsv"), float_format="%.4f")
    summary = dict(threshold=threshold, rows_old=len(old), evaluable_old=int(truth["evaluable"].sum()),
                   folds=truth.loc[truth["evaluable"], "fold"].value_counts().to_dict(),
                   strata={s: dict(rows=int((truth["stratum"] == s).sum()),
                                   evaluable=int(((truth["stratum"] == s) & truth["evaluable"]).sum()),
                                   **{c: int(((truth["stratum"] == s) & (truth["truth"] == c)).sum())
                                      for c in ("one", "several", "none")})
                           for s in th["truth"]["strata"]})
    json.dump(summary, open(out(sub, "score.json"), "w"), indent=1)
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
