"""Score the classifier's labels against the deposits' own labels, with harm beside every gain (U14, the outcome).

    python -m idtrack_reproducibility.experiments.uc_models.score --label <version> [--boot 2000]

The truth of a cell is what its deposit says it is: the population a purified library was sorted for (`populations.tsv`:
the labels of the default model that name that population, and its lineage), or the authors' label of a public deposit
read as the lineages it names (`authors.tsv`: an authors' label that names a group of lineages, such as "T cells",
accepts each of them), written from the deposits' label vocabularies before any cell was classified, by the rule
docs/experiments/uc_models.md states ("Fixed files"). Every label of a public deposit is a row of `authors.tsv`; a
label it lacks stops the scoring. A model's label is read as a lineage by `lineages.tsv`. A cell whose truth has no
lineage (an authors' label that names no immune lineage, or no label) is counted apart and not scored.

Per deposit, route and reading (`cell`: the classifier's label of each cell; `mv`: after majority voting), and level
(`population`: the purified libraries only; `lineage`), `tables/classify_routes.tsv` gives the cells scored, the share
right with its Wilson interval, the cells whose label differs from the classifier's own exact matching and from the
reference route, and the cells a route makes right where exact matching had them wrong (`gained`) and wrong where it
had them right (`harmed`). Where the deposit's own names feed no feature of the model (classify writes no route that
feeds nothing), exact matching labels no cell. `tables/classify_controls.tsv` gives the random-removal control per
deposit: the mean and standard deviation over seeds of the share right and of the labels changed against the reference
route.
`tables/classify_pooled.tsv` pools the deposits of each half (`fold.halves` over the deposits: the open half, the
sealed half and both, column `fold`): per route, the difference in share right from exact matching and from the
reference route, the mean over deposits with a bootstrap interval over deposits (the deposit is the unit; seed
20261130 with the reading, level and route, a stream of each route's own), the cells labelled right of the cells
scored (`right`, `scored`) and that share (`share_right`) with the interval of a bootstrap that resamples the
deposits with all their cells (`share_right_low`, `share_right_high`), the judged units (`judged_units`, the
deposits) and the deposits of the sealed half left out as seen (`seen_left_out`).

Every deposit of both halves is scored; the per-deposit tables give its half (`fold`) and whether it is a unit of the
sealed half seen before the freeze (`seen`). The rows of IDTrack's routes and of the composed `two_line`
(`routes.sealed`) held out (`fold.held_out`), with those of every route compared with them, lie in the sealed twins
`classify_routes_sealed.tsv` and `classify_pooled_sealed.tsv`; the random-removal control reads one source and is
published for every deposit.
"""
import argparse
import csv
import glob
import math
import os
import zlib

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import unit_bootstrap as UB
from idtrack_reproducibility.experiments.uc_models import layout as LY
from idtrack_reproducibility.experiments.uc_models import portal as PO
from idtrack_reproducibility.experiments.uc_models import routes as RT

HERE = os.path.dirname(__file__)
SEED = 20261130


def wilson(k, n, z=1.959964):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (round(c - h, 5), round(c + h, 5))


def table(name):
    with open(os.path.join(HERE, name)) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def truths(unit, labels):
    """(accepted labels per cell or None, accepted lineages per cell: '' where the cell is not scored). Every authors'
    label of a deposit is a row of `authors.tsv` (with its lineages, or none); a label it lacks stops the scoring."""
    pops = {r["unit"]: r for r in table("populations.tsv")}
    if unit in pops:
        acc = set(pops[unit]["accepted_labels"].split(";"))
        return [acc] * len(labels), [pops[unit]["lineage"]] * len(labels)
    au = {(r["unit"], r["label"]): r["lineages"] for r in table("authors.tsv")}
    lacking = sorted({x for x in labels if x and (unit, x) not in au})
    if lacking:
        raise ValueError(f"{unit}: authors' labels that authors.tsv does not list: {lacking}")
    return None, [au[(unit, x)] if x else "" for x in labels]


def score(L, label, boot):
    lin = {r["label"]: r["lineage"] for r in table("lineages.tsv")}
    rows, crows, per = [], [], []
    for path in sorted(glob.glob(L.derived("labels", label, "*.tsv.gz"))):
        base = os.path.basename(path)[:-7]
        unit, model = base.rsplit("__", 1)
        half = dict(fold=LY.fold_of(unit), seen=int(unit in FO.seen(PO.EXPERIMENT)))
        d = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        feats = pd.read_csv(L.derived("labels", label, f"{base}.features.tsv"), sep="\t")
        ref = feats.reference.iloc[0]
        acc, tl = truths(unit, d.label.tolist())
        tl = np.array(tl)
        routes = [c for c in d.columns if c not in ("cell", "label", "over_clustering") and not c.endswith("|mv")]
        fed = dict(zip(feats.route, feats.fed))
        if "exact" not in d:
            # the deposit's own names feed no feature of the model (classify writes no route that feeds nothing): the
            # classifier as released stops on it, so its exact matching labels no cell
            d["exact"], d["exact|mv"], fed["exact"] = "", "", 0
            routes.insert(0, "exact")
        for reading in ("cell", "mv"):
            col = (lambda r: r) if reading == "cell" else (lambda r: r + "|mv")
            ex = d[col("exact")].to_numpy()
            rf = d[col(ref)].to_numpy() if ref in d else ex
            for level in ("population", "lineage"):
                if level == "population" and acc is None:
                    continue
                scored = tl != ""
                if not scored.any():
                    continue

                def right(lab):
                    if level == "population":
                        return np.array([x in a for x, a in zip(lab, acc)])
                    return np.array([lin.get(x, "-") in t.split(";") for x, t in zip(lab, tl)])
                rex = right(ex)
                for r in routes:
                    lab = d[col(r)].to_numpy()
                    rr = right(lab)
                    k, n = int(rr[scored].sum()), int(scored.sum())
                    row = dict(unit=unit, model=model, reading=reading, level=level, route=r, fed=fed.get(r, ""),
                               cells=len(d), scored=n, right=k, share_right=round(k / n, 5), ci=wilson(k, n),
                               changed_vs_exact=int((lab != ex).sum()), changed_vs_reference=int((lab != rf).sum()),
                               gained=int((rr & ~rex & scored).sum()), harmed=int((~rr & rex & scored).sum()),
                               reference=ref, **half)
                    if r.startswith("control_"):
                        crows.append(row)
                    else:
                        rows.append(row)
                        per.append(row)
        for reading in ("cell", "mv"):
            for level in ("population", "lineage"):
                cs = [r for r in crows if r["unit"] == unit and r["reading"] == reading and r["level"] == level]
                if cs:
                    a = np.array([c["share_right"] for c in cs])
                    ch = np.array([c["changed_vs_reference"] / c["cells"] for c in cs])
                    rows.append(dict(unit=unit, model=model, reading=reading, level=level, route="control (mean)",
                                     fed=cs[0]["fed"], cells=cs[0]["cells"], scored=cs[0]["scored"],
                                     share_right=round(float(a.mean()), 5),
                                     ci=(round(float(a.std(ddof=1)), 5) if len(a) > 1 else ""),
                                     changed_vs_reference=round(float(ch.mean() * cs[0]["cells"]), 1),
                                     reference=cs[0]["reference"], **half, right="",
                                     changed_vs_exact="", gained="", harmed=""))
        # unlabelled deposits: the label changes alone
        if not (tl != "").any():
            for reading in ("cell", "mv"):
                col = (lambda r: r) if reading == "cell" else (lambda r: r + "|mv")
                ex = d[col("exact")].to_numpy()
                rf = d[col(ref)].to_numpy() if ref in d else ex
                for r in routes:
                    lab = d[col(r)].to_numpy()
                    row = dict(unit=unit, model=model, reading=reading, level="none", route=r, fed=fed.get(r, ""),
                               cells=len(d), scored=0, changed_vs_exact=int((lab != ex).sum()),
                               changed_vs_reference=int((lab != rf).sum()), reference=ref, **half)
                    (crows if r.startswith("control_") else rows).append(row)
    uses = lambda x: RT.sealed(x["route"])  # noqa: E731
    PO.write_halves(L.derived("tables", label, "classify_routes.tsv"), rows, uses)
    PO._write(L.derived("tables", label, "classify_controls.tsv"), crows)
    prow = []
    for half, part, left in FO.halves(per, PO.EXPERIMENT, lambda x: x["unit"], lambda x: x["fold"]):
        prow += [dict(x, fold=half, seen_left_out=left) for x in pool(pd.DataFrame(part), boot)]
    PO.write_halves(L.derived("tables", label, "classify_pooled.tsv"), prow, uses)


def pool(pf, boot):
    """Per reading, level and route: the mean difference in share right from exact matching and from the reference
    route over the deposits of `pf` (one half), with bootstrap intervals over deposits; and the cells the route labels
    right (`right`) of the cells scored (`scored`), with that share (`share_right`) and its interval
    (`share_right_low`, `share_right_high`): the percentile interval of a bootstrap that resamples the deposits with all
    their cells (`experiments/unit_bootstrap.py`, `share_interval`; a deposit's cells are not independent). Each
    reading, level and route draws from streams of its own (`SEED` with the three names), so that no route's interval
    moves with another route's deposits: a route without IDTrack is published on the held-out half beside IDTrack's."""
    prow = []
    if len(pf):
        for (reading, level, route), g in pf.groupby(["reading", "level", "route"]):
            rng = np.random.default_rng([SEED, zlib.crc32(f"{reading}|{level}|{route}".encode())])
            units = sorted(g.unit)
            ex = pf[(pf.reading == reading) & (pf.level == level) & (pf.route == "exact")].set_index("unit").share_right
            rfs = {}
            for u in units:
                rr = pf[(pf.reading == reading) & (pf.level == level) & (pf.unit == u)]
                ref = rr.reference.iloc[0]
                rfs[u] = float(rr[rr.route == ref].share_right.iloc[0]) if (rr.route == ref).any() else float("nan")
            gi = g.set_index("unit").share_right
            dx = np.array([gi[u] - ex[u] for u in units])
            dr = np.array([gi[u] - rfs[u] for u in units])
            bx = [rng.choice(dx, len(dx)).mean() for _ in range(boot)] if len(dx) > 1 else [dx.mean()]
            br = [rng.choice(dr, len(dr)).mean() for _ in range(boot)] if len(dr) > 1 else [dr.mean()]
            cells = g.groupby("unit")[["right", "scored"]].sum().loc[units]
            k, n = int(cells.right.sum()), int(cells.scored.sum())
            lo, hi = UB.share_interval(cells.right.to_numpy(float), cells.scored.to_numpy(float),
                                       [SEED, zlib.crc32(f"{reading}|{level}|{route}|cells".encode())], b=boot)
            prow.append(dict(reading=reading, level=level, route=route, deposits=len(units),
                             minus_exact=round(float(dx.mean()), 5),
                             minus_exact_ci=(round(float(np.percentile(bx, 2.5)), 5), round(float(np.percentile(bx, 97.5)), 5)),
                             minus_reference=round(float(np.nanmean(dr)), 5),
                             minus_reference_ci=(round(float(np.nanpercentile(br, 2.5)), 5),
                                                 round(float(np.nanpercentile(br, 97.5)), 5)),
                             gained=int(g.gained.sum()), harmed=int(g.harmed.sum()), scored=n, right=k,
                             share_right=round(k / n, 5) if n else float("nan"),
                             share_right_low=round(lo, 5) if lo is not None else float("nan"),
                             share_right_high=round(hi, 5) if hi is not None else float("nan"),
                             judged_units=len(units)))
    return prow


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    LY.add_arguments(ap)
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--label", required=True, help="IDTrack's version label of the labels scored")
    a = ap.parse_args(argv)
    score(LY.from_args(a), a.label, a.boot)


if __name__ == "__main__":
    main()
