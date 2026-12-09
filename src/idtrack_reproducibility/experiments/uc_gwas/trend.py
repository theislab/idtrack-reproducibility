"""The trend over the years of publication: how each route's share right moves with the year a paper was published.

Usage: python -m idtrack_reproducibility.experiments.uc_gwas.trend --version <label>

Reads the score's per-unit outcomes (`scores/<label>/lines.tsv.gz`) and writes `scores/<label>/trend.tsv` with its
sealed twin `trend_sealed.tsv`; no other step reads them.

**The slope.** On the changed units (no approved symbol today, the units of `years.tsv`), a unit's outcome under a
truth (1 where the route's answer is right, 0 otherwise: `score.flags`, `right_1mb` and `right_nearest`) is set
against the year of its paper's publication, and the slope is the least-squares line through them: the change of the
share right per year, every unit weighing as it does in the share. A unit whose paper has no year of publication is
left out and counted (`no_year`). A paper reports several units in one year, so the units are not independent: the
slope's 95 % interval is the percentile interval of a bootstrap that resamples the papers with all their units
(`experiments/unit_bootstrap.py`; `score.N_BOOT` resamples from `score.SEED`); a resample whose papers lie in one year
has no slope and is left out of the percentiles (`resamples`: the resamples with a slope). A cell whose units lie in
one year has no slope.

**The rows.** Per half (`scope`: the open half, the sealed half and both, by `fold.halves` over the papers, as the
score's), route (every route of the score) and truth: the units and those right (`units`, `right`; the pooled share's
count and size), the papers (`papers`, the judged units `judged_units`, and the papers of the sealed half left out as
seen, `seen_left_out`), the first and last year and the number of distinct years, and `slope`, `slope_low`,
`slope_high` (per year, as a share). The rows of the sealed routes (IDTrack's and the composed ones, `score.sealed`)
on the sealed half and both, with every route's rows there, lie in the sealed twin (`experiments/sealed_twin.py`).
"""
import argparse
import os

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import sealed_twin as ST
from idtrack_reproducibility.experiments import unit_bootstrap as UB
from idtrack_reproducibility.experiments.uc_gwas import paths as P
from idtrack_reproducibility.experiments.uc_gwas import score as S

TRUTHS = ("right_1mb", "right_nearest")
"""The truths of place whose share the trend follows, those of `years.tsv`."""


def _slope(sums):
    """The least-squares slope of the outcome on the year from the sums (units, years, squared years, right, year times
    right) of each row of `sums`; NaN where the units lie in one year."""
    n, sy, syy, sr, syr = (sums[..., i] for i in range(5))
    with np.errstate(invalid="ignore", divide="ignore"):
        var = syy - sy * sy / n
        cov = syr - sy * sr / n
        return np.where(var > 1e-9 * np.maximum(n, 1), cov / var, np.nan)


def slope(papers, years, right, n=S.N_BOOT, seed=S.SEED):
    """(slope, low, high, resamples with a slope) of `right` (per unit, 0 or 1) on `years` (per unit), with the
    bootstrap over `papers` (per unit; module docstring)."""
    labels, at = np.unique(np.asarray(papers).astype(str), return_inverse=True)
    y = np.asarray(years, dtype=float)
    r = np.asarray(right, dtype=float)
    if not len(y):
        return float("nan"), float("nan"), float("nan"), 0
    y = y - y.min()  # the slope does not move with the origin of the years; the sums stay small
    k = len(labels)
    per_paper = np.column_stack([np.bincount(at, weights=w, minlength=k)
                                 for w in (np.ones_like(y), y, y * y, r, y * r)])
    est = float(_slope(per_paper.sum(axis=0)))
    draws = np.concatenate([_slope(w @ per_paper) for w in UB.weights(k, seed, n)])
    lo, hi = UB.ends(draws)
    nan = float("nan")
    return est, (nan if lo is None else lo), (nan if hi is None else hi), int((~np.isnan(draws)).sum())


def rows(d, scope, left=0):
    """The trend's rows of the units `d` (one half) for every route and truth."""
    c = d[d["changed"] == "1"]
    dated = c["year"].astype(str).str.fullmatch(r"\d{4}")
    no_year = int((~dated).sum())
    c = c[dated]
    years = c["year"].astype(int)
    out = []
    for route in S.ALL_ROUTES:
        f = S.flags(c, route)
        for truth in TRUTHS:
            est, lo, hi, done = slope(c["pmid"], years, f[truth].to_numpy(int))
            out.append(dict(scope=scope, route=route, truth=truth, units=len(c), right=int(f[truth].sum()),
                            papers=c["pmid"].nunique(), judged_units=ST.judged(c, "pmid"), seen_left_out=left,
                            no_year=no_year, first_year=int(years.min()) if len(c) else "",
                            last_year=int(years.max()) if len(c) else "", years=years.nunique(), slope=est,
                            slope_low=lo, slope_high=hi, resamples=done))
    return out


def trend(df):
    """The trend's table of the units `df` (`score.lines`) for the three halves (`score.halves`)."""
    out = []
    for scope, d, left in S.halves(df):
        out += rows(d, scope, left)
    return pd.DataFrame(out)


def write(t, path):
    """The published file and its sealed twin (`experiments/sealed_twin.py`)."""
    ST.write_pair(t, path, S.sealed_rows(t), lambda d, p: d.to_csv(p, sep="\t", index=False, float_format="%.6g"),
                  half="scope", organism=P.ORG)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--version", required=True, help="IDTrack's version label of the scores read")
    a = ap.parse_args(argv)
    df = pd.read_csv(P.scores(a.version, "lines.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
    t = trend(df)
    write(t, P.scores(a.version, "trend.tsv"))
    print(len(t), "rows;", os.path.basename(P.scores(a.version, "trend.tsv")))


if __name__ == "__main__":
    main()
