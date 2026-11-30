"""Survival statistics for one covariate: Cox's proportional-hazards model (Breslow's handling of tied times, Newton's
method) and the log-rank test of two groups. Small and exact, so that no survival package is needed."""
import math

import numpy as np
from scipy import stats


def cox1(time, event, x, iters=50, tol=1e-10):
    """Cox's model with one covariate: dict(beta, se, hr, score_chi2, lo, hi, p (Wald), n, events)."""
    t, e, x = (np.asarray(v, dtype=float) for v in (time, event, x))
    keep = np.isfinite(t) & np.isfinite(e) & np.isfinite(x)
    t, e, x = t[keep], e[keep], x[keep]
    order = np.argsort(-t, kind="stable")
    t, e, x = t[order], e[order], x[order]
    beta = 0.0
    uniq = np.unique(t[e > 0])
    score_chi2 = float("nan")
    for it in range(iters):
        w = np.exp(beta * x)
        cw, cwx, cwxx = np.cumsum(w), np.cumsum(w * x), np.cumsum(w * x * x)
        score, info = 0.0, 0.0
        for tt in uniq:
            last = np.searchsorted(-t, -tt, side="right") - 1  # the last index with t >= tt (risk set: 0..last)
            d = (t == tt) & (e > 0)
            nd = d.sum()
            s0, s1, s2 = cw[last], cwx[last], cwxx[last]
            score += x[d].sum() - nd * s1 / s0
            info += nd * (s2 / s0 - (s1 / s0) ** 2)
        if info <= 0:
            break
        if it == 0:
            score_chi2 = score * score / info  # the score test at beta = 0 (the log-rank test for a binary covariate)
        step = score / info
        beta += step
        if abs(step) < tol:
            break
    se = 1 / math.sqrt(info) if info > 0 else float("nan")
    z = beta / se if se == se and se > 0 else float("nan")
    p = 2 * stats.norm.sf(abs(z)) if z == z else float("nan")
    nan = float("nan")
    return dict(beta=beta, se=se, hr=math.exp(beta), score_chi2=score_chi2,
                lo=math.exp(beta - 1.96 * se) if se == se else nan, hi=math.exp(beta + 1.96 * se) if se == se else nan,
                p=p, n=int(len(t)), events=int(e.sum()))


def logrank(time, event, group):
    """The log-rank test of group 1 against group 0: dict(chi2, p, observed1, expected1)."""
    t, e, g = (np.asarray(v, dtype=float) for v in (time, event, group))
    keep = np.isfinite(t) & np.isfinite(e) & np.isfinite(g)
    t, e, g = t[keep], e[keep], g[keep]
    o1 = ex1 = var = 0.0
    for tt in np.unique(t[e > 0]):
        at = t >= tt
        n, n1 = at.sum(), (at & (g == 1)).sum()
        d = ((t == tt) & (e > 0)).sum()
        d1 = ((t == tt) & (e > 0) & (g == 1)).sum()
        o1 += d1
        ex1 += d * n1 / n
        if n > 1:
            var += d * (n1 / n) * (1 - n1 / n) * (n - d) / (n - 1)
    chi2 = (o1 - ex1) ** 2 / var if var > 0 else float("nan")
    return dict(chi2=chi2, p=stats.chi2.sf(chi2, 1) if chi2 == chi2 else float("nan"), observed1=o1, expected1=ex1)
