"""Intervals: Wilson's for a share of independent units, a bootstrap over clusters where units cluster (here: lines
that share a committee identifier)."""
import collections
import math
import random

Z = 1.959963984540054


def wilson(k, n):
    """(low, high) of Wilson's 95 % interval of k in n (None where n is 0)."""
    if n == 0:
        return None
    p = k / n
    d = 1 + Z * Z / n
    c = (p + Z * Z / (2 * n)) / d
    h = Z * math.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def cluster_boot(rows, cluster, num, den=lambda r: 1.0, weight=lambda r: 1.0, B=2000, seed=20261130):
    """(estimate, low, high) of sum(w * num) / sum(w * den) with a 95 % percentile interval from B resamples of the
    clusters (`cluster(row)` names a row's cluster)."""
    by = collections.defaultdict(lambda: [0.0, 0.0])
    for r in rows:
        w = weight(r)
        c = by[cluster(r)]
        c[0] += w * num(r)
        c[1] += w * den(r)
    cl = list(by.values())
    if not cl:
        return None
    tn, td = sum(c[0] for c in cl), sum(c[1] for c in cl)
    est = tn / td if td else float("nan")
    rng = random.Random(seed)
    k = len(cl)
    vals = []
    for _ in range(B):
        sn = sd = 0.0
        for _ in range(k):
            c = cl[rng.randrange(k)]
            sn += c[0]
            sd += c[1]
        if sd:
            vals.append(sn / sd)
    vals.sort()
    if not vals:
        return est, None, None
    return est, vals[int(0.025 * (len(vals) - 1))], vals[int(0.975 * (len(vals) - 1))]


def fmt_share(k, n):
    if not n:
        return f"{k} of 0"
    lo, hi = wilson(k, n)
    return f"{k:,} of {n:,} ({100 * k / n:.1f} %, 95 % interval {100 * lo:.1f} to {100 * hi:.1f})"
