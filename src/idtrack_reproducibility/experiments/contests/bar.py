"""The one bar of every contest, its interval, and the one rule that scores an answer of any number of genes.

**The bar** (fixed before any contest was run; docs/experiments/contests.md, "The bar"). In each cell (an organism and
a truth) with at least `MIN_UNITS` judged discordant units (the two sides name different genes and the truth names
one gene), the challenger's share right with its Wilson 95 % interval. The challenger **decides** where the lower
bound is at least the bar in every such cell; the two sides **tie**, both shown, where the lower bound is above
`TIE` in every such cell; otherwise the **default** stands. A contest with no such cell keeps its default and is not
run (`not_run`); its size is printed. The outcome is printed at each of `BARS`; `BAR` is the one in force.

**The scoring rule** (one rule for every route): an answer of `k` genes scores `1/k` right where the truth's one gene
is among them, else 0, and `1 - right` on another gene; no gene scores as none. It is the expectation of naming one of
the `k` genes at random, so naming one of them and answering "several" score alike in expectation.

**Intervals.** Wilson's for every share; beside it a bootstrap over lineages (`lineage_interval`), because units of
one lineage (ids joined by Ensembl's events) are not independent. The bar reads Wilson's lower bound.
"""
import math

MIN_UNITS = 30
BAR = 0.90
BARS = (0.85, 0.90, 0.95)
TIE = 0.50
Z = 1.959963984540054  # the 97.5th percentile of the standard normal


def wilson(right, n, z=Z):
    """The Wilson score interval of a share (`right` of `n`); (nan, nan) for n = 0."""
    if n <= 0:
        return float("nan"), float("nan")
    p = right / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, centre - half), min(1.0, centre + half)


def outcome(cells, bar=BAR, min_units=MIN_UNITS, tie=TIE):
    """The outcome over cells [(right, n), ...]: `decides`, `tie`, `default`, or `not_run` where no cell holds
    `min_units` units."""
    judged = [(r, n) for r, n in cells if n >= min_units]
    if not judged:
        return "not_run"
    lows = [wilson(r, n)[0] for r, n in judged]
    if all(lo >= bar for lo in lows):
        return "decides"
    if all(lo > tie for lo in lows):
        return "tie"
    return "default"


def score(answer, truth):
    """(right, another_gene, none) of an answer (a collection of genes) against the truth's one gene."""
    answer = set(answer)
    if not answer:
        return 0.0, 0.0, 1.0
    right = (1.0 / len(answer)) if truth in answer else 0.0
    return right, 1.0 - right, 0.0


BOOT_REPLICATES = 1000


def lineage_interval(units, replicates=BOOT_REPLICATES, seed="lineages"):
    """The 95 % interval of a share by a bootstrap over lineages: `units` is [(lineage, right)], `right` 0 or 1;
    lineages are drawn with replacement, each with all its units; the 2.5th and 97.5th percentiles of the share over
    `replicates` draws, seeded by `seed` (a string). (nan, nan) for no unit."""
    import hashlib
    import random

    by = {}
    for lineage, right in units:
        n, r = by.get(lineage, (0, 0))
        by[lineage] = (n + 1, r + int(right))
    if not by:
        return float("nan"), float("nan")
    groups = list(by.values())
    rng = random.Random(int(hashlib.sha256(seed.encode()).hexdigest()[:16], 16))
    shares = []
    for _ in range(replicates):
        n = r = 0
        for _ in groups:
            gn, gr = groups[rng.randrange(len(groups))]
            n += gn
            r += gr
        shares.append(r / n)
    shares.sort()
    return shares[int(0.025 * replicates)], shares[min(replicates - 1, int(0.975 * replicates))]
