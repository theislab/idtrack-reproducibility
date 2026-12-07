"""The bootstrap over the fold's units (docs/fold.md, "Which half each stated number reads", point 1).

Where a unit of the fold contributes more than one row to a share (several lists of one series, the ids of one lineage
in many releases), the rows of a unit are not independent, and an interval over rows is too narrow. The interval of
such a share is the percentile interval of a bootstrap that resamples the units with all their rows: `B` resamples of
as many units as there are, drawn with replacement from a generator seeded by the caller's seed, the share computed on
each resample's rows, and the 2.5th and 97.5th percentiles of the resampled shares (the sorted values at `int(0.025 *
B)` and `int(0.975 * B) - 1`, as the medians' intervals of the experiments) its low and high ends. The estimate and
its counts are those of the rows; only the interval is the bootstrap's.

The same holds for a median over rows of which a unit gives several values: each resample draws units with all their
values, and its median is the middle of the values drawn.

`resamples` draws the units of every resample (index arrays, in blocks), `weights` turns them into how many times each
unit is drawn, `share_interval` gives the interval of a share from each unit's numerator and denominator,
`share_intervals` the intervals of several shares from per-row labels and counts on one set of resamples, and
`median_interval` the interval of a median from each value's unit, all resamples of a block at once.
"""
import numpy as np

B = 2000
"""The number of resamples."""
BLOCK = 100
"""The resamples drawn at once (memory: `BLOCK` times the units, eight bytes each)."""


def resamples(units, seed, b=B, block=BLOCK):
    """Blocks of resamples of `units` units: arrays of shape (resamples of the block, `units`), each row the indices
    of the units one resample draws, with replacement; `b` rows in all, from `numpy.random.default_rng(seed)`, so the
    same seed gives the same resamples."""
    rng = np.random.default_rng(seed)
    done = 0
    while done < b:
        n = min(block, b - done)
        yield rng.integers(0, units, size=(n, units))
        done += n


def weights(units, seed, b=B, block=BLOCK):
    """Blocks of the times each unit is drawn in each resample (`resamples`): arrays of shape (resamples of the block,
    `units`)."""
    for idx in resamples(units, seed, b, block):
        n = idx.shape[0]
        flat = (idx + units * np.arange(n)[:, None]).ravel()
        yield np.bincount(flat, minlength=n * units).reshape(n, units)


def ends(values):
    """(low, high): the 2.5th and 97.5th percentiles of the resampled values (module docstring), over the resamples
    whose value is defined (a resample that draws no row of a cell has no share); None where none is."""
    v = np.asarray(values, dtype=float)
    v = np.sort(v[~np.isnan(v)])
    if not len(v):
        return None, None
    return float(v[int(0.025 * len(v))]), float(v[int(0.975 * len(v)) - 1])


def share_interval(k, n, seed, b=B):
    """(low, high) of the share sum(k) / sum(n) of units whose numerators are `k` and denominators `n` (one entry per
    unit), by the bootstrap over the units (module docstring); (None, None) where there is no unit."""
    k, n = np.asarray(k, dtype=float), np.asarray(n, dtype=float)
    if not len(k):
        return None, None
    shares = []
    for idx in resamples(len(k), seed, b):
        num, den = k[idx].sum(axis=1), n[idx].sum(axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            shares.append(np.where(den > 0, num / den, np.nan))
    return ends(np.concatenate(shares))


def share_intervals(units, numerators, denominator=None, n=1000, seed=0):
    """{name: (lo, hi)}: for each share sum(`numerators[name]`) / sum(`denominator`) over the rows, its interval by
    the bootstrap over the units (module docstring) with `n` resamples: `units` gives one label per row (the distinct
    labels, sorted, are the units), `numerators` a per-row array per name, `denominator` per row (one each by
    default). One generator from `seed` draws the resamples every share of the call shares (`weights`), so one seed
    gives one interval, the same as `share_interval` gives on each unit's sums. A share without rows, or with no
    resample whose denominator is above zero, has no interval (NaN)."""
    labels, at = np.unique(np.asarray(units), return_inverse=True)
    nan = (float("nan"), float("nan"))
    if not len(labels):
        return {name: nan for name in numerators}
    k = len(labels)
    den = np.ones(len(at)) if denominator is None else np.asarray(denominator, dtype=float)
    names = list(numerators)
    # each unit's sums: column 0 the denominator, then each numerator; a resample's sums are one product with them
    per_unit = np.column_stack([np.bincount(at, weights=den, minlength=k)]
                               + [np.bincount(at, weights=np.asarray(numerators[m], dtype=float), minlength=k)
                                  for m in names])
    sums = np.concatenate([w @ per_unit for w in weights(k, seed, n)])
    out = {}
    for j, name in enumerate(names, start=1):
        with np.errstate(invalid="ignore", divide="ignore"):
            lo, hi = ends(np.where(sums[:, 0] > 0, sums[:, j] / sums[:, 0], np.nan))
        out[name] = nan if lo is None else (lo, hi)
    return out


def median_interval(values, units, seed, b=B):
    """(low, high) of the median of `values`, where `units[i]` (0 to the number of units less one) is the unit value
    `i` belongs to, by the bootstrap over the units (module docstring): a resample's median is the middle value of
    the values it draws, each drawn as many times as its unit, the mean of the two middle values for an even count
    (as `statistics.median`); (None, None) where there is no value."""
    v, u = np.asarray(values, dtype=float), np.asarray(units, dtype=int)
    if not len(v):
        return None, None
    order = np.argsort(v, kind="stable")
    v, u = v[order], u[order]
    meds = []
    for w in weights(int(u.max()) + 1, seed, b):
        drawn = np.cumsum(w[:, u], axis=1)  # values drawn up to each sorted value, per resample
        total = drawn[:, -1]
        low = (drawn > ((total - 1) // 2)[:, None]).argmax(axis=1)  # the value at the middle position (from 0)
        high = (drawn > (total // 2)[:, None]).argmax(axis=1)
        meds.append((v[low] + v[high]) / 2)
    return ends(np.concatenate(meds))
