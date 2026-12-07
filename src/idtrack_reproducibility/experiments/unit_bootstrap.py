"""The bootstrap over the fold's units (docs/fold.md, "Which half each stated number reads", point 1).

Where a unit of the fold contributes more than one row to a share (several lists of one series, the ids of one lineage
in many releases), the rows of a unit are not independent, and an interval over rows is too narrow. The interval of
such a share is the percentile interval of a bootstrap that resamples the units with all their rows: `B` resamples of
as many units as there are, drawn with replacement from a generator seeded by the caller's seed, the share computed on
each resample's rows, and the 2.5th and 97.5th percentiles of the resampled shares (the sorted values at `int(0.025 *
B)` and `int(0.975 * B) - 1`, as the medians' intervals of the experiments) its low and high ends. The estimate and
its counts are those of the rows; only the interval is the bootstrap's.

`resamples` draws the units of every resample (index arrays, in blocks), `weights` turns them into how many times each
unit is drawn, and `share_interval` gives the interval of a share from each unit's numerator and denominator, all
resamples at once.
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
