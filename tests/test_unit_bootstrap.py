"""The bootstrap over the fold's units (`experiments/unit_bootstrap.py`)."""
import math

import numpy as np


def test_the_shares_of_one_call_have_the_interval_of_each_units_sums_on_one_seed():
    """`share_intervals` gives, for each share of the rows, the interval `share_interval` gives on each unit's sums
    (the units being the sorted distinct labels) with the same resamples and seed; one seed gives one interval; a share
    without rows has none."""
    from idtrack_reproducibility.experiments import unit_bootstrap as UB
    rng = np.random.default_rng(3)
    labels = rng.choice([f"P{i}" for i in range(12)], size=90)
    right = rng.random(90) < 0.4
    judged = (rng.random(90) < 0.8).astype(float)
    out = UB.share_intervals(labels, {"right": right, "judged_right": right & (judged > 0)}, judged, n=500, seed=7)
    units = sorted(set(labels))
    k = [sum(r & (j > 0) for r, j, u in zip(right, judged, labels) if u == x) for x in units]
    n = [sum(j for j, u in zip(judged, labels) if u == x) for x in units]
    assert out["judged_right"] == UB.share_interval(k, n, 7, b=500)
    k_all = [sum(r for r, u in zip(right, labels) if u == x) for x in units]
    assert out["right"] == UB.share_interval(k_all, n, 7, b=500)
    assert UB.share_intervals(labels, {"right": right}, judged, n=500, seed=7)["right"] == out["right"]
    ones = UB.share_intervals(labels, {"right": right}, n=500, seed=7)["right"]
    assert ones == UB.share_interval(k_all, [sum(1 for u in labels if u == x) for x in units], 7, b=500)
    assert all(math.isnan(x) for x in UB.share_intervals([], {"right": []}, n=10)["right"])
