"""The legacy task of the crossmodal experiment: its judge by the data and its tumour samples, on fixtures."""
from idtrack_reproducibility.experiments.crossmodal.legacy import judge, units


def test_judge_classes():
    best, comp, expr = "G1", frozenset({"G1", "G2"}), {"G1", "G2", "G3"}
    assert judge.classify(frozenset(), best, comp, expr) == "none"
    assert judge.classify(frozenset({"G1"}), best, comp, expr) == "right"
    assert judge.classify(frozenset({"G2"}), best, comp, expr) == "indeterminate"
    assert judge.classify(frozenset({"G3"}), best, comp, expr) == "another"
    assert judge.classify(frozenset({"G9"}), best, comp, expr) == "unjudged"
    assert judge.classify(frozenset({"G1", "G3"}), best, comp, expr) == "tie"
    assert judge.classify(frozenset({"G3", "G2"}), best, comp, expr) == "another"
    assert judge.classify(frozenset({"G8", "G9"}), best, comp, expr) == "unjudged"


def test_tumour_samples_only():
    cols = ["TCGA-AA-0001-01A", "TCGA-AA-0001-11A", "TCGA-AA-0002-06A", "TCGA-AA-0003-10B"]
    assert units.tumours(cols) == ["TCGA-AA-0001-01A", "TCGA-AA-0002-06A"]


def test_zrank_is_spearman():
    import numpy as np

    a = np.array([[1.0, 2.0, 3.0, 4.0], [4.0, 3.0, 2.0, 1.0], [1.0, 1.0, 1.0, 1.0]])
    z = units.zrank(a)
    assert abs(float(z[0] @ z[0]) - 1) < 1e-6
    assert abs(float(z[0] @ z[1]) + 1) < 1e-6
    assert float(abs(z[2]).sum()) == 0.0
