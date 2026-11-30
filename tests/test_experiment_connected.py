"""Tests of the connected experiment's rules, on small fixtures (docs/experiments/connected.md)."""
import hashlib
import os
import types

import numpy as np

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.connected import common as C
from idtrack_reproducibility.experiments.connected import controls, pairs, score, truth

HERE = os.path.join(os.path.dirname(__file__), "..", "src", "idtrack_reproducibility", "experiments", "connected")


def test_fold_is_the_papers_salted_hash():
    for unit in ("P04637", "730418", "NP_001001705"):
        odd = int(hashlib.sha256(("idtrack-fold-2026-11-30:" + unit).encode()).hexdigest()[:8], 16) % 2 == 1
        assert FO.fold(unit) == ("sealed" if odd else "open")


def test_one_rule_scores_one_answer():
    assert score.classify("G1", "genes", "G1;G2") == "right"
    assert score.classify("G1;G2", "genes", "G1;G2") == "right"
    assert score.classify("G1;G3", "genes", "G1") == "tie_with_right"
    assert score.classify("G3", "genes", "G1") == "other_gene"
    assert score.classify("", "genes", "G1") == "wrongly_unanswered"
    assert score.classify("G1", "none", "") == "answered_truth_none"
    assert score.classify("", "none", "") == "rightly_unanswered"
    assert score.classify("G1", "undecided", "") == "undecided"


def test_truth_of_a_unit():
    row = dict(family="uniprot_unreviewed", record_status="deleted", record_answer="none", record_genes="",
               sequence_match="exact", sequence_genes="G1")
    assert score.unit_truth(types.SimpleNamespace(**row))[:2] == ("none", "")  # the maker's declaration first
    row.update(record_status="primary", record_answer="undecided")
    assert score.unit_truth(types.SimpleNamespace(**row)) == ("genes", "G1", "sequence")
    row.update(sequence_match="none", sequence_genes="")
    assert score.unit_truth(types.SimpleNamespace(**row))[0] == "undecided"  # a live entry no translation encodes
    row = dict(family="ncbi_gene", record_status="replaced", record_answer="genes", record_genes="G2",
               sequence_match="", sequence_genes="")
    assert score.unit_truth(types.SimpleNamespace(**row)) == ("genes", "G2", "record")


def test_ncbi_history_is_followed_to_its_end():
    current = {"30": "protein-coding"}
    history = {"10": "20", "20": "30", "40": "-", "50": "60"}
    assert truth.ncbi_resolve("30", current, history) == ("current", "30")
    assert truth.ncbi_resolve("10", current, history) == ("replaced", "30")
    assert truth.ncbi_resolve("40", current, history) == ("withdrawn", None)
    assert truth.ncbi_resolve("50", current, history) == ("replaced_to_absent", None)
    assert truth.ncbi_resolve("70", current, history) == ("absent_from_files", None)


def test_wilson_interval():
    lo, hi = score.wilson(50, 100)
    assert abs(lo - 0.4038) < 1e-3 and abs(hi - 0.5962) < 1e-3
    assert np.isnan(score.wilson(0, 0)[0])


def test_controls_classes():
    assert controls.compare("G1", "G1", "") == "identical"
    assert controls.compare("G1;P1", "G1", "P1") == "table_genes_on_alternative_loci"
    assert controls.compare("G1;G2", "G1", "") == "one_of_several"
    assert controls.compare("G1", "G1;G2", "") == "tie_beyond_table"
    assert controls.compare("G1", "G2", "") == "other_gene"
    assert controls.compare("G1", "", "") == "unanswered"


def test_mixture_bounds():
    rng = np.random.default_rng(1)
    agreed, null = rng.normal(0.5, 0.15, 4000), rng.normal(0.0, 0.15, 4000)
    private = np.concatenate([rng.normal(0.5, 0.15, 800), rng.normal(0.0, 0.15, 200)])  # a fifth wrong
    lo, mid, hi = pairs.bounds(private, agreed, null)
    assert lo <= mid <= hi
    assert 0.1 < mid < 0.3
    assert pairs.bounds(agreed[:500], agreed, null)[1] < 0.06


def test_thresholds_fixed_in_advance():
    with open(os.path.join(HERE, "thresholds.toml"), "rb") as fh:
        digest = hashlib.sha256(fh.read()).hexdigest()
    assert digest == "7717375e529e59a13625b41a1c22cb87d832665719b7f62c30248d5216da2a24"
