"""Experiment `joins`, part A, on the invented history of test_experiment_record's store (no real data, no idtrack)."""
import collections

from idtrack_reproducibility.experiments.joins import pairs as PA

from test_experiment_record import A, B, C, D, F, G, B0, hist, store  # noqa: F401  (fixtures)


def test_pair_routes(hist):
    P = PA.Pairs(hist, None, None, None)
    cont = P.conts(1)
    info = P.info(1, cont, {})
    rows, alone, _ = P.pair(1, 3, cont, info)
    by = {(r["route"], r["list"]): r for r in rows if r["stratum"] == "all:all" and r["gene_set"] == "all"}
    sym = by[("symbol", "all")]
    assert sym["swapped"] == 1 and sym["kept"] == 1 and sym["lost_replaced"] == 1 and sym["lost_replaced_t2"] == 1
    ra = by[("release_aware", "all")]
    assert ra["kept"] == 3 and ra["lost_replaced_t2"] == 1 and ra["harm"] == 0
    idr = by[("id", "all")]
    assert idr["kept"] == 0 and idr["lost_replaced"] == 3
    al = [r for r in alone if r["list"] == "all" and r["gene_set"] == "all" and r["names"] == "all"][0]
    assert al["shared_names"] == 2 and al["on_other_ids"] == 2 and al["old_id_absent"] == 2


def test_classify_place_classes():
    gene_there = lambda: ("gene_there", ["x"])  # noqa: E731
    assert PA.classify({"x"}, set(), "none", "a", set(), set(), "n", gene_there) == "matched_same_place"
    assert PA.classify({"y"}, set(), "none", "a", set(), set(), "n", gene_there) == "swapped_by_place"
    assert PA.classify(set(), set(), "none", "a", set(), set(), "n", gene_there) == "lost_retired_gene_there"
    assert PA.classify(set(), set(), "none", "a", set(), {"z"}, "n", gene_there) == "lost_left_out_by_filter"
    assert PA.classify(set(), set(), "gene", "a", {"a"}, set(), "", gene_there) == "lost_no_symbol"
