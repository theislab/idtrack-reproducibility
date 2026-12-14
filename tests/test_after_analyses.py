"""The three analyses made after the opening whose rows are parts 5.10 to 5.12: their functions on small inputs."""

from __future__ import annotations

import hashlib

import numpy as np
import scipy.sparse as sp
import scipy.stats

from idtrack_reproducibility.experiments.survey import opening_tests as OT
from idtrack_reproducibility.experiments.survey import statements_read as SR
from idtrack_reproducibility.experiments.uc_lists import shared_references as SH


def test_the_key_of_a_gene_set_is_the_censuss():
    doc = {"ids": ["ENSG2", "ENSG1"], "symbols": ["B", "A"]}
    assert SH.idset_key(doc) == hashlib.sha256(b"ENSG1\nENSG2").hexdigest()[:20]
    assert SH.idset_key({"symbols": ["B", "A"]}) == hashlib.sha256(b"A\nB").hexdigest()[:20]


def test_a_list_is_named_throughout_only_where_every_id_has_a_name():
    assert SH.named_throughout({"ids": ["a", "b"], "pairs": [["a", "X"], ["b", "Y"]]})
    assert not SH.named_throughout({"ids": ["a", "b"], "pairs": [["a", "X"], ["b", ""]]})
    assert not SH.named_throughout({"ids": [], "pairs": []})


def test_the_tally_scores_by_the_experiments_rule():
    truth = [dict(row="0", token="A", truth_class="alive", truth_target="g1"),
             dict(row="1", token="B", truth_class="alive", truth_target="g2"),
             dict(row="2", token="C", truth_class="none", truth_target=""),
             dict(row="3", token="D", truth_class="alive", truth_target="g4"),
             dict(row="4", token="D", truth_class="alive", truth_target="g5")]
    answer = {"0": "g1", "1": "g9 g2", "2": "", "3": "g4", "4": "g5"}
    ans = {row: {r: {"answer": a} for r in SH.REPORTED} for row, a in answer.items()}
    ans["1"]["exact_target"] = {"answer": ""}
    got = SH.tally(truth, ans)
    assert got["exact_target"]["scored_n"] == 2 and got["exact_target"]["scored_none"] == 1
    assert got["idtrack_given"]["scored_right"] == 1 and got["idtrack_given"]["scored_several"] == 1
    assert got["idtrack_given"]["issue_n"] == 1 and got["idtrack_given"]["issue_several"] == 1
    assert got["idtrack_given"]["undecided_none"] == 1
    assert got["idtrack_given"]["undecided_repeated_in_list"] == 2


def test_the_pooled_shares_weigh_references_by_their_series():
    base = dict(organism="homo_sapiens", route="idtrack_given", fold="open", unit="u", at_issue=0,
                **{f"at_issue_{o}": 0 for o in SH.OUTCOMES})
    refs = [dict(base, unit="u1", series_carrying=3, scored=10, right=10, wrong=0, several=0, none=0),
            dict(base, unit="u2", series_carrying=1, scored=10, right=0, wrong=10, several=0, none=0)]
    rows = [r for r in SH.pooled(refs, 50, 1) if r["organism"] == "homo_sapiens" and r["route"] == "idtrack_given"
            and r["rows"] == "scored" and r["half"] == "open"]
    assert rows and rows[0]["right"] == 10 and rows[0]["n"] == 20
    assert rows[0]["right_share"] == 0.5 and rows[0]["right_weighted"] == 0.75


def _two_samples(seed=0):
    rng = np.random.default_rng(seed)
    counts = sp.csr_matrix(rng.poisson(rng.uniform(0.05, 3, size=(30, 1)), size=(30, 40)).astype(float))
    library = np.asarray(counts.sum(axis=0)).ravel() + 1
    return OT.normalized(counts, library, OT.SCALE), [f"g{i:02d}" for i in range(30)]


def test_the_rank_sum_test_is_scipys_on_the_kept_genes():
    x, keys = _two_samples()
    got = OT.wilcoxon(x, 15, keys, dict(min_pct=0.0, logfc_threshold=0.0))
    dense = x.toarray()
    for r in got:
        g = keys.index(r["key"])
        want = scipy.stats.mannwhitneyu(dense[g, :15], dense[g, 15:], alternative="two-sided", method="asymptotic",
                                        use_continuity=True).pvalue
        assert np.isclose(r["p"], want, equal_nan=True)
    assert all(abs(r["lfc"]) >= 0.25 for r in OT.wilcoxon(x, 15, keys, OT.SEURAT["seurat4"]))


def test_the_t_statistic_is_welchs():
    x, keys = _two_samples(1)
    dense = x.toarray()
    for r in OT.ttest(x, 15, keys):
        g = keys.index(r["key"])
        want = scipy.stats.ttest_ind(dense[g, :15], dense[g, 15:], equal_var=False).statistic
        assert np.isclose(r["t"], want if np.isfinite(want) else 0.0)


def test_the_rankings_break_ties_as_the_rule_says():
    res = [dict(key="b", p=0.0, lfc=-2.0), dict(key="a", p=0.0, lfc=1.0), dict(key="c", p=0.1, lfc=5.0)]
    r = OT.rankings_wilcoxon(res)
    assert r["abs"] == ["b", "a", "c"] and r["signed"] == ["a", "b", "c"]
    t = OT.rankings_ttest([dict(key="a", t=1.0), dict(key="b", t=-3.0), dict(key="c", t=2.0)])
    assert t["older"][0] == "c" and t["newer"][0] == "b" and t["abs"] == ["b", "c", "a"]


def test_the_sentence_holding_the_statement_is_found():
    text = "Reads were aligned with Cell Ranger. Genes were annotated with Ensembl 93. Cells were filtered."
    assert SR.sentence(text, "ensembl 93") == "Genes were annotated with Ensembl 93."
    assert SR.CLASSES[0] == "stated_for_this_list" and "undecided" in SR.CLASSES


def test_the_draw_gives_the_smaller_class_its_least_and_the_rest_in_proportion():
    from idtrack_reproducibility.experiments.survey import unstated_read as UR

    assert UR.allocation({"a": 23814, "b": 5337}) == {"b": 50, "a": 150}
    assert UR.allocation({"a": 100, "b": 100}) == {"a": 100, "b": 100}
    assert UR.allocation({"a": 300, "b": 100}) == {"b": 50, "a": 150}


def test_the_stratified_interval_holds_the_estimate_and_widens_with_fewer_entries():
    from idtrack_reproducibility.experiments.survey import unstated_read as UR

    est, lo, hi = UR.stratified(100, 1000, [(600, 0, 150), (300, 0, 50)], draws=20000)
    assert est == lo == 0.1 and hi > est
    est, lo, hi = UR.stratified(100, 1000, [(600, 15, 150), (300, 5, 50)], draws=20000)
    assert abs(est - 0.19) < 1e-12 and lo < est < hi
    _, lo2, hi2 = UR.stratified(100, 1000, [(600, 3, 30), (300, 1, 10)], draws=20000)
    assert hi2 - lo2 > hi - lo


def test_an_entry_is_read_without_the_fields_that_hold_no_text_and_without_tables():
    from idtrack_reproducibility.experiments.survey import unstated_read as UR

    soft = "\n".join(["^SERIES = GSE1", "!Series_title = A study", "!Series_contact_email = x@y",
                      "!Series_summary = Reads were aligned to GRCh38 (Ensembl 98).", "^SAMPLE = GSM1",
                      "!Sample_title = cell line 1", "!Sample_data_processing = Cell Ranger 7.1",
                      "!sample_table_begin", "ID_REF\tVALUE", "g1\t3", "!sample_table_end", "^SAMPLE = GSM2",
                      "!Sample_title = cell line 2", "!Sample_data_processing = Cell Ranger 7.1",
                      "^PLATFORM = GPL1", "!Platform_title = an instrument"]).encode()
    records, cut = UR.soft_records(soft)
    assert not cut and not any(t.startswith("g1") for *_x, t in records)
    text, n = UR.packet("GSE1", records)
    assert "contact" not in text and "instrument" not in text and "Ensembl 98" in text
    assert "!Sample_data_processing (2 of 2): Cell Ranger 7.1" in text
    assert "(2 variants in digits, 2 lines; the first): cell line 1" in text
    assert n == 6


def test_a_cut_draws_the_scored_rows_by_its_seed_in_the_lists_order():
    from idtrack_reproducibility.experiments.uc_lists import shared_references_cut as SC

    truth = ([dict(row=str(i), token=f"G{i}", truth_class="alive") for i in range(3000)]
             + [dict(row="3000", token="G1", truth_class="alive"), dict(row="3001", token="X", truth_class="none")])
    rows = SC.scored_rows(truth)
    assert "1" not in rows and "3000" not in rows and "3001" not in rows and len(rows) == 2999
    a, b = SC.cut(rows, "c1"), SC.cut(rows, "c1")
    assert a == b and len(a) == SC.N and a == sorted(a, key=int) and SC.cut(rows, "c2") != a
    assert SC.cut(rows[:10], "c1") == rows[:10]


def test_the_cuts_dating_is_set_against_the_whole_lists():
    from idtrack_reproducibility.experiments.uc_lists import shared_references_cut as SC

    assert [SC.relation(c, w) for c, w in (("98", "98"), ("98", "93-98"), ("93-98", "98"), ("90-95", "93-98"),
                                           ("80", "98"), ("", "98"), ("98", ""), ("", ""))] == list(SC.RELATIONS)


def test_a_sample_goes_to_the_toolkits_with_one_feature_per_name_summed():
    from idtrack_reproducibility.experiments.survey import opening_toolkits as OK

    side = dict(feats=[("E1", "A"), ("E2", "B"), ("E3", "A")],
                matrix=sp.csr_matrix(np.array([[1.0, 0.0], [2.0, 3.0], [4.0, 5.0]])))
    m, keys = OK.per_sample(side, 1)
    assert keys == ["A", "B"] and m.toarray().tolist() == [[5.0, 5.0], [2.0, 3.0]]
    m, keys = OK.per_sample(side, 0)
    assert keys == ["E1", "E2", "E3"] and m.shape == (3, 2)


def test_the_share_with_no_means_is_the_complement_of_the_share_that_state_or_name_a_release():
    from idtrack_reproducibility.experiments.survey import unstated_read as UR
    from idtrack_reproducibility.paper import after as A
    from idtrack_reproducibility.paper.after import part13_unstated as P13

    got = UR.stratified(100, 1000, [(600, 15, 150), (300, 5, 50)], draws=20000)
    est, lo, hi = P13._complement(got)
    assert abs(est + got[0] - 1) < 1e-12 and abs(lo + got[2] - 1) < 1e-12 and abs(hi + got[1] - 1) < 1e-12
    assert lo < est < hi
    names = [n for r in A.DECLARED["5.13"].values() for n in r]
    assert len(names) == len(set(names)) == 31
    assert {"after.survey.unstated_entries.universe.no_means", "after.survey.unstated_entries.dated.no_means",
            "after.survey.unstated_entries.read"} <= set(names)
