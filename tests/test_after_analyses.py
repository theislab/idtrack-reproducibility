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
