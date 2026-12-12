"""Parts 5.5 to 5.8 of the table of analyses made after the opening (`paper/after/part5_record_sequence.py`,
`part6_names.py`, `part7_crossmodal.py`, `part8_lists_portal_models.py`): their pure rules, on small rows made here,
with no data root."""
import gzip

import pytest

from idtrack_reproducibility.paper.after import part5_record_sequence as P5
from idtrack_reproducibility.paper.after import part6_names as P6
from idtrack_reproducibility.paper.after import part7_crossmodal as P7
from idtrack_reproducibility.paper.after import part8_lists_portal_models as P8


def line(**kw):
    base = dict(idtrack_n=1, idtrack_verdict="same", seq_class="one", seq_named="G1", record="none",
                idtrack_route="inferred")
    base.update(kw)
    return base


# ---- part 5.5 ----------------------------------------------------------------------------------------------------


def test_outcome_separates_exact_tie_another_and_nothing():
    assert P5.outcome(line()) == "exact"
    assert P5.outcome(line(idtrack_n=3)) == "tie"
    assert P5.outcome(line(idtrack_verdict="part")) == "another"
    assert P5.outcome(line(idtrack_verdict="elsewhere", idtrack_n=2)) == "another"
    assert P5.outcome(line(idtrack_n=0, idtrack_verdict="")) == "nothing"
    assert P5.outcome(line(idtrack_verdict="no_answer")) == "nothing"


def test_one_gene_and_the_inferred_population():
    assert P5.one_gene(line())
    assert P5.one_gene(line(seq_class="dominant"))
    assert not P5.one_gene(line(seq_class="several"))
    assert not P5.one_gene(line(seq_named="G1;G2"))
    assert not P5.one_gene(line(seq_named=""))
    rows = [line(), line(record="gene"), line(idtrack_route="recorded"), line(idtrack_n=0), line(seq_class="none")]
    assert P5.inferred_answers(rows) == [rows[0]]


def test_bar_verdict_reads_wilson_ends_against_the_bar():
    assert P5.bar_verdict(135, 138) == "holds"
    assert P5.bar_verdict(29, 31) == "short"
    assert P5.bar_verdict(28, 35) == "fails"


def test_lowest_control_skips_pairs_without_a_value():
    rows = [dict(release="1", sens_same="0.9"), dict(release="2", sens_same=""), dict(release="3", sens_same="0.5")]
    assert P5.lowest_control(rows)["release"] == "3"
    assert P5.lowest_control([dict(sens_same="")]) is None


def test_misses_by_group_orders_by_misses_and_leaves_out_the_total():
    rows = [dict(kind="all", group="all", judged="10", pos_same="5"),
            dict(kind="all", group="lncrna", judged="6", pos_same="2"),
            dict(kind="all", group="protein_coding", judged="4", pos_same="3"),
            dict(kind="all", group="pseudogene", judged="0", pos_same="0"),
            dict(kind="one", group="lncrna", judged="6", pos_same="0")]
    assert P5.misses_by_group(rows) == [("lncrna", 4, 6), ("protein_coding", 1, 4)]


def test_fasta_names_reads_the_first_word_of_each_header(tmp_path):
    p = tmp_path / "g.fa.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(">1 dna:chromosome chromosome:oryCun2:1:1:100:1 REF\nACGT\n>GL018700 dna:scaffold\nAC\n")
    assert P5.fasta_names(p) == {"1", "GL018700"}


def test_situation_cells_keep_the_second_population():
    base = dict(half="sealed", organism="homo_sapiens", truth="committees", cls="half", judged_units="31", judged="31")
    rows = [base, dict(base, half="both"), dict(base, organism="all"), dict(base, truth="sequence"),
            dict(base, cls="apart"), dict(base, judged_units="29"), dict(base, truth="molecules", organism="mus_musculus")]
    assert P5.situation_cells(rows) == [rows[0], rows[-1]]


def test_tier2_splits_put_lines_without_a_gene_first():
    assert P5.idtrack_split(line(seq_class="none", idtrack_verdict="same")) == "no_gene"
    assert P5.idtrack_split(line()) == "exact"
    assert P5.idtrack_split(line(idtrack_n=2)) == "tie"
    assert P5.idtrack_split(line(idtrack_verdict="copy")) == "copy"
    assert P5.idtrack_split(line(idtrack_verdict="part")) == "part"
    assert P5.idtrack_split(line(idtrack_verdict="elsewhere")) == "elsewhere"
    assert P5.walk_split(dict(seq_class="none", tier2_verdict="same")) == "no_gene"
    assert P5.walk_split(dict(seq_class="one", tier2_verdict="same")) == "right"
    assert P5.walk_split(dict(seq_class="several", tier2_verdict="touch")) == "touch"
    assert set(P5.CLASSES) >= {"exact", "tie", "right", "copy", "part", "touch", "elsewhere", "no_gene"}


def unit(**kw):
    base = dict(gene_id="G", read="100", half="sealed", in_cell="1", in_lines="0", holder="0", genes="A",
                truth_kind="one", truth_gene="A", region="primary", record="none", tier2_verdict="no_answer")
    base.update(kw)
    return base


def test_rule_score_and_cell_counts_follow_the_reliability_rule():
    assert P5.rule_score(["A"], "A") == (1.0, 1)
    assert P5.rule_score(["A", "B"], "A") == (0.5, 0)
    assert P5.rule_score(["B"], "A") == (0.0, 0)
    assert P5.rule_score([""], "A") == (0.0, 0)
    units = [unit(), unit(genes="A;B"), unit(genes="B"), unit(truth_kind="several", truth_gene=""),
             unit(truth_kind="", truth_gene="")]
    assert P5.cell_counts(units) == dict(units=5, no_truth_one_gene=2, judged=3, right=1.5, right_exact=1)


def test_halves_and_what_the_lines_say_of_a_unit():
    assert P5.in_half(unit(), "sealed") and P5.in_half(unit(), "both") and not P5.in_half(unit(), "open")
    assert not P5.in_half(unit(half=""), "both")
    assert P5.cell_line(unit(in_lines="1")) == "lines"
    assert P5.cell_line(unit(region="patch")) == "not_primary"
    assert P5.cell_line(unit()) == "record_none"
    assert P5.cell_line(unit(record="gene")) == "record_gene"
    assert P5.cell_line(unit(record="transcript_or_translation", tier2_verdict="copy")) == "tier2_copy"


# ---- part 5.6 ----------------------------------------------------------------------------------------------------


def test_width_of_a_band():
    assert P6.width("55-103") == 49
    assert P6.width("87") == 1


def test_band_widths_skip_papers_without_a_band():
    rows = [dict(band="48|49|50"), dict(band=""), dict(band="|"), dict(band="110")]
    assert P6.band_widths(rows) == [3, 1]


def test_one_refuses_none_or_several():
    rows = [dict(a="1", b="x"), dict(a="1", b="y")]
    assert P6.one(rows, a="1", b="y") == rows[1]
    with pytest.raises(ValueError):
        P6.one(rows, a="1")
    with pytest.raises(ValueError):
        P6.one(rows, a="2")


# ---- part 5.7 ----------------------------------------------------------------------------------------------------


def test_within_counts_by_size_in_points():
    assert P7.within([0.01, -0.01, 0.0101, -0.02, 0.0], 1) == 3
    assert P7.within([0.01, -0.01, 0.0101, -0.02, 0.0], 2) == 5


def test_below_zero_needs_the_whole_interval_under_zero():
    rows = [dict(right_diff_high_unit="-0.001"), dict(right_diff_high_unit="0.0"), dict(right_diff_high_unit="nan"),
            dict(right_diff_high_unit="")]
    assert P7.below_zero(rows) == rows[:1]


def test_has_ncbi_id():
    assert P7.has_ncbi_id("TP53|7157")
    assert not P7.has_ncbi_id("AGMO|")
    assert not P7.has_ncbi_id("X|0")
    assert not P7.has_ncbi_id("Y")


def test_best_single_reads_only_routes_of_one_source():
    rows = [dict(route="idtrack", role="idtrack", right_share="0.99"),
            dict(route="coalesced", role="coalesced", right_share="0.98"),
            dict(route="committee", role="source", right_share="0.9"),
            dict(route="alias", role="own_key", right_share="0.95"),
            dict(route="seq", role="ceiling", right_share="1.0")]
    assert P7.best_single(rows)["route"] == "alias"


def test_unit_boot_brackets_the_share():
    units = {f"u{i}": [1.0, 0.0] if i % 2 else [1.0] for i in range(40)}
    lo, hi = P7.unit_boot(units, draws=200)
    share = sum(sum(v) for v in units.values()) / sum(len(v) for v in units.values())
    assert lo <= share <= hi
    assert P7.unit_boot(units, draws=200) == (lo, hi)


# ---- part 5.8 ----------------------------------------------------------------------------------------------------


def test_ci_reads_a_written_interval():
    assert P8.ci("(-0.00261, 0.00236)") == (-0.00261, 0.00236)


def test_distinct_lists_count_equal_lists_once():
    lists = {"a": ["G1", "G2"], "b": ["G1", "G2"], "c": ["G2", "G1"]}
    assert P8.distinct_lists(lists) == 2


def test_largest_merged_reads_only_merged_ids_with_a_count():
    rows = [dict(record_class="merged_into_present", census_nnz="10", name="A"),
            dict(record_class="merged_into_present", census_nnz="absent", name="B"),
            dict(record_class="replaced", census_nnz="99", name="C"),
            dict(record_class="merged_into_present", census_nnz="12", name="D")]
    assert P8.largest_merged(rows)["name"] == "D"
