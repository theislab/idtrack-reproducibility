"""The paper's numbers: names in papers and in deposits (`keys`): the gene lists deposited with symbols alone
(`uc_lists`), the instance the paper opens on (`survey`'s instance file), the names printed with primers and the
published signatures (`uc_lncrna`), the genes association studies report (`uc_gwas`), and Figure 3's words."""
from __future__ import annotations

from idtrack_reproducibility.experiments.survey import case as SURVEY_CASE
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.numbers import Declare, published, sealed

INSTANCE = published("survey", f"records/census/instance_{SURVEY_CASE.SERIES}.json")
"""The instance the paper opens on: two samples of one public series joined by name and by gene id, and IDTrack's
reading of the rows whose gene id is of the open half (`survey/instance.py`, step `instance_opening`). The joins
without a tool count every row (`all`); IDTrack's reading is of the open half (`open`)."""
INSTANCE_TOP = "src/idtrack_reproducibility/experiments/survey/instance.py"
"""The module whose constant `TOP` is the number of largest differences looked at."""

POOLED = sealed("uc_lists", "derived/scores/{label}/pooled_sealed.tsv")
"""The deposits' shares pooled over the held-out inputs per class of input, organism and route."""
ENDTOEND = "derived/endtoend/{label}/GSE163837/"
"""The end-to-end deposit, chosen by rule among the open symbol-only deposits."""
EXAMPLES = published("uc_lists", "derived/scores/{label}/examples.tsv")
"""The named examples of the open half, by a rule fixed before looking."""

HEADLINE = sealed("uc_lncrna", "scores/{label}/headline_sealed.tsv")
PAIRED = sealed("uc_lncrna", "scores/{label}/paired_sealed.tsv")
DATED = sealed("uc_lncrna", "scores/{label}/dated_sealed.tsv")
SIGNATURES = sealed("uc_lncrna", "signatures/{label}/summary_sealed.tsv")
SIGNATURES_PUBLISHED = published("uc_lncrna", "signatures/{label}/summary.tsv")
CASES = published("uc_lncrna", "scores/{label}/cases.tsv")

RATES = sealed("uc_gwas", "scores/{label}/rates_sealed.tsv")
GWAS_PAIRED = sealed("uc_gwas", "scores/{label}/paired_sealed.tsv")
YEARS = sealed("uc_gwas", "scores/{label}/years_sealed.tsv")
PAPERS = sealed("uc_gwas", "scores/{label}/papers_sealed.tsv")
TREND = sealed("uc_gwas", "scores/{label}/trend_sealed.tsv")
CONTROL = published("uc_gwas", "scores/{label}/control.tsv")

ORGANISMS = (("homo_sapiens", ""), ("mus_musculus", "_mouse"))
"""The organisms of the deposits, and the suffix of a key of the mouse deposits."""


def declare(d: Declare) -> None:
    """Declare this part's numbers."""
    _instance(d)
    _lists(d)
    _primers(d)
    _signatures(d)
    _places(d)


def _instance(d: Declare) -> None:
    """The instance: the joins without a tool over every row (both halves), IDTrack's reading on the open half."""
    d.json("uc_lists.instance_top", INSTANCE_TOP, V.count(), "none", "design", "TOP",
           note="the largest differences between the two samples that are looked at")
    every = ("measures", "log2_ratio")
    d.json("uc_lists.instance_same_gene", INSTANCE, V.count(), "both", "no_idtrack", *every, "one_gene_two_names",
           paired=("uc_lists.instance_top",),
           note="of the largest differences by fold, those that are one gene under two names")
    d.json("uc_lists.instance_old_name_molecules", INSTANCE, V.count(), "both", "no_idtrack", *every, "top",
           "GNB2L1", "molecules", "older", note="molecules under the older name in the older sample")
    d.json("uc_lists.instance_new_name_molecules", INSTANCE, V.count(), "both", "no_idtrack", *every, "top",
           "RACK1", "molecules", "newer", note="molecules under the newer name in the newer sample")
    d.json("uc_lists.instance_remain_by_id", INSTANCE, V.count(), "both", "no_idtrack", *every, "remain_by_id",
           paired=("uc_lists.instance_top",),
           note="of the largest differences by fold, those that remain when the samples are joined by gene id")
    d.json("uc_lists.instance_same_gene_absolute", INSTANCE, V.count(), "both", "no_idtrack", "measures",
           "per_million_difference", "one_gene_two_names", paired=("uc_lists.instance_top",),
           note="of the largest differences by molecules per million, those that are one gene under two names")
    read = ("idtrack_names_only",)  # IDTrack's reading of the instance, on the rows of the open half alone
    d.json("uc_lists.instance_names_alone_rows", INSTANCE, V.count(), "open", "case", *read, "judged_units",
           note="rows of the first list whose gene id is of the open half, read by IDTrack from their names alone")
    d.json("uc_lists.instance_names_alone_own_rows", INSTANCE, V.count(), "open", "case", *read, "rows_older_to_newer",
           "meet_same_gene", paired=("uc_lists.instance_names_alone_rows",),
           note="of them, the rows that meet their own gene's row")
    d.json("uc_lists.instance_names_alone_another", INSTANCE, V.count(), "open", "case", *read, "rows_older_to_newer",
           "meet_on_another_genes_row", paired=("uc_lists.instance_names_alone_rows",),
           note="of them, the rows put on another gene's row")
    d.json("uc_lists.instance_names_alone_name_rows", INSTANCE, V.count(), "open", "case", "whole_lists",
           "older_to_newer", "by_name", "meet_same_gene", "open", paired=("uc_lists.instance_names_alone_rows",),
           note="of the same rows, those that meet their own gene's row where their names pair")
    d.json("uc_lists.instance_names_alone_same_gene_read", INSTANCE, V.count(), "open", "case", *read,
           "pairs_read_as_one_gene", paired=("uc_lists.instance_names_alone_pairs",),
           note="of the differing names that are one gene under two names, every gene id of the open half, those "
                "IDTrack reads as one gene")
    d.json("uc_lists.instance_names_alone_pairs", INSTANCE, V.count(), "open", "case", *read,
           "pairs_one_gene_two_names",
           note="the differing names that are one gene under two names, every gene id of the open half")


def _lists(d: Declare) -> None:
    """Deposits of symbols alone given back their gene ids; one table read by three releases; one deposit end to end."""
    for organism, suffix in ORGANISMS:
        cell = {"fold": "sealed", "input": "deposit_order", "organism": organism}
        rate = dict(estimate="right_share", low="lo", high="hi", judged="judged_units", k="right", n="n")
        issue = dict(estimate="at_issue_share", low="at_issue_lo", high="at_issue_hi", judged="judged_units",
                     k="at_issue_right", n="at_issue_n")
        ids = [f"uc_lists.table_{r}_share{suffix}" for r in ("idtrack_undated", "idtrack_dated")]
        d.held(f"uc_lists.table_exact_share{suffix}", POOLED, "sealed", "comparator",
               where=cell | {"route": "exact_target"}, **rate, paired=ids,
               note=f"rows of the held-out deposits read by order ({organism}) given the right gene id by exact "
                    "matching")
        d.held(f"uc_lists.table_updater_share{suffix}", POOLED, "sealed", "comparator",
               where=cell | {"route": "updater_target"}, **rate, paired=ids, note="the same by a symbol updater")
        d.held(f"uc_lists.table_archive_share{suffix}", POOLED, "sealed", "comparator",
               where=cell | {"route": "table_right"}, **rate, paired=ids,
               note="the same by the archived table of the list's own release")
        d.held(ids[0], POOLED, "sealed", "accuracy", where=cell | {"route": "idtrack_undated"}, **rate,
               paired=(f"uc_lists.table_exact_share{suffix}", f"uc_lists.table_updater_share{suffix}"),
               note="the same by IDTrack with no release")
        d.held(ids[1], POOLED, "sealed", "accuracy", where=cell | {"route": "idtrack_selfdated"}, **rate,
               paired=(f"uc_lists.table_exact_share{suffix}", f"uc_lists.table_archive_share{suffix}"),
               note="the same by IDTrack with the list dated by itself")
        unread = [f"uc_lists.unread_idtrack_share{suffix}"]
        d.held(f"uc_lists.unread_updater_share{suffix}", POOLED, "sealed", "comparator",
               where=cell | {"route": "updater_target"}, **issue, paired=unread,
               note="of the rows exact matching does not read right, the share a symbol updater restores")
        d.held(unread[0], POOLED, "sealed", "accuracy", where=cell | {"route": "idtrack_selfdated"}, **issue,
               paired=(f"uc_lists.unread_updater_share{suffix}", f"uc_lists.unread_release_file_share{suffix}"),
               note="the same by IDTrack with the list dated by itself")
        d.held(f"uc_lists.unread_release_file_share{suffix}", POOLED, "sealed", "comparator",
               where=cell | {"route": "table_right_tiers"}, **issue, paired=unread,
               note="the same by the annotation file of the deposit's own release with Ensembl's record followed in "
                    "both tiers")
        name = "human" if organism == "homo_sapiens" else "mouse"
        both_modes = {"fold": "sealed", "input": ["deposit_order", "deposit_set"], "organism": organism}
        d.table(f"uc_lists.idtrack_another_{name}", POOLED, V.count(), "sealed", "accuracy", column="wrong",
                where=both_modes | {"route": "idtrack_selfdated"}, reduce="sum",
                paired=(f"uc_lists.release_file_another_{name}",),
                note="rows of the held-out deposits that IDTrack, the list dated, puts on another gene")
        d.table(f"uc_lists.release_file_another_{name}", POOLED, V.count(), "sealed", "comparator", column="wrong",
                where=both_modes | {"route": "table_right_tiers"}, reduce="sum",
                paired=(f"uc_lists.idtrack_another_{name}",),
                note="the same by the release's own file with Ensembl's record followed in both tiers")
    d.held("fig3.table.exact", POOLED, "sealed", "comparator",
           where={"fold": "sealed", "input": "deposit_order", "organism": "homo_sapiens", "route": "exact_target"},
           estimate="right_share", low="lo", high="hi", judged="judged_units", k="right", n="n",
           paired=("fig3.table.idtrack",), note="as uc_lists.table_exact_share, as Figure 3's heading prints it")
    d.held("fig3.table.idtrack", POOLED, "sealed", "accuracy",
           where={"fold": "sealed", "input": "deposit_order", "organism": "homo_sapiens",
                  "route": "idtrack_selfdated"},
           estimate="right_share", low="lo", high="hi", judged="judged_units", k="right", n="n",
           paired=("fig3.table.exact",), note="as uc_lists.table_idtrack_dated_share, as Figure 3's heading prints it")
    # one table read by the tables of three consecutive releases: an example of the open half chosen by a rule
    one = {"kind": "one_table", "fold": "open"}
    for key, route in (("first_right", "table_before"), ("second_right", "table_right"),
                       ("third_right", "table_after")):
        d.table(f"uc_lists.one_table_{key}", EXAMPLES, V.count(), "open", "case", column="right",
                where=one | {"route": route}, note=f"names of the one table read right by {route}")
    d.table("uc_lists.one_table_names", EXAMPLES, V.count(), "open", "case", column="n",
            where=one | {"route": "table_right"}, note="the names of the one table")
    d.table("fig3.one.names", EXAMPLES, V.count(), "open", "case", column="n", where=one | {"route": "table_right"},
            note="as uc_lists.one_table_names, as Figure 3's heading prints it")
    # one deposit end to end (of the open half; no sealed counterpart)
    summary = published("uc_lists", ENDTOEND + "summary.tsv")
    markers = published("uc_lists", ENDTOEND + "markers.tsv")
    d.table("uc_lists.portal_molecules", summary, V.count(), "open", "no_sealed", column="molecules",
            where={"fold": "open", "route": "exact_pin"}, note="molecules of the deposit's judged rows")
    d.table("uc_lists.portal_name_molecules_right", summary, V.count(), "open", "no_sealed",
            column="molecules_right", where={"fold": "open", "route": "exact_pin"},
            paired=("uc_lists.portal_idtrack_molecules_right",), note="of them, on the right gene when joined by name")
    d.table("uc_lists.portal_idtrack_molecules_right", summary, V.count(), "open", "no_sealed",
            column="molecules_right", where={"fold": "open", "route": "idtrack_undated"},
            paired=("uc_lists.portal_name_molecules_right",), note="the same by IDTrack with no release")
    d.table("uc_lists.portal_markers", markers, V.count(), "open", "no_sealed", column="row",
            where={"fold": "open"}, reduce="count", note="cell-type markers of the deposit")
    d.table("uc_lists.portal_name_markers", markers, V.count(), "open", "no_sealed", column="row",
            where={"fold": "open", "exact_pin": "right"}, reduce="count",
            paired=("uc_lists.portal_idtrack_markers",), note="of them, the markers that reach the right gene by name")
    d.table("uc_lists.portal_idtrack_markers", markers, V.count(), "open", "no_sealed", column="row",
            where={"fold": "open", "idtrack_undated": "right"}, reduce="count",
            paired=("uc_lists.portal_name_markers",), note="the same by IDTrack with no release")


def _primers(d: Declare) -> None:
    """Names printed with primers: the share right with no release, against today's tables and the archives."""
    cell = {"fold": "sealed", "truth": "primer", "stratum": "all"}
    rate = dict(estimate="right_share", low="right_lo", high="right_hi", judged="judged_units", k="right", n="n")
    wrong = dict(estimate="wrong_share", low="wrong_lo", high="wrong_hi", judged="judged_units", k="wrong", n="n")
    idt = cell | {"route": "idtrack_undated"}
    d.table("uc_lncrna.primers_names", HEADLINE, V.count(), "sealed", "accuracy", column="n", where=idt,
            note="held-out questions with a primer truth")
    d.table("uc_lncrna.primers_papers", HEADLINE, V.count(), "sealed", "accuracy", column="papers", where=idt,
            note="their papers")
    d.table("fig3.primers.names", HEADLINE, V.count(), "sealed", "accuracy", column="n", where=idt,
            note="as uc_lncrna.primers_names, as Figure 3's heading prints it")
    for key, route, kind in (("committee", "hgnc", "comparator"), ("idtrack", "idtrack_undated", "accuracy"),
                             ("newest", "newest", "comparator")):
        against = ("uc_lncrna.primers_idtrack_share",) if kind == "comparator" else (
            "uc_lncrna.primers_newest_share", "uc_lncrna.primers_committee_share")
        d.table(f"uc_lncrna.primers_{key}_right", HEADLINE, V.count(), "sealed", kind, column="right",
                where=cell | {"route": route}, paired=against, note=f"names read right by {route}")
        d.held(f"uc_lncrna.primers_{key}_share", HEADLINE, "sealed", kind, where=cell | {"route": route}, **rate,
               paired=against, note=f"the share of names read right by {route}")
    for key, route, kind in (("newest", "newest", "comparator"), ("idtrack", "idtrack_undated", "accuracy")):
        other = "idtrack" if key == "newest" else "newest"
        d.table(f"uc_lncrna.primers_{key}_wrong", HEADLINE, V.count(), "sealed", kind, column="wrong",
                where=cell | {"route": route}, paired=(f"uc_lncrna.primers_{other}_wrong",),
                note=f"names read as another gene by {route}")
    d.held("uc_lncrna.primers_margin_points", PAIRED, "sealed", "accuracy",
           where=cell | {"idtrack": "idtrack_undated", "route": "newest"}, estimate="right_diff", low="right_lo",
           high="right_hi", judged="judged_units",
           paired=("uc_lncrna.primers_idtrack_share", "uc_lncrna.primers_newest_share"),
           note="IDTrack with no release less the newest archived table, in the share right, with its bootstrap "
                "interval over papers")
    d.held("fig3.primers.today", HEADLINE, "sealed", "comparator", where=cell | {"route": "exact_target"}, **rate,
           paired=("fig3.primers.idtrack",), note="names read right by Ensembl's current table")
    d.held("fig3.primers.idtrack", HEADLINE, "sealed", "accuracy", where=idt, **rate, paired=("fig3.primers.today",),
           note="names read right by IDTrack with no release")
    # words
    d.word("uc_lncrna.another_gene_one_in_word", HEADLINE, "sealed", "accuracy", column="wrong_share", where=idt,
           style="reciprocal", judged="judged_units", paired=("uc_lncrna.another_gene_one_in_word_newest",),
           note="one name in so many read as another gene by IDTrack with no release")
    d.word("uc_lncrna.another_gene_one_in_word_newest", HEADLINE, "sealed", "comparator", column="wrong_share",
           where=cell | {"route": "newest"}, style="reciprocal", judged="judged_units",
           paired=("uc_lncrna.another_gene_one_in_word",), note="the same by the newest archived table")
    d.word("uc_lncrna.idtrack_in_five_word", HEADLINE, "sealed", "accuracy", column="right_share", where=idt,
           scale=5, judged="judged_units", note="so many in five names read right by IDTrack with no release")
    d.word("uc_lncrna.committee_fraction_word", HEADLINE, "sealed", "comparator", column="right_share",
           where=cell | {"route": "hgnc"}, style="reciprocal", bound="at_least", judged="judged_units",
           paired=("uc_lncrna.idtrack_in_five_word",),
           note="the unit fraction the committee's share right lies under (the denominator; the prose prints it as "
                "an ordinal)")
    # IDTrack self-dated against undated, on the names that named more than one gene
    reused = {"fold": "sealed", "truth": "primer", "lines": "reused"}
    d.table("uc_lncrna.primers_reused_names", DATED, V.count(), "sealed", "accuracy", column="questions",
            where=reused, note="held-out names with a primer truth that named more than one gene over the releases")
    d.table("uc_lncrna.primers_reused_undated_right", DATED, V.count(), "sealed", "accuracy",
            column="undated_right", where=reused, paired=("uc_lncrna.primers_reused_dated_right",),
            note="of them, read right by IDTrack with no release")
    d.table("uc_lncrna.primers_reused_dated_right", DATED, V.count(), "sealed", "accuracy", column="dated_right",
            where=reused, paired=("uc_lncrna.primers_reused_undated_right",),
            note="of them, read right by IDTrack with the list dated by itself")
    latest = reused | {"lines": "post_hoc_latest"}
    d.table("uc_lncrna.primers_reused_latest", DATED, V.count(), "sealed", "accuracy", column="questions",
            where=latest, note="of them, the names whose undated reading gave the name's latest gene (a subset "
                               "defined after the cases were read)")
    d.table("uc_lncrna.primers_reused_latest_dated_right", DATED, V.count(), "sealed", "accuracy",
            column="dated_right", where=latest, paired=("uc_lncrna.primers_reused_latest",),
            note="of those, read right with the list dated")
    every = reused | {"lines": "all"}
    d.table("uc_lncrna.primers_idtrack_dated_right", DATED, V.count(), "sealed", "accuracy", column="dated_right",
            where=every, paired=("uc_lncrna.primers_idtrack_undated_right",),
            note="names read right by IDTrack with the list dated by itself, every name with a primer truth")
    d.table("uc_lncrna.primers_idtrack_undated_right", DATED, V.count(), "sealed", "accuracy",
            column="undated_right", where=every, paired=("uc_lncrna.primers_idtrack_dated_right",),
            note="the same with no release, on the same names")
    # the named case of the open half
    d.table("uc_lncrna.case_papers", CASES, V.count(), "open", "case", column="papers",
            where={"fold": "open", "rule": "only_history", "rank": "1"},
            note="papers of the open half that name the first case of the rule 'only history reads it'")


def _signatures(d: Declare) -> None:
    """Published prognostic signatures recomputed: computed whole, and their association with survival found again."""
    # written with a clone-based name: the signatures the rule of such names alone took (`clone`) and those the
    # citations took that are written with one (`cited_and_clone`), summed (`uc_lncrna.report.signature_class`)
    clone = {"fold": "sealed", "stratum": ["clone", "cited_and_clone"]}
    d.table("uc_lncrna.signatures", SIGNATURES, V.count(), "sealed", "accuracy", column="signatures",
            reduce="sum", where=clone | {"route": "idtrack_undated"},
            note="held-out signatures written with a clone-based name")
    d.table("fig3.signatures.n", SIGNATURES, V.count(), "sealed", "accuracy", column="signatures",
            reduce="sum", where=clone | {"route": "idtrack_undated"},
            note="as uc_lncrna.signatures, as Figure 3's heading prints it")
    for key, route, kind in (("committee", "hgnc", "comparator"), ("newest", "newest", "comparator"),
                             ("idtrack", "idtrack_undated", "accuracy")):
        against = ("uc_lncrna.signatures_idtrack",) if kind == "comparator" else (
            "uc_lncrna.signatures_newest", "uc_lncrna.signatures_committee")
        d.table(f"uc_lncrna.signatures_{key}", SIGNATURES, V.count(), "sealed", kind, column="whole",
                reduce="sum", where=clone | {"route": route}, paired=against,
                note=f"of them, computed whole by {route}")
        d.table(f"uc_lncrna.signatures_{key}_reproduced", SIGNATURES, V.count(), "sealed", kind,
                column="worse_whole", reduce="sum", where=clone | {"route": route},
                paired=[a + "_reproduced" for a in against],
                note=f"of them, computed whole by {route} with the published association found again (log-rank "
                     "p < 0.05, hazard ratio above 1)")
    d.table("uc_lncrna.signatures_usual", SIGNATURES, V.count(), "sealed", "comparator", column="whole",
            reduce="sum", where=clone | {"route": "exact_v36"}, paired=("uc_lncrna.signatures_idtrack",),
            note="of them, computed whole by the matrix's own names (the usual route)")
    d.table("fig3.signatures.newest", SIGNATURES, V.count(), "sealed", "comparator", column="whole",
            reduce="sum", where=clone | {"route": "newest"}, paired=("fig3.signatures.idtrack",),
            note="as uc_lncrna.signatures_newest, as Figure 3's heading prints it")
    d.table("fig3.signatures.idtrack", SIGNATURES, V.count(), "sealed", "accuracy", column="whole",
            reduce="sum", where=clone | {"route": "idtrack_undated"}, paired=("fig3.signatures.newest",),
            note="as uc_lncrna.signatures_idtrack, as Figure 3's heading prints it")
    d.table("uc_lncrna.signatures_inferred_word", SIGNATURES, V.word(), "sealed", "accuracy", column="whole",
            reduce="sum", where=clone | {"route": "idtrack_undated"}, other={"where": {"route": "idtrack_recorded"}},
            note="signatures IDTrack computes whole only through an inferred link: whole with no release less "
                 "whole on recorded links alone")
    d.table("uc_lncrna.signatures_inferred_reproduced", SIGNATURES, V.count(), "sealed", "accuracy",
            column="worse_whole", reduce="sum", where=clone | {"route": "idtrack_undated"},
            other={"where": {"route": "idtrack_recorded"}}, paired=("uc_lncrna.signatures_inferred_word",),
            note="of the signatures IDTrack computes whole only through an inferred link, those with the published "
                 "association found again (log-rank p < 0.05, hazard ratio above 1): found again with no release "
                 "less found again on recorded links alone; none means the association weakened")
    cited = {"fold": "sealed", "stratum": "cited"}
    d.table("uc_lncrna.signatures_sealed_n", SIGNATURES, V.count(), "sealed", "accuracy", column="signatures",
            where=cited | {"route": "idtrack_undated"},
            note="held-out signatures without a clone-based name")
    d.table("uc_lncrna.signatures_sealed_idtrack", SIGNATURES, V.count(), "sealed", "accuracy", column="whole",
            where=cited | {"route": "idtrack_undated"}, paired=("uc_lncrna.signatures_sealed_usual",),
            note="of them, computed whole by IDTrack with no release")
    d.table("uc_lncrna.signatures_sealed_usual", SIGNATURES, V.count(), "sealed", "comparator", column="whole",
            where=cited | {"route": "exact_v36"}, paired=("uc_lncrna.signatures_sealed_idtrack",),
            note="of them, computed whole by the matrix's own names")
    d.table("uc_lncrna.signatures_sealed_idtrack_reproduced", SIGNATURES, V.count(), "sealed", "accuracy",
            column="worse_whole", where=cited | {"route": "idtrack_undated"},
            paired=("uc_lncrna.signatures_sealed_usual_reproduced",),
            note="of them, computed whole by IDTrack with the published association found again")
    d.table("uc_lncrna.signatures_sealed_usual_reproduced", SIGNATURES, V.count(), "sealed", "comparator",
            column="worse_whole", where=cited | {"route": "exact_v36"},
            paired=("uc_lncrna.signatures_sealed_idtrack_reproduced",),
            note="the same by the matrix's own names")
    # signatures without such names, the usual route stated alone: every signature of both halves
    other = {"fold": "both", "stratum": "cited", "route": "exact_v36"}
    d.table("uc_lncrna.signatures_other", SIGNATURES_PUBLISHED, V.count(), "both", "alone", column="signatures",
            where=other, note="published signatures without a clone-based name")
    d.table("uc_lncrna.signatures_other_usual", SIGNATURES_PUBLISHED, V.count(), "both", "alone", column="whole",
            where=other, note="of them, computed whole by the usual route (the matrix's own names)")


def _places(d: Declare) -> None:
    """Genes association studies report, read at the paper's date and judged by the place of its lead variant."""
    changed = {"scope": "sealed", "subset": "changed"}
    rate = dict(estimate="right_1mb_share", low="right_1mb_lo", high="right_1mb_hi", judged="judged_units",
                k="right_1mb", n="units")
    idt = changed | {"route": "idtrack_date"}
    for prefix in ("uc_gwas", "fig3.places"):
        d.table(f"{prefix}.names", RATES, V.count(), "sealed", "accuracy", column="units", where=idt,
                note="held-out reported names that are no approved symbol today")
        d.table(f"{prefix}.papers", RATES, V.count(), "sealed", "accuracy", column="papers", where=idt,
                note="their papers")
        mine = f"{prefix}.idtrack" + ("_share" if prefix == "uc_gwas" else "")
        committee = f"{prefix}.committee" + ("_share" if prefix == "uc_gwas" else "")
        recipe = f"{prefix}.recipe" + ("_share" if prefix == "uc_gwas" else "")
        d.held(committee, RATES, "sealed", "comparator", where=changed | {"route": "committee"}, **rate,
               paired=(mine,), note="names read as a gene within a megabase of the paper's lead variant by the "
                                    "committee's checker")
        d.held(recipe, RATES, "sealed", "accuracy", where=changed | {"route": "composite"}, **rate, paired=(mine,),
               note="the same by the authors' recipe of five sources (a route the authors composed)")
        d.held(mine, RATES, "sealed", "accuracy", where=idt, **rate, paired=(committee, recipe),
               note="the same by IDTrack given the paper's date")
    d.held("uc_gwas.idtrack_undated_share", RATES, "sealed", "accuracy", where=changed | {"route": "idtrack_none"},
           **rate, paired=("uc_gwas.idtrack_share",), note="the same by IDTrack given no date")
    year = {"scope": "sealed", "route": "committee", "truth": "right_1mb"}
    for key, y in (("first", "2007"), ("last", "2019")):
        d.held(f"uc_gwas.committee_{key}_year_share", YEARS, "sealed", "comparator", where=year | {"year": y},
               estimate="share", low="lo", high="hi", judged="papers", k="right", n="units",
               paired=(f"uc_gwas.committee_{'last' if key == 'first' else 'first'}_year_share",),
               note=f"the committee's checker's share within a megabase, papers of {y} (set beside the other year's: "
                    "its units are one year's names, not those of IDTrack's share"
                    + ("; 14 papers of the sealed half: a count under the small rule" if key == "first" else "") + ")")
    d.held("uc_gwas.committee_trend_points", TREND, "sealed", "comparator", where=year, estimate="slope",
           low="slope_low", high="slope_high", judged="judged_units", inner=V.points(1),
           paired=("uc_gwas.committee_first_year_share", "uc_gwas.committee_last_year_share"),
           note="the change per year of publication of the committee's checker's share within a megabase, in points: "
                "the least-squares slope over the held-out changed names, with its bootstrap interval over papers")
    pair = changed | {"a": "idtrack_date", "b": "composite"}
    d.held("uc_gwas.margin_points", GWAS_PAIRED, "sealed", "accuracy", where=pair, estimate="right_1mb_diff",
           low="right_1mb_diff_lo", high="right_1mb_diff_hi", judged="papers",
           paired=("uc_gwas.idtrack_share", "uc_gwas.recipe_share"),
           note="IDTrack given the date less the authors' recipe, in the share within a megabase, with its bootstrap "
                "interval over papers")
    d.table("uc_gwas.idtrack_far", GWAS_PAIRED, V.count(), "sealed", "accuracy", column="harm_far", where=pair,
            paired=("uc_gwas.recipe_far",),
            note="IDTrack's single answers far from the variant where the recipe was right or silent")
    d.table("uc_gwas.recipe_far", GWAS_PAIRED, V.count(), "sealed", "accuracy", column="harm_far_b", where=pair,
            paired=("uc_gwas.idtrack_far",),
            note="the recipe's single answers far from the variant where IDTrack was right or silent")
    d.word("names.byhand_margin_word", GWAS_PAIRED, "sealed", "accuracy", column="right_1mb_diff", where=pair,
           scale=-100, bound="at_most", judged="papers",
           paired=("uc_gwas.margin_points",),
           note="the smallest whole number of points that the margins of the names in papers lie within (the "
                "recipe's margin over IDTrack; with the primers' margin once the grammar reads two keys)")
    clone = {"scope": "sealed", "subset": "changed_kind_clone"}
    d.table("uc_gwas.papers_clone_based", PAPERS, V.count(), "sealed", "accuracy", column="papers",
            where=clone | {"route": "idtrack_date"}, note="held-out papers that report a clone-based name")
    d.table("uc_gwas.papers_all_read_today", PAPERS, V.count(), "sealed", "comparator",
            column="every_unit_answered", where=clone | {"route": "committee"},
            paired=("uc_gwas.papers_all_read_idtrack",),
            note="of them, papers whose every such name today's committee table reads to a gene (read, not judged)")
    d.table("uc_gwas.papers_all_read_idtrack", PAPERS, V.count(), "sealed", "accuracy",
            column="every_unit_answered", where=clone | {"route": "idtrack_date"},
            paired=("uc_gwas.papers_all_read_today",), note="the same by IDTrack given the paper's date")
    # the control: a constraint table of the earlier assembly; no answer of IDTrack, both halves
    control = {"fold": "both", "stratum": "all_judged"}
    d.table("uc_gwas.constraint_rows", CONTROL, V.count(), "both", "no_idtrack", column="rows",
            where=control | {"route": "id_same"}, note="rows of the constraint table")
    d.table("uc_gwas.constraint_id_right", CONTROL, V.count(), "both", "no_idtrack", column="right",
            where=control | {"route": "id_same"}, note="rows right by a join by gene id")
    d.table("uc_gwas.constraint_symbol_lost", CONTROL, V.count(), "both", "no_idtrack", column="none",
            where=control | {"route": "symbol_exact"}, note="rows lost by a join by symbol")
