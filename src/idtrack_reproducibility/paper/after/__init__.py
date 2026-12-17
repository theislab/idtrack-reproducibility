"""The table of analyses made after the opening of the held-out half (docs/paper.md, "The table of analyses made
after the opening").

Each part of the table is one module with one public function, `rows()`, which reads the stored records of its
experiments from the data root of the configuration and returns its rows (`base.Row`). A part whose rows rest on a
reading that needs the truths again, unit by unit, also has `tables()`: the text of each table it stores under
`results/paper/after/` (`STORED`), computed from the data root and checked there against the published counts it rests
on; its rows read the stored table, so that the table of analyses is written again from stored files. This module
holds the parts (`PARTS`), the declaration of the rows each part must yield (`DECLARED`, by the row of the paper's
note), and what `idtrack-repro paper after` and `paper check` do with them: the rule a table must meet (`problems`),
its text (`text`, one line per row, sorted by part, row and name, the same rows giving the same bytes), its reading
back (`parse`), the JSON the manuscript reads (`as_json`), and the check of the stored files (`check_stored`). No
number of the table is a stated number: no name is a key of the list (`results/paper/stated.tsv`), and the table never
writes `generated/values.json`.
"""

from __future__ import annotations

import dataclasses
import importlib
import json
import re
from pathlib import Path

from idtrack_reproducibility.paper.after.base import Row
from idtrack_reproducibility.target import TARGET

FILE = "results/paper/after_opening.tsv"
"""The stored table, in this repository."""
JSON = "after_opening.json"
"""The file the manuscript reads, in its `generated/` folder."""
COLUMNS = tuple(f.name for f in dataclasses.fields(Row))
"""The table's columns: the fields of a row, in their order."""
PARTS = {"5.1": "part1_survey", "5.2": "part2_recount_knowledge", "5.3": "part3_tools",
         "5.4": "part4_authority_connected", "5.5": "part5_record_sequence", "5.6": "part6_names",
         "5.7": "part7_crossmodal", "5.8": "part8_lists_portal_models", "5.9": "part9_fold_contests",
         "5.10": "part10_shared_references", "5.11": "part11_opening_tests", "5.12": "part12_statements",
         "5.13": "part13_unstated", "5.14": "part14_shared_references_cut", "5.15": "part15_opening_toolkits",
         "5.16": "part16_populations", "5.17": "part17_comparison"}
"""Each part of the table by the module that computes it."""
STORED = ("results/paper/after/engine_ties.tsv", "results/paper/after/tier2_reliability.tsv",
          "results/paper/after/shared_references_frame.tsv", "results/paper/after/shared_references.tsv",
          "results/paper/after/shared_references_pooled.tsv", "results/paper/after/shared_references_coverage.tsv",
          "results/paper/after/opening_tests.tsv", "results/paper/after/opening_tests_counts.tsv",
          "results/paper/after/contradicted_statements.tsv", "results/paper/after/unstated_entries.tsv",
          "results/paper/after/unstated_population.tsv", "results/paper/after/dense_heads.tsv",
          "results/paper/after/shared_references_cut.tsv", "results/paper/after/shared_references_cut_pooled.tsv",
          "results/paper/after/shared_references_cut_dating.tsv", "results/paper/after/opening_toolkits.tsv",
          "results/paper/after/opening_toolkits_runs.tsv", "results/paper/after/census_dating_known.tsv",
          "results/paper/after/network_held_out.tsv")
"""The tables the parts store under `results/paper/after/` and read (each part's `tables()`), in this repository."""
HALVES = ("sealed", "open", "both")
UNITS = ("count", "percent", "points", "releases", "months", "share", "text")
NAME = re.compile(r"^after(\.[a-z0-9_]+){2,}$")
"""A row's name: `after.`, its experiment and what it is, in lower case, digits, dots and underscores."""
NUMBER = re.compile(r"^-?(\d+|\d+\.\d*(e[-+]?\d+)?|\d+e[-+]?\d+|inf)$")
"""A number as the table writes it (`common.text`): an integer, or a decimal in Python's shortest form."""

_DEVELOPED = ("homo_sapiens", "mus_musculus")
_HELD_OUT = ("rattus_norvegicus", "callithrix_jacchus", "pan_troglodytes", "gorilla_gorilla", "oryctolagus_cuniculus",
             "microcebus_murinus", "danio_rerio")
_GROUPS = ("answered", "holder", "equal")
_SHARED_ROUTES = ("exact_target", "table_right", "table_right_tiers", "idtrack_undated", "idtrack_selfdated",
                  "idtrack_given")
_RANKINGS = ("wilcoxon_seurat4_abs", "wilcoxon_seurat4_signed", "wilcoxon_seurat5_abs", "wilcoxon_seurat5_signed",
             "ttest_10000_older", "ttest_10000_newer", "ttest_10000_abs", "ttest_median_older", "ttest_median_newer",
             "ttest_median_abs")


def _opening_tests(series: str) -> tuple[str, ...]:
    """The rows of one series of part 5.11."""
    s = f"after.survey.opening_tests.{series}"
    return (tuple(f"{s}.name.{r}{e}" for r in _RANKINGS for e in ("", ".genes"))
            + tuple(f"{s}.id.{r}" for r in _RANKINGS)
            + (f"{s}.intersection.marked_dropped", f"{s}.intersection.names_dropped", f"{s}.cells.older",
               f"{s}.cells.newer"))
_UNSTATED_CLASSES = ("assembly_only", "neither")
_JUDGEMENTS = ("states_release", "names_reference", "no", "undecided")
_CUT_RELATIONS = ("same", "inside", "around", "overlapping", "apart", "cut_not_dated", "whole_not_dated",
                  "neither_dated")
_LIST_ROUTES = ("idtrack_selfdated", "updater_target", "table_right_tiers")
_TOOLKIT_LISTS = ("scanpy_10000_older", "scanpy_10000_newer", "scanpy_median_older", "scanpy_median_newer",
                  "seurat_findmarkers")


def _opening_toolkits(series: str) -> tuple[str, ...]:
    """The rows of one series of part 5.15."""
    s = f"after.survey.opening_toolkits.{series}"
    return (tuple(f"{s}.name.{t}{e}" for t in _TOOLKIT_LISTS for e in ("", ".genes", ".shared"))
            + tuple(f"{s}.id.{t}{e}" for t in _TOOLKIT_LISTS for e in ("", ".shared"))
            + (f"{s}.versions", f"{s}.scanpy_default"))
_WRONG = ("part", "touch", "elsewhere")
_JOINED = tuple(f"{r}_lost_{g}" for r in ("name", "id") for g in ("all", "pc")) + ("name_another_all",)
_POOLED = ("name_lost", "name_lost_pc", "name_wrong", "id_lost", "id_lost_pc")
_HELD_ROUTES = ("exact_target", "idtrack_undated", "idtrack_selfdated", "idtrack_given", "table_right",
                "table_right_tiers")
_SPANS = (0, 5, 9, 12, 14, 17, 26)
_SCORECARD_WORDS = ("within", "across", "retired", "uniprot", "committee", "gwas", "primers", "ncbi")
_VERDICTS = ("level_or_ahead", "ahead", "within", "between", "behind", "few")
_CROSSMODAL_TASKS = ("antibodies", "arrays", "chromatin", "guides", "legacy", "mutations", "network", "pqtl",
                     "proteomes")
_ERA_PAIRS = ((55, 75), (75, 76), (75, 98), (93, TARGET), (98, TARGET), (84, TARGET))
_FATES = ("renamed", "other_version", "no_symbol", "replaced_gene_record", "replaced_transcript_record",
          "retired_gene_there", "retired_no_gene_there", "retired_undecided", "left_out_by_filter")
_HALVES_DIFFER = ("crossmodal.network_idtrack_kept_share", "crossmodal.paired.arrays.symbol_exact.another",
                  "crossmodal.paired.network.id_target.right", "crossmodal.paired.proteomes.name_exact.right",
                  "recount.pooled.across_margin", "recount.relabel_share", "recount.table1.across_another_gene",
                  "recount.table1.across_margin", "sequence.inferred_another_gene_rhesus_share",
                  "sequence.inferred_no_gene_rhesus_share", "uc_lncrna.primers_margin_points")

DECLARED: dict[str, dict[str, tuple[str, ...]]] = {
    "5.1": {
        "1.1": ("after.survey.instance_unmet_placeholders",),
        "1.2": ("after.survey.lists_held_by_overlap",),
        "1.3": ("after.survey.series_contradicted", "after.survey.series_contradicted_by_every_list",
                "after.survey.series_with_a_list_holding_none"),
        "1.4": ("after.survey.superseries.universe", "after.survey.superseries.dated",
                "after.survey.superseries.dated_subseries", "after.survey.superseries.age_median_months_without"),
        "1.5": tuple(f"after.survey.instance_same_gene_{w}" for w in (
            "named", "atp_synthase_names", "atp_synthase_genes", "least_molecules", "least_per_million"))
        + ("after.survey.instance_remain_by_id.other", "after.survey.instance_remain_by_id.renamed")
        + tuple(f"after.survey.instance_open.{w}" for w in ("by_name_another", "by_name_no_partner", "by_id_meet")),
        "1.6": ("after.survey.states_release_share", "after.survey.age_by_year.2020")
        + tuple(f"after.survey.vendor_lag.{w}" for w in ("at_newest_vendor", "at_older_vendor", "not_vendor",
                                                          "age_at_older", "age_not_vendor"))
        + ("after.survey.arbiter.vendor_named", "after.survey.arbiter.agrees", "after.survey.arbiter.gives_stated",
           "after.survey.arbiter.gives_another", "after.survey.arbiter.gives_none",
           "after.survey.blind_check.held_width_one", "after.survey.validation.vendor_references",
           "after.survey.validation.other_references"),
        "1.7": tuple(f"after.survey.series_pairs.{o}.{w}" for o in ("human", "mouse") for w in (
            ("differ", "covered") + tuple(f"{e}.{j}" for j in _JOINED[:4] for e in ("expected", "expected_differing"))
            + ("expected.name_another_all", "expected_differing.name_another_all")))
        + tuple(f"after.survey.series_pairs.{o}.commonest_{k}.{w}" for o in ("human", "mouse") for k in (1, 2, 3)
                for w in ("releases", "share") + tuple(f"joins.{j}" for j in _JOINED))
        + tuple(f"after.survey.series_pairs.human.commonest_{k}.pool.{w}" for k in (1, 2, 3) for w in _POOLED),
        "1.8": ("after.survey.instance_names_alone.read_as_one_gene", "after.survey.instance_names_alone.genes"),
        "1.9": tuple(f"after.survey.age_by_public_year.{y}" for y in range(2017, 2027))
        + ("after.survey.last_public_day", "after.survey.last_public_day.series"),
    },
    "5.2": {
        "2.1": tuple(f"after.recount.pilot_misplaced.{r}.{c}" for r in ("idtrack", "record") for c in
                     ("right", "tie_with_gene", "tie_without_gene", "another_gene", "nothing"))
        + ("after.recount.pilot_kept_id.genes", "after.recount.pilot_kept_id.genes_both_halves")
        + tuple(f"after.recount.pilot_kept_id.{r}.{c}" for r in ("idtrack", "record", "symbol") for c in
                ("right", "tie_with_gene", "tie_without_gene", "another_gene", "nothing"))
        + ("after.recount.libraries_kept_id.genes",)
        + tuple(f"after.recount.libraries_kept_id.{r}.{c}" for r in ("idtrack", "record") for c in
                ("right", "tie_with_gene", "tie_without_gene", "another_gene", "nothing"))
        + ("after.recount.libraries_kept_id_every_gene.idtrack_ties",
           "after.recount.libraries_kept_id_every_gene.idtrack_ties_with_gene")
        + tuple(f"after.recount.{s}_kept_id_every_gene.{r}_molecules_another_gene" for s in ("libraries", "pilot")
                for r in ("record", "idtrack")),
        "2.2": ("after.knowledge.approved_another_gene.idtrack", "after.knowledge.approved_another_gene.updater")
        + tuple(f"after.knowledge.approved_another_gene.idtrack.{p}" for p in (
            "same_name", "same_name.committee_id_attached_to_both", "same_name.overlapping",
            "same_name.pseudogene_and_lncrna", "same_name.pseudogene_and_lncrna.committee_pseudogene",
            "same_name.idtrack_higher_numbered", "same_name.judged_by_pilot",
            "same_name.judged_by_pilot.idtrack_molecules_gene", "rest.committee_on_patch", "rest.several_genes",
            "rest.others", "rest.others.present_column_equals_idtrack")),
        "2.3": tuple(f"after.knowledge.second_updater.{w}" for w in ("swapped", "sealed", "alias_of_returned",
                                                                     "committee_lists_for_returned")),
    },
    "5.3": {
        "3.1": tuple(f"after.tools.successor.{r}_right" for r in ("idtrack", "followed", "once", "walk"))
        + ("after.tools.successor.idtrack_minus_followed",),
        "3.2": tuple(f"after.tools.no_successor.{r}_nothing" for r in ("walk", "followed", "once", "idtrack"))
        + ("after.tools.no_successor.idtrack_names_gene",)
        + tuple(f"after.tools.no_successor.idtrack_names_gene.{p}" for p in (
            "transcript_tier", "transcript_tier.equal_to_walk", "gene_tier", "id_not_in_annotation", "undetermined",
            "another_gene")),
        "3.3": ("after.tools.decided.idtrack_right", "after.tools.decided.followed_right"),
        "3.4": ("after.tools.default.right", "after.tools.default.another_gene", "after.tools.default.beyond_record",
                "after.tools.default.beyond_recorded_links")
        + tuple(f"after.tools.default.beyond_record.{c}" for c in (
            "transcript_record", "same_coordinates", "shared_identifier", "tie", "other")),
        "3.5": tuple(f"after.tools.weighted.{r}_right" for r in ("followed", "idtrack", "once"))
        + ("after.tools.weighted.idtrack_minus_followed",),
    },
    "5.4": {
        "4.1": tuple(f"after.connected.ncbi.{r}" for r in (
            "history_first_right", "history_first_another_gene", "history_then_idtrack_right",
            "history_then_idtrack_another_gene", "idtrack_another_gene", "idtrack_minus_history_first",
            "history_then_idtrack_minus_history_first")),
        "4.2": tuple(f"after.connected.uniprot_unreviewed.{r}" for r in (
            "history_first_right", "history_first_another_gene", "history_then_idtrack_right",
            "history_then_idtrack_another_gene", "idtrack_another_gene", "idtrack_minus_history_first",
            "history_then_idtrack_minus_history_first")),
        "4.3": ("after.connected.ncbi.withdrawn", "after.connected.ncbi.withdrawn_answered",
                "after.connected.uniprot_unreviewed.deleted", "after.connected.uniprot_unreviewed.deleted_answered"),
        "4.4": tuple(f"after.authority_record.committee_margin.{p}" for p in ("ties", "no_answer",
                                                                                "another_gene_net")),
        "4.5": ("after.authority_record.one_database.loc_form",)
        + tuple(f"after.authority_record.one_database.loc.{r}_right" for r in ("ncbi_files", "pairing_file",
                                                                                 "idtrack")),
        "4.6": tuple(f"after.authority_record.changed.{r}_right" for r in (
            "exact", "release_walk", "ncbi_table", "committee", "idtrack", "files", "files_then_idtrack"))
        + ("after.authority_record.changed.files_then_idtrack_minus_files",),
        "4.7": ("after.connected.ncbi.withdrawn_answered_release_walk",
                "after.connected.uniprot_unreviewed.deleted_answered_release_walk")
        + tuple(f"after.connected.uniprot_unreviewed.second_reading.{w}" for w in (
            "in_a_gene", "idtrack_right", "release_walk_right", "idtrack_answered_none")),
    },
    "5.5": {
        "5.1": tuple(f"after.{w}.{o}" for o in _DEVELOPED for w in (
            "sequence.place_answers", "sequence.place_answers_across", "sequence.place_exact",
            "reliability.place_committees")),
        "5.2": tuple(f"after.sequence.shared_identifier_exact.{o}" for o in _DEVELOPED),
        "5.3": tuple(f"after.sequence.{w}.{o}" for o in _HELD_OUT for w in ("ties", "ties_hold_gene", "holds_gene")),
        "5.4": tuple(f"after.sequence.shared_identifier_exact.{o}" for o in _HELD_OUT),
        "5.5": tuple(f"after.sequence.{w}.{o}" for o in ("rattus_norvegicus", "callithrix_jacchus",
                                                          "oryctolagus_cuniculus")
                     for w in ("control_lowest_pair", "control_lowest_sensitivity", "control_missed_group"))
        + ("after.sequence.control_no_gene.oryctolagus_cuniculus",
           "after.sequence.models_off_genome.oryctolagus_cuniculus"),
        "5.6": tuple(f"after.contests.holder.homo_sapiens.{r}{c}" for r in ("within", "across") for c in (
            "", ".identical", ".identical.verdict", ".half", ".half.verdict", ".overlap", ".overlap.verdict"))
        + ("after.contests.holder.homo_sapiens.across.not_comparable",)
        + tuple(f"after.contests.holder.mus_musculus.across{c}" for c in (
            "", ".identical", ".half", ".half.verdict", ".overlap", ".overlap.verdict", ".not_comparable"))
        + tuple(f"after.contests.{w}_cells_{v}" for w in ("holder", "situations") for v in ("holds", "short", "fails"))
        + tuple(f"after.contests.situations.content.{c}" for c in (
            "same.identical.homo_sapiens.committees", "same.half.homo_sapiens.committees",
            "same.overlap.homo_sapiens.committees", "same.overlap.homo_sapiens.molecules",
            "chain.identical.homo_sapiens.committees", "chain.half.homo_sapiens.committees",
            "chain.half.mus_musculus.committees", "chain.overlap.homo_sapiens.committees",
            "chain.overlap.homo_sapiens.molecules", "chain.overlap.mus_musculus.committees"))
        + tuple(f"after.contests.situations.ends.chain.place_where_record_silent.{o}.committees" for o in _DEVELOPED),
        "5.7": tuple(f"after.reliability.{c}.{w}" for c in ("kept_id_moved", "right_copy")
                     for w in ("ties_hold_gene", "tie_genes")),
        "5.8": tuple(f"after.sequence.{w}.homo_sapiens" for w in (
            ("tier2_walk_right", "tier2_walk_no_gene", "tier2_walk_idtrack_answers", "tier2_walk_idtrack_holder",
             "tier2_walk_idtrack_equal", "tier2_holder_exact", "tier2_walk_right_where_gene")
            + tuple(f"tier2_walk_{c}{j}" for c in _WRONG for j in ("", "_judged_wrong"))
            + tuple(f"tier2_idtrack_{g}_{c}" for g in _GROUPS for c in ("exact", "tie", "copy", "no_gene"))
            + tuple(f"tier2_idtrack_{g}_{c}{j}" for g in _GROUPS for c in _WRONG for j in ("", "_judged_wrong"))
            + tuple(f"tier2_walk_on_{g}_{c}" for g in _GROUPS for c in ("right", "no_gene"))
            + tuple(f"tier2_walk_on_{g}_{c}{j}" for g in _GROUPS for c in _WRONG for j in ("", "_judged_wrong"))
            + tuple(f"tier2_idtrack_silent_walk_{c}" for c in ("right", "no_gene"))
            + tuple(f"tier2_idtrack_silent_walk_{c}{j}" for c in _WRONG for j in ("", "_judged_wrong"))
            + ("tier2_reliability.both.holder_in_cell", "tier2_rule.both.lines_in_a_half")
            + tuple(f"tier2_reliability.{h}.cell_{c}" for h, cs in (
                ("both", ("lines", "not_primary", "record_none", "tier2_copy", "tier2_unaligned")),
                ("sealed", ("lines", "not_primary", "record_none", "tier2_copy"))) for c in cs)
            + tuple(f"tier2_reliability.{h}.{t}_{c}" for h in ("both", "sealed") for t in ("cell", "holder", "other")
                    for c in ("judged", "left_out_several", "left_out_none", "left_out_no_row", "right_exact",
                              "right"))
            + tuple(f"tier2_rule.{h}.{g}_{c}" for h in ("both", "sealed") for g in ("lines",) + _GROUPS
                    for c in ("judged", "walk_exact", "walk_right")
                    + (("idtrack_exact", "idtrack_right") if g != "lines" else ())))),
        "5.9": tuple(f"after.sequence.user_{w}.{o}" for o in ("callithrix_jacchus", "gorilla_gorilla")
                     for w in ("exact", "tie", "another", "nothing")),
    },
    "5.6": {
        "6.1": tuple(f"after.uc_lncrna.{w}" for w in ("by_hand_right", "dated_right", "dated_tie", "dated_another",
                                                      "dated_none")),
        "6.2": tuple(f"after.uc_gwas.{k}.{r}" for k in ("clone", "accession", "loc", "cdna")
                     for r in ("idtrack_date", "composite", "committee")),
        "6.3": tuple(f"after.uc_lncrna.reused_{d}_{w}" for d in ("dated", "undated") for w in ("right", "tie",
                                                                                               "another")),
        "6.4": tuple(f"after.uc_lncrna.signatures_both.{r}.{w}" for r in ("idtrack_undated", "newest", "by_hand")
                     for w in ("whole", "found_again"))
        + tuple(f"after.uc_lncrna.signatures_sealed.by_hand.{w}" for w in ("whole", "found_again")),
        "6.5": tuple(f"after.{e}.{w}" for e in ("uc_lncrna", "uc_gwas") for w in ("band_width_median",
                                                                                  "band_within_three")),
        "6.6": tuple(f"after.uc_lncrna.{w}.{h}" for w in ("same_answer", "same_answer_differing_papers")
                     for h in ("open", "sealed", "both"))
        + ("after.uc_gwas.margin_points_open",),
        "6.7": tuple(f"after.uc_gwas.ncbi.{k}.{r}.{o}" for k in ("all", "loc", "other")
                     for r in ("idtrack_date", "composite", "committee") for o in ("right", "wrong", "tie", "none"))
        + tuple(f"after.uc_gwas.ncbi.{k}.idtrack_minus_recipe" for k in ("all", "loc", "other"))
        + tuple(f"after.uc_gwas.place.{p}.idtrack_minus_recipe" for p in ("hash", "hash_alone", "later_part_alone")),
    },
    "5.7": {
        "7.1": tuple(f"after.crossmodal.withdrawn.{r}.{w}" for r in ("idtrack", "coalesced")
                     for w in ("answered", "judged", "right", "another")),
        "7.2": ("after.crossmodal.tables_within_1", "after.crossmodal.tables_within_2",
                "after.crossmodal.tasks_at_or_above_best_single"),
        "7.3": ("after.crossmodal.tables_below_zero", "after.crossmodal.tables_below_zero_by_more_than_one_point")
        + tuple(f"after.crossmodal.behind.{t}" for t in (
            "network.v11_5_macaca_fascicularis", "arrays.gpl1261", "mutations.brca_tcga_pub2015",
            "chromatin.geneannomm10", "mutations.luad_broad", "mutations.prad_p1000", "network.v11_0_mus_musculus",
            "network.v11_5_mus_musculus", "guides.avana")),
        "7.4": ("after.crossmodal.network_shared_proteins.v11_0_homo_sapiens",),
        "7.5": ("after.crossmodal.mutations_paired_over_studies",)
        + tuple(f"after.crossmodal.{w}.{k}" for k in ("symbol_only", "ncbi_id")
                for w in ("mutations_rows", "mutations_studies"))
        + tuple(f"after.crossmodal.mutations_right.{k}.{r}" for k in ("symbol_only", "ncbi_id")
                for r in ("idtrack", "coalesced")),
        "7.6": tuple(f"after.crossmodal.verdict{t}.{v}" for t in ("",) + tuple(f".{x}" for x in _CROSSMODAL_TASKS)
                     for v in _VERDICTS)
        + ("after.crossmodal.verdict.judged", "after.crossmodal.verdict.level_or_ahead_of_judged"),
        "7.7": tuple(f"after.crossmodal.legacy.{r}.{w}" for r in ("idtrack", "symbol_exact", "coalesced")
                     for w in ("right", "another", "none")),
    },
    "5.8": {
        "8.1": ("after.uc_lists.held_out_human_lists", "after.uc_lists.dated_fewer_another")
        + tuple(f"after.uc_lists.another_rows.{o}.{d}" for o in ("human", "mouse") for d in ("dated", "undated")),
        "8.2": tuple(f"after.portal.case_{w}" for w in ("symbol", "merged_into", "nonzero", "datasets")),
        "8.3": ("after.uc_models.labels_idtrack_minus_reference",)
        + tuple(f"after.uc_models.reach_models_{w}" for w in ("more", "fewer", "level")),
        "8.4": ("after.uc_models.tutorial_conditions_lower", "after.uc_models.tutorial_difference_pooled_conditions")
        + tuple(f"after.uc_models.tutorial_difference_seed_{s}" for s in ("1", "2", "3", "lowest", "highest"))
        + tuple(f"after.uc_models.{w}{e}" for w in ("tutorial_difference_mean_of_seeds",
                                                    "tutorial_fed_both_difference") for e in ("", "_t_low", "_t_high")),
        "8.5": tuple(f"after.integration.{s}.{r}.{w}" for s in ("all_twelve", "pairs")
                     for r in ("name", "id", "release_aware", "idtrack", "idtrack_names") for w in ("lost", "wrong"))
        + ("after.integration.classifier_harmonizer_minus_name",),
        "8.6": tuple(f"after.uc_lists.instance_same_gene_{m}.gse243981" for m in ("fold", "per_million")),
        "8.7": tuple(f"after.expression_twice.right.{r}" for r in ("sym", "id", "recipe", "walk_tiers", "idtrack"))
        + ("after.expression_twice.idtrack_minus_recipe",),
        "8.8": tuple(f"after.integration.all_twelve.{r}.{w}" for r in ("name", "id", "idtrack", "idtrack_names")
                     for w in ("lost_pc", "lost_hvg", "wrong_hvg", "molecules_right")),
        "8.9": tuple(f"after.uc_lists.rows.{o}.{c}" for o, cells in (
            ("human", ("exact_target.wrong", "idtrack_undated.wrong", "idtrack_given.right", "idtrack_given.wrong",
                       "table_right.wrong", "table_right_tiers.right")),
            ("mouse", ("exact_target.wrong", "idtrack_undated.wrong", "idtrack_selfdated.wrong", "idtrack_given.right",
                       "idtrack_given.wrong", "table_right.wrong", "table_right_tiers.right"))) for c in cells)
        + tuple(f"after.uc_lists.vendor.{o}.{r}.{w}" for o in ("human", "mouse")
                for r in ("exact_target", "idtrack_undated", "idtrack_selfdated", "table_right_tiers")
                for w in ("right", "wrong")),
        "8.10": tuple(f"after.integration.pairs.{r}.{w}" for r in ("name", "idtrack_names") for w in ("lost_pc",
                                                                                                      "wrong_pc"))
        + tuple(f"after.integration.paired.idtrack_names_minus_name.{w}" for w in ("lost", "wrong", "lost_pc",
                                                                                  "wrong_pc")),
        "8.11": tuple(f"after.portal.{h}.{r}.right" for h in ("human_both", "mouse_sealed")
                      for r in ("idtrack_inferred", "sum_recorded_tiers", "portal"))
        + ("after.portal.human_both.portal.answered", "after.portal.mouse_sealed.portal.answered",
           "after.portal.removed_nonzero.all", "after.portal.removed_nonzero.merged_into_present"),
        "8.12": ("after.uc_lists.held_out_all.series", "after.uc_lists.held_out_all.deposits")
        + tuple(f"after.uc_lists.held_out_all.{r}.{w}" for r in _HELD_ROUTES for w in ("right", "wrong"))
        + tuple(f"after.uc_lists.published.{r}.{w}" for r in ("exact_target", "idtrack_undated", "idtrack_selfdated",
                                                              "table_right_tiers") for w in ("right", "wrong"))
        + tuple(f"after.uc_lists.cut.{c}.{o}.{w}" for c in ("detected", "variable", "random")
                for o in ("human", "mouse") for w in ("exact_target.right", "idtrack_selfdated.right",
                                                      "idtrack_selfdated.wrong", "table_right_tiers.right",
                                                      "dated_holds"))
        + ("after.uc_lists.no_reference",),
        "8.13": tuple(f"after.integration.span_{d}.{r}.{w}" for d in _SPANS
                      for r in ("name", "id", "idtrack", "idtrack_names")
                      for w in (("lost", "lost_pc", "wrong") if d == 0 else ("lost",)))
        + tuple(f"after.integration.step_{k}.{r}.lost" for k in range(1, 13) for r in ("name", "id", "idtrack"))
        + ("after.integration.span.harmonizer_fewer_from", "after.integration.step.harmonizer_fewer_from",
           "after.integration.all_twelve.idtrack_names.wrong_one_symbol",
           "after.integration.all_twelve.release_aware.lost_pc"),
        "8.14": tuple(f"after.uc_models.labels.{r}.{w}" for r in ("idtrack_given", "idtrack_undated", "updater",
                                                                  "release_stated", "release_dated")
                      for w in ("deposits", "minus_exact", "minus_reference"))
        + ("after.uc_models.labels.seen_left_out",),
    },
    "5.9": {
        "9.1": tuple(f"after.record.lineages_{w}_by_development.{h}" for w in ("asked", "named") for h in ("open",
                                                                                                         "sealed")),
        "9.2": tuple(f"after.tools.lines_asked_by_development.{h}" for h in ("open", "sealed")),
        "9.3": ("after.expression_twice.lineages_split_by_fold", "after.expression_twice.genes_in_split_lineages"),
        "9.4": tuple(f"after.contests.{c}.{w}" for c in ("first_exception.same.idtrack_tie",
                                                         "first_exception.chain.idtrack_id_itself",
                                                         "content_as_separator.chain.idtrack_record_tie")
                     for w in ("lines", "units")),
        "9.5": tuple(f"after.joins.id_kept.{a}.years_{d}" for a, ds in (("grch37", ("1_2", "3_4", "4_5_5")),
                                                                        ("grch38", ("1_2", "3_4", "4_5_5")))
                     for d in ds)
        + tuple(f"after.joins.id_kept.grch38.{w}" for w in ("min", "median", "max_years"))
        + tuple(f"after.joins.id_kept.pair_{a}_{b}" for a, b in ((55, 75), (75, 76), (75, 98), (93, TARGET),
                                                                (98, TARGET), (84, TARGET)))
        + ("after.joins.id_kept.across_grch37_grch38.years_5",)
        + tuple(f"after.joins.across_sealed.{r}" for r in ("id", "release_aware", "symbol", "idtrack"))
        + tuple(f"after.joins.across_sealed.idtrack.{w}" for w in ("gene_history", "transcripts", "same_place")),
        "9.6": tuple(f"after.scorecard.{w}.margin_{m}.{h}" for w in ("level_or_ahead", "behind") for m in (1, 2, 3)
                     for h in ("sealed", "open", "both")),
        "9.7": tuple(f"after.scorecard.concordance.{r}.{w}" for r in _SCORECARD_WORDS
                     for w in ("identical", "idtrack_only", "careful_only"))
        + ("after.scorecard.undated.gwas_minus_recipe",)
        + tuple(f"after.scorecard.files_first.{r}.verdict" for r in ("uniprot_unreviewed", "ncbi"))
        + tuple(f"after.scorecard.files_first.{v}" for v in _VERDICTS[:5]),
        "9.8": tuple(f"after.joins.id_kept_bin.{w}" for w in ("pairs", "years_least", "years_most", "median",
                                                              "grch37", "grch38", "least", "least_of_the_rest"))
        + tuple(f"after.joins.id_lost.pair_{a}_{b}{f}" for a, b in _ERA_PAIRS
                for f in ("",) + tuple(f".{x}" for x in _FATES)),
        "9.9": ("after.halves.differ",)
        + tuple(f"after.halves.{re.sub(r'[^a-z0-9]+', '_', k)}.{w}" for k in _HALVES_DIFFER
                for w in ("open", "sealed", "sealed_minus_open")),
    },
    "5.10": {
        "10.1": tuple(f"after.uc_lists.shared_references.{o}.{r}.{w}" for o in ("all", "human", "mouse")
                      for r in _SHARED_ROUTES for w in ("right", "right_weighted", "another_gene",
                                                        "another_gene_weighted", "tie", "tie_weighted", "no_gene",
                                                        "no_gene_weighted", "right_at_issue"))
        + ("after.uc_lists.shared_references.references_tested",
           "after.uc_lists.shared_references.references_tested.human",
           "after.uc_lists.shared_references.references_tested.mouse",
           "after.uc_lists.shared_references.not_tested.organism",
           "after.uc_lists.shared_references.not_tested.no_named_list",
           "after.uc_lists.shared_references.series_covered",
           "after.uc_lists.shared_references.series_covered_by_any"),
    },
    "5.11": {"11.1": _opening_tests("gse139249"), "11.2": _opening_tests("gse243981")},
    "5.12": {
        "12.1": tuple(f"after.survey.contradicted_statements.{c}" for c in (
            "stated_for_this_list", "misread", "other_organism", "other_data", "other_step", "other_samples",
            "undecided", "population", "series_drawn")),
    },
    "5.13": {
        "13.1": tuple(f"after.survey.unstated_entries.{c}.{w}" for c in _UNSTATED_CLASSES
                      for w in ("read", "dated_read") + _JUDGEMENTS)
        + tuple(f"after.survey.unstated_entries.universe.{w}" for w in (
            "states_release", "names_reference", "states_release_or_reference", "states_release_or_undecided"))
        + tuple(f"after.survey.unstated_entries.dated.{w}" for w in ("states_release", "states_release_or_reference"))
        + ("after.survey.unstated_entries.universe.no_means", "after.survey.unstated_entries.dated.no_means",
           "after.survey.unstated_entries.read"),
        "13.2": tuple(f"after.survey.dense_heads.{w}" for w in (
            "read", "genes_as_rows", "ids", "names_with_ids", "names_alone", "names_alone.dates",
            "names_alone.every_release", "names_alone.organism_not_dated", "names_alone.no_name_found",
            "names_alone.bands")),
    },
    "5.14": {
        "14.1": tuple(f"after.uc_lists.shared_references_cut.{o}.{r}.{w}" for o in ("all", "human", "mouse")
                      for r in _SHARED_ROUTES for w in ("right", "right_weighted", "another_gene",
                                                        "another_gene_weighted", "tie", "tie_weighted", "no_gene",
                                                        "no_gene_weighted", "right_whole", "differ"))
        + ("after.uc_lists.shared_references_cut.references", "after.uc_lists.shared_references_cut.rows_drawn")
        + tuple(f"after.uc_lists.shared_references_cut.dating.{w}" for w in _CUT_RELATIONS + ("holds_r_star",)),
    },
    "5.15": {"15.1": _opening_toolkits("gse139249"), "15.2": _opening_toolkits("gse243981")},
    "5.16": {
        "16.1": tuple(f"after.uc_lists.distinct_lists.{r}.{w}" for r in _LIST_ROUTES
                      for w in ("right", "another_gene", "at_issue_right")) + ("after.uc_lists.distinct_lists.lists",),
        "16.2": ("after.uc_lists.at_issue_kind.clone_or_accession",)
        + tuple(f"after.uc_lists.at_issue_kind.{g}.{r}.right" for g in ("other_names", "protein_coding")
                for r in _LIST_ROUTES)
        + ("after.uc_lists.at_issue.table_hand.right", "after.uc_lists.hand_release.reference"),
        "16.3": tuple(f"after.uc_lists.dating.{h}.{w}" for h in ("sealed", "open")
                      for w in ("meets_reference", "single_release"))
        + ("after.uc_lists.dating.sealed.one_release_before", "after.uc_lists.dating.sealed.series_missed")
        + tuple(f"after.uc_lists.shared_references.dating.{w}" for w in ("dated", "meets_ids", "apart",
                                                                         "single_release")),
        "16.4": tuple(f"after.survey.dating_known.{o}.{c}.{w}" for o in ("human", "mouse") for c in ("whole", "cut")
                      for w in ("holds", "width_median", "width_largest", "single_release")),
        "16.5": ("after.halves.distinct", "after.halves.distinct_differ", "after.halves.distinct_one_in_twenty"),
        "16.6": ("after.tools.decided_both.idtrack_right", "after.tools.decided_both.followed_right",
                 "after.tools.decided_both.idtrack_minus_followed"),
        "16.7": ("after.sequence.tier2_rule.both.lines_idtrack_exact.homo_sapiens",
                 "after.sequence.tier2_rule.both.lines_idtrack_right.homo_sapiens"),
        "16.8": ("after.recount.recount_cost.cpu_hours", "after.recount.recount_cost.wall_minutes"),
        "16.9": ("after.knowledge.approved_another_gene.hgnchelper", "after.knowledge.approved_no_gene.hgnchelper",
                 "after.knowledge.genesets.hgnchelper.not_whole", "after.knowledge.genesets.hgnchelper.another_gene"),
        "16.10": tuple(f"after.uc_gwas.every_name.{r}.right_1mb" for r in ("exact", "committee", "composite",
                                                                            "idtrack_date")),
        "16.11": ("after.survey.guessers_lists.idtrack_holds", "after.survey.guessers_lists.idtrack_holds_within"),
        "16.12": ("after.crossmodal.network_both_held_out.v11_0_homo_sapiens", "after.tools.hca_rule.right"),
    },
    "5.17": {
        "17.1": ("after.g.answers_judged",) + tuple(f"after.g.comparisons.{w}" for w in (
            "behind", "level", "ahead", "level_current", "behind_lenient", "ahead_lenient", "ahead_listing",
            "ahead_listing_points")) + ("after.g.task_a.undecided_not_right.tool_ahead",),
        "17.2": tuple(f"after.g.names_ids.{w}" for w in ("behind", "behind_lenient", "behind_listing",
                                                          "undecided_not_right.behind"))
        + tuple(f"after.g.task_{t}.{w}" for t in "cde" for w in ("tool_median", "idtrack_median", "points_median",
                                                                 "points_least")),
        "17.3": tuple(f"after.g.reading_{t}.{g}_{w}" for t in "cde" for g in ("not_claimed", "truly_wrong")
                      for w in ("largest", "median")),
    },
}
"""Every row the table holds, by part and by the row of the paper's note: the names each must yield."""


def declared_names(declared: dict | None = None) -> dict[str, tuple[str, str]]:
    """{name: (part, row)} of a declaration (default `DECLARED`)."""
    declared = DECLARED if declared is None else declared
    return {name: (part, r) for part, rows_ in declared.items() for r, names in rows_.items() for name in names}


def rows(parts: dict | None = None) -> list[Row]:
    """The rows of every part (default `PARTS`), each part's `rows()` read from the data root of the
    configuration."""
    out = []
    for module in (PARTS if parts is None else parts).values():
        out.extend(importlib.import_module(f"{__name__}.{module}").rows())
    return out


def tables(parts: dict | None = None) -> dict[str, str]:
    """{path in this repository: text} of every table the parts (default `PARTS`) store, each computed from the data
    root of the configuration (a part's `tables()`)."""
    out = {}
    for module in (PARTS if parts is None else parts).values():
        m = importlib.import_module(f"{__name__}.{module}")
        if hasattr(m, "tables"):
            out.update(m.tables())
    return out


def write_tables(texts: dict[str, str], repository: Path) -> list[Path]:
    """The stored tables (`tables`), written into the repository."""
    out = []
    for rel, content in sorted(texts.items()):
        path = Path(repository) / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")
        out.append(path)
    return out


def unlisted(texts: dict[str, str], stored: tuple | None = None) -> list[str]:
    """Each table computed (`tables`) that is not one of the stored tables (default `STORED`), and each of them that
    no part computes."""
    stored = STORED if stored is None else stored
    return ([f"{rel}: computed, but not one of the stored tables (`after.STORED`)" for rel in sorted(texts)
             if rel not in stored] + [f"{rel}: stored, but no part computes it" for rel in stored if rel not in texts])


def compare_tables(texts: dict[str, str], repository: Path, stored: tuple | None = None) -> list[str]:
    """What `unlisted` names, and each table computed again that differs from the one stored or is not stored."""
    stored = STORED if stored is None else stored
    out = unlisted(texts, stored)
    for rel in sorted(set(texts) & set(stored)):
        path = Path(repository) / rel
        if not path.exists():
            out.append(f"{rel}: computed, not stored")
        elif path.read_text(encoding="utf-8") != texts[rel]:
            out.append(f"{rel}: computed otherwise than stored")
    return out


def _order(r: Row) -> tuple:
    def numbers(x):
        return tuple(int(p) if p.isdigit() else -1 for p in x.split("."))

    return numbers(r.part), numbers(r.row), r.name


def problems(rows_: list[Row], stated_keys=frozenset(), declared: dict | None = None) -> list[str]:
    """What the rule of the table refuses in its rows: a name not well formed, twice, a key of the list of stated
    numbers or not declared; a declared name missing; a part or row other than its declaration's; a half, unit or
    interval not of the table's; a number that is not one; a row without its definition, experiment or source."""
    out = []
    want = declared_names(declared)
    seen = set()
    for r in rows_:
        if not all(isinstance(getattr(r, c), str) for c in COLUMNS):
            out.append(f"{r.name}: a field that is not text")
            continue
        if not NAME.match(r.name):
            out.append(f"{r.name}: not a name of the table (after.<experiment>.<what>, lower case, dots and "
                       "underscores)")
        if r.name in seen:
            out.append(f"{r.name}: twice in the table")
        seen.add(r.name)
        if r.name in stated_keys:
            out.append(f"{r.name}: a key of the list of stated numbers")
        if r.name not in want:
            out.append(f"{r.name}: not declared")
        elif want[r.name] != (r.part, r.row):
            out.append(f"{r.name}: declared in part {want[r.name][0]}, row {want[r.name][1]}, not {r.part}, "
                       f"{r.row}")
        if r.half not in HALVES:
            out.append(f"{r.name}: half {r.half!r} is none of {', '.join(HALVES)}")
        if r.unit not in UNITS:
            out.append(f"{r.name}: unit {r.unit!r} is none of {', '.join(UNITS)}")
        if r.interval not in ("", "wilson", "jeffreys") and not r.interval.startswith("bootstrap over "):
            out.append(f"{r.name}: interval {r.interval!r} is not wilson, jeffreys, a bootstrap over its units or "
                       "none")
        if bool(r.low) != bool(r.high) or bool(r.low) != bool(r.interval):
            out.append(f"{r.name}: an interval needs its two ends and its kind")
        cells = ("k", "n", "low", "high") + (("value",) if r.unit != "text" else ())
        for c in cells:
            if getattr(r, c) and not NUMBER.match(getattr(r, c)):
                out.append(f"{r.name}: {c} {getattr(r, c)!r} is not a number")
        if r.unit != "text" and not r.value:
            out.append(f"{r.name}: no value")
        for c in ("experiment", "definition", "source"):
            if not getattr(r, c).strip():
                out.append(f"{r.name}: no {c}")
        if any("\t" in getattr(r, c) or "\n" in getattr(r, c) for c in COLUMNS):
            out.append(f"{r.name}: a tab or a line break in a field")
    out += [f"{name}: declared in part {p}, row {r}, and not in the table" for name, (p, r) in sorted(want.items())
            if name not in seen]
    return out


def text(rows_: list[Row]) -> str:
    """The table's text: its columns, then one line per row sorted by part, row and name."""
    lines = ["\t".join(COLUMNS)] + ["\t".join(getattr(r, c) for c in COLUMNS) for r in sorted(rows_, key=_order)]
    return "\n".join(lines) + "\n"


def parse(content: str) -> list[Row]:
    """The rows of a table's text (`text`); a head other than the columns, or a line of another length, is an
    error."""
    head, *body = content.rstrip("\n").split("\n")
    if tuple(head.split("\t")) != COLUMNS:
        raise ValueError("the head is not the table's columns")
    out = []
    for line in body:
        cells = line.split("\t")
        if len(cells) != len(COLUMNS):
            raise ValueError(f"a line of {len(cells)} cells, not {len(COLUMNS)}: {line[:60]}")
        out.append(Row(*cells))
    return out


def _number(cell: str):
    if cell == "":
        return None
    return int(cell) if re.fullmatch(r"-?\d+", cell) else float(cell)


def as_json(rows_: list[Row]) -> dict:
    """{name: {value, k, n, low, high, unit}} of the rows, numbers as numbers and an empty cell as null."""
    return {r.name: {"value": r.value if r.unit == "text" else _number(r.value), "k": _number(r.k),
                     "n": _number(r.n), "low": _number(r.low), "high": _number(r.high), "unit": r.unit}
            for r in sorted(rows_, key=_order)}


def json_text(rows_: list[Row]) -> str:
    return json.dumps(as_json(rows_), indent=1, sort_keys=False) + "\n"


def write(rows_: list[Row], repository: Path) -> Path:
    """The stored table (`FILE`)."""
    path = Path(repository) / FILE
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text(rows_), encoding="utf-8")
    return path


def write_json(rows_: list[Row], manuscript: Path) -> Path:
    """`<manuscript>/generated/after_opening.json` (`JSON`)."""
    path = Path(manuscript) / "generated" / JSON
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json_text(rows_), encoding="utf-8")
    return path


def stated_keys(repository: Path) -> frozenset:
    """The keys of the stored list of stated numbers (none where the list is not stored)."""
    import csv

    from idtrack_reproducibility.paper.stated import LIST

    path = Path(repository) / LIST
    if not path.exists():
        return frozenset()
    with open(path, encoding="utf-8", newline="") as fh:
        return frozenset(r["key"] for r in csv.DictReader(fh, delimiter="\t"))


def check_stored(repository: Path, declared: dict | None = None, stored: tuple | None = None) -> list[str]:
    """The stored tables the parts read (`STORED`), each present; the stored table against the rule (`problems`, with
    the list's keys) and against its own text: a table edited by hand (rows out of order, a cell written otherwise
    than `text` writes it) is named. That the stored tables are what their parts compute is checked where the data
    root is at hand (`idtrack-repro paper after --check`)."""
    out = [f"{rel}: not written (`idtrack-repro paper after`)" for rel in (STORED if stored is None else stored)
           if not (Path(repository) / rel).exists()]
    path = Path(repository) / FILE
    if not path.exists():
        return out + [f"{FILE}: not written (`idtrack-repro paper after`)"]
    content = path.read_text(encoding="utf-8")
    try:
        rows_ = parse(content)
    except ValueError as e:
        return out + [f"{FILE}: {e}"]
    out += [f"{FILE}: {p}" for p in problems(rows_, stated_keys(repository), declared)]
    if text(rows_) != content:
        out.append(f"{FILE}: not the text `idtrack-repro paper after` writes from its rows (edited by hand)")
    return out


def compare(rows_: list[Row], repository: Path) -> list[str]:
    """Each row computed again whose cells differ from the stored table's, and each row only one of them holds."""
    path = Path(repository) / FILE
    if not path.exists():
        return [f"{FILE}: not written (`idtrack-repro paper after`)"]
    stored = {r.name: r for r in parse(path.read_text(encoding="utf-8"))}
    now = {r.name: r for r in rows_}
    out = []
    for name in sorted(set(stored) | set(now)):
        a, b = stored.get(name), now.get(name)
        if a is None or b is None:
            out.append(f"{name}: {'computed, not stored' if a is None else 'stored, not computed'}")
            continue
        changed = [c for c in COLUMNS if getattr(a, c) != getattr(b, c)]
        if changed:
            out.append(f"{name}: computed otherwise than stored ({', '.join(changed)})")
    return out


def check_json(path: Path, repository: Path) -> list[str]:
    """A written `after_opening.json` against the stored table."""
    stored = Path(repository) / FILE
    if not stored.exists():
        return [f"{path}: written, but the table {FILE} is not stored"]
    want = json_text(parse(stored.read_text(encoding="utf-8")))
    return [] if Path(path).read_text(encoding="utf-8") == want else [
        f"{path}: not what `idtrack-repro paper after --to` writes from {FILE}"]
