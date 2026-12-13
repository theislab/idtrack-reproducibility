"""The paper's numbers: recounted reads, the marker database and the updaters, joins, the record's facts, and the
engine's statements (`keys`)."""
from __future__ import annotations

from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.numbers import Declare, published, sealed
from idtrack_reproducibility.target import TARGET

PAIR = f"truth/pbmc_1k_v3/exon50/93_{TARGET}"
"""The pilot's library, rule `exon50`, release 93 against the target release: the pair the paper's within-assembly
numbers read (recount's `FIGURE_SCORES`)."""
SCORES = f"{PAIR}/scores_{{label}}.tsv"
SCORES_SEALED = f"{PAIR}/scores_{{label}}_sealed.tsv"
PAIRED_SEALED = f"{PAIR}/paired_{{label}}_sealed.tsv"
SHARES = "tables/{label}/intervals.tsv"
SHARES_SEALED = "tables/{label}/intervals_sealed.tsv"
"""The shares of each route with their intervals (a bootstrap over genes, recount's `intervals`), per library, rule,
pair, part, fold and route: the rows of IDTrack's and the composed routes on the halves held out in the twin, every
other row in the published file."""
WITHIN = {"library": "pbmc_1k_v3", "rule": "exon50", "a": 93, "b": TARGET}
"""The pilot's library within one assembly, release 93 against the target release, in the tables over every pair."""
POOLED_LIBRARY = "all_homo_sapiens"
"""The row of the shares' tables pooled over every human library of a rule and pair (molecule-weighted, as each
library's; its interval from a resampling of genes with all their rows across libraries)."""
PAIRED_POOLED_SEALED = "tables/{label}/intervals_paired_sealed.tsv"
"""Each held-out route's paired difference from the careful route on the pooled row, by the same resampling of genes
(per library, rule, pair, part, fold, route, baseline and endpoint: `difference`, `low`, `high`, `judged_units`)."""
COSTS = "tables/{label}/costs.tsv"
COUNTING = ("prepare", "align", "assign", "molecules")
"""The steps that count a library's reads again at a release: its reads, their alignment, their assignment to genes and
their molecules."""
KEYS_SHARED = "{label}/outcomes/keys_against_shared_identifiers_by_sequence.tsv"
"""The contest of keys against the shared identifiers on IDTrack's answers of the run (`--released`,
`docs/experiments/contests.md`): its published file, the open half."""
ROUTES = "tables/{label}/routes.tsv"
ROUTES_SEALED = "tables/{label}/routes_sealed.tsv"
IDTRACK = "idtrack_{label}"
ACROSS = {"library": "pbmc_1k_v3", "rule": "exon50", "a": 75, "b": TARGET, "across_assemblies": "True"}
"""The pilot's library across the change of assembly: the last release of GRCh37 against the target release."""
RATES = "scores/{label}/rates.tsv"
CENSUS = {"collection": "census_hgnc", "fold": "both", "stratum_kind": "all", "stratum": "all"}
HUMAN = "homo_sapiens"
SAFETY = f"{HUMAN}/facts_{{label}}_joins_safety.tsv"
JOINS_TABLE = f"{HUMAN}/facts_{{label}}_joins_table.tsv"
COHORTS = f"{HUMAN}/facts_{{label}}_cohorts.tsv"
FIRST = {"cohort": "first", "unit": "gene_id", "stratum": "all"}
BY_KIND = "{label}/tables/reliability_by_kind_sealed.tsv"
SEALED_HUMAN = {"organism": HUMAN, "relation": "same", "half": "sealed"}


def _recount(d: Declare) -> None:
    rc = lambda rel: published("recount", rel)  # noqa: E731
    rs = lambda rel: sealed("recount", rel)  # noqa: E731
    main_sealed = {"part": "main", "fold": "sealed"}
    main_both = {"part": "main", "fold": "both"}
    within = ("recount.within_exact_id", "recount.within_best", "recount.within_record_tiers",
              "recount.within_overlap", "recount.within_symbol", "recount.within_molecules",
              "recount.within_another_gene", "recount.within_margin", "recount.relabel_share")
    figure = ("fig2.within.exact_id", "fig2.within.symbol", "fig2.within.best", "fig2.within.molecules")

    def share(key, file, route, *, column="right_share", inner=V.percent(2), kind="comparator", paired=(), note=""):
        d.held(key, file, "sealed", kind, where=WITHIN | main_sealed | {"route": route}, estimate=column,
               low=f"{column}_low", high=f"{column}_high", judged="judged_units", inner=inner, paired=paired,
               note=note)

    # IDTrack within one assembly (Table 1, Results 2, Fig. 2b), on the sealed half
    share("recount.within_idtrack", rs(SHARES_SEALED), IDTRACK, kind="accuracy",
          paired=[k for k in within if k != "recount.within_idtrack"] + list(figure),
          note="molecules IDTrack places on the right gene, within one assembly")
    share("recount.within_another_gene", rs(SHARES_SEALED), IDTRACK, column="another_gene_share", kind="accuracy",
          paired=("recount.within_idtrack", "recount.within_record_tiers"),
          note="molecules IDTrack places on another gene")
    d.held("recount.within_margin", rs(PAIRED_SEALED), "sealed", "accuracy",
           where={"fold": "sealed", "route": IDTRACK, "baseline": "release_aware_tiers", "endpoint": "right"},
           estimate="difference", low="low", high="high", judged="judged_units", inner=V.percent(3),
           paired=("recount.within_idtrack", "recount.within_record_tiers"),
           note="IDTrack less Ensembl's record walked through its tiers, molecules on the right gene, paired on genes")
    d.held("recount.relabel_share", rs(SHARES_SEALED), "sealed", "accuracy",
           where=WITHIN | main_sealed | {"route": IDTRACK},
           estimate="relabel_share", low="relabel_share_low", high="relabel_share_high", judged="judged_units",
           inner=V.percent(1), paired=("recount.within_best",),
           note="IDTrack's molecules on the right gene over those of the best relabelling (the ceiling); not a share "
                "of counting again")
    # the routes beside it, on the same sealed genes (the published file holds every route but IDTrack's sealed rows)
    for key, route, note in (("recount.within_exact_id", "exact_id", "exact matching by gene id"),
                             ("recount.within_best", "oracle", "the ceiling: no relabelling places more"),
                             ("recount.within_record_tiers", "release_aware_tiers",
                              "Ensembl's record walked through its tiers"),
                             ("recount.within_overlap", "overlap", "overlap of gene models"),
                             ("recount.within_symbol", "exact_symbol", "exact matching by symbol"),
                             ("fig2.within.exact_id", "exact_id", "exact matching by gene id"),
                             ("fig2.within.symbol", "exact_symbol", "exact matching by symbol"),
                             ("fig2.within.best", "oracle", "the ceiling")):
        share(key, rc(SHARES), route, paired=("recount.within_idtrack",),
              note=f"molecules on the right gene, {note}, on IDTrack's sealed genes")
    share("recount.within_record_another_gene", rc(SHARES), "release_aware_tiers", column="another_gene_share",
          paired=("recount.within_idtrack", "recount.within_another_gene"),
          note="molecules Ensembl's record walked through its tiers places on another gene")
    # the same two routes stated alone, with no answer of IDTrack in their sentence (the Introduction): both halves
    d.table("recount.intro_exact_id", rc(SCORES), V.percent(2), "both", "alone", column="right_share",
            where=main_both | {"route": "exact_id"},
            note="molecules exact matching by gene id places on the right gene")
    d.table("recount.intro_best", rc(SCORES), V.percent(2, "at_most"), "both", "alone", column="right_share",
            where=main_both | {"route": "oracle"},
            note="the ceiling: no relabelling places more molecules on the right gene (rounded up)")
    for key in ("recount.within_molecules", "fig2.within.molecules"):
        d.table(key, rc(SCORES), V.count(), "sealed", "comparator", column="molecules",
                where=main_sealed | {"route": "oracle"}, paired=("recount.within_idtrack",),
                note="the molecules scored on the sealed half")
    # the class of ids kept while their molecules moved (Fig. 2f), beside IDTrack on the sealed half
    for key in ("recount.kept_id_genes", "fig2.unseen.genes"):
        d.table(key, rc(SCORES), V.count(), "sealed", "comparator", column="detected_misplaced",
                where=main_sealed | {"route": "exact_id"}, paired=("recount.kept_id_idtrack_right",),
                note="detected genes that exact matching by gene id puts on another gene than their molecules (the "
                     "class of an id kept while its molecules moved is a part of them)")
    d.table("fig2.unseen.detected", rc(SCORES), V.count(), "sealed", "comparator", column="detected_genes",
            where=main_sealed | {"route": "exact_id"}, paired=("recount.kept_id_idtrack_right",),
            note="the detected genes of the sealed half (Fig. 2f's note)")
    d.table("recount.kept_id_record_right", rc(SCORES), V.count(), "sealed", "comparator", column="detected_right",
            where={"part": "kept_id_moved", "fold": "sealed", "route": "release_aware_tiers"},
            paired=("recount.kept_id_idtrack_right",),
            note="of the same genes, those Ensembl's record walked through its tiers places right")
    d.table("recount.kept_id_idtrack_right", rs(SCORES_SEALED), V.count(), "sealed", "accuracy",
            column="detected_right", where={"part": "kept_id_moved", "fold": "sealed", "route": IDTRACK},
            paired=("recount.kept_id_genes", "fig2.unseen.genes", "fig2.unseen.detected",
                    "recount.kept_id_record_right"),
            note="of the detected genes whose id was kept while their molecules moved, those IDTrack places right")
    # the joins without a tool, over both halves (no answer of IDTrack)
    for key, route, column, part, note in (
            ("recount.detected_genes", "exact_symbol", "detected_genes", "main", "the detected genes"),
            ("fig2.symbol.detected", "exact_symbol", "detected_genes", "main", "the detected genes"),
            ("recount.symbol_lost_genes", "exact_symbol", "detected_lost", "main",
             "detected genes a join by symbol loses"),
            ("fig2.symbol.lost", "exact_symbol", "detected_lost", "main", "detected genes a join by symbol loses"),
            ("recount.id_lost_genes", "exact_id", "detected_lost", "main", "detected genes a join by gene id loses"),
            ("recount.cluster_markers", "exact_symbol", "genes", "markers", "the vendor's cluster markers"),
            ("recount.symbol_lost_markers", "exact_symbol", "verdict_lost", "markers",
             "cluster markers a join by symbol loses")):
        d.table(key, rc(SCORES), V.count(), "both", "no_idtrack", column=column,
                where={"part": part, "fold": "both", "route": route}, note=note)
    d.word("recount.another_gene_about_word", rc(SCORES), "both", "no_idtrack", column="detected_misplaced",
           where=main_both | {"route": "exact_id"},
           note="detected genes a join by gene id puts on another gene, as a word")
    # the libraries recounted (no answer of IDTrack: a count of the design's libraries)
    within_libraries = {"across_assemblies": "False", "rule": "exon50", "fold": "both"}
    d.word("recount.libraries_within_word", rc(ROUTES), "both", "no_idtrack", column="library",
           where=within_libraries, reduce="distinct", note="libraries recounted within one assembly, as a word")
    d.table("recount.libraries", rc(ROUTES), V.count(), "both", "no_idtrack", column="library",
            where=within_libraries, reduce="distinct", note="libraries recounted within one assembly")
    # across the change of assembly (the pilot's library, GRCh37 against the target release), on the sealed half
    across = ("recount.table1.across_idtrack", "recount.table1.across_another_gene", "recount.table1.across_margin",
              "recount.across_exact_id", "recount.across_record", "fig2.across.exact_id", "fig2.across.record")
    across_sealed = ACROSS | {"fold": "sealed"}
    across_shares = {k: ACROSS[k] for k in ("library", "rule", "a", "b")} | main_sealed
    d.held("recount.table1.across_idtrack", rs(SHARES_SEALED), "sealed", "accuracy",
           where=across_shares | {"route": IDTRACK}, estimate="right_share", low="right_share_low",
           high="right_share_high", judged="judged_units", inner=V.percent(1), paired=across[3:],
           note="molecules IDTrack places on the right gene across the change of assembly")
    d.held("recount.table1.across_another_gene", rs(SHARES_SEALED), "sealed", "accuracy",
           where=across_shares | {"route": IDTRACK}, estimate="another_gene_share", low="another_gene_share_low",
           high="another_gene_share_high", judged="judged_units", inner=V.percent(1),
           paired=("recount.table1.across_idtrack", "recount.across_record"),
           note="molecules IDTrack places on another gene across the change of assembly")
    d.held("recount.table1.across_margin", sealed("recount", ROUTES_SEALED), "sealed", "accuracy",
           where=across_sealed | {"route": IDTRACK}, estimate="vs_release_aware_tiers",
           low="vs_release_aware_tiers_low", high="vs_release_aware_tiers_high", judged="judged_units",
           inner=V.percent(2), paired=("recount.table1.across_idtrack", "recount.across_record"),
           note="IDTrack less the record walked through its tiers across the change of assembly, paired on genes")
    for key, route in (("recount.across_exact_id", "exact_id"), ("recount.across_record", "release_aware_tiers"),
                       ("fig2.across.exact_id", "exact_id"), ("fig2.across.record", "release_aware_tiers")):
        d.held(key, rc(SHARES), "sealed", "comparator", where=across_shares | {"route": route},
               estimate="right_share", low="right_share_low", high="right_share_high", judged="judged_units",
               inner=V.percent(1), paired=("recount.table1.across_idtrack",),
               note=f"molecules {route} places on the right gene across the change of assembly")
    # every human library pooled (the scorecard's first two rows; the pilot's library is the figure's case): IDTrack,
    # the record walked through its tiers and their paired difference, within one assembly and across its change
    for scope, pair in (("within", WITHIN), ("across", ACROSS)):
        pooled = {k: pair[k] for k in ("rule", "a", "b")} | {"library": POOLED_LIBRARY} | main_sealed
        ours, careful = f"recount.pooled.{scope}_idtrack", f"recount.pooled.{scope}_record_tiers"
        d.held(ours, rs(SHARES_SEALED), "sealed", "accuracy", where=pooled | {"route": IDTRACK},
               estimate="right_share", low="right_share_low", high="right_share_high", judged="judged_units",
               inner=V.percent(1), paired=(careful, f"recount.pooled.{scope}_margin"),
               note="molecules IDTrack places on the right gene " + ("within one assembly" if scope == "within" else
                                                                    "across the change of assembly")
                    + ", every human library pooled")
        d.held(careful, rc(SHARES), "sealed", "comparator", where=pooled | {"route": "release_aware_tiers"},
               estimate="right_share", low="right_share_low", high="right_share_high", judged="judged_units",
               inner=V.percent(1), paired=(ours,),
               note="the same molecules placed right by Ensembl's record walked through its tiers")
        d.held(f"recount.pooled.{scope}_margin", rs(PAIRED_POOLED_SEALED), "sealed", "accuracy",
               where=pooled | {"route": IDTRACK, "baseline": "release_aware_tiers", "endpoint": "right"},
               estimate="difference", low="low", high="high", judged="judged_units", inner=V.points(1),
               paired=(ours, careful),
               note="IDTrack less the record walked through its tiers, molecules on the right gene, paired on genes "
                    "across every human library, in points")
    # what an answer by place is worth where the record ends: the engine's rule against the molecules' gene (a rule
    # adopted by a contest, measured on the sealed half; human, across the change of assembly through the chain)
    d.held("recount.across_place_molecules_share",
           sealed("contests", "{label}/tables/place_where_record_ends_by_molecules_sealed.tsv"), "sealed", "contest",
           where={"organism": HUMAN, "library": "distinct genes of every library (the contests' molecules truth)",
                  "relation": "chain", "half": "sealed"},
           estimate="share", low="low", high="high", judged="rule_judged", k="rule_right", n="rule_judged",
           inner=V.percent(1),
           note="retired ids whose record ends and whose gene at the identical place is the gene their molecules go "
                "to, of those the rule speaks for and the molecules judge (the rule speaks for 15 held-out ids, 11 "
                "are judged)")

    # what relabelling and counting again cost (no answer of IDTrack, no fold): the steps' own records
    costs = published("recount", COSTS)
    d.table("recount.relabel_seconds", costs, V.number(0), "none", "no_idtrack", column="wall_seconds",
            where={"library": "pbmc_1k_v3", "kind": "convert", "what": {"prefix": f"idtrack_{{label}}_93_{TARGET}_"}},
            note="seconds IDTrack took to convert release 93's whole gene list to the target release")
    d.table("recount.recount_core_hours", costs, V.number(1), "none", "no_idtrack", column="core_hours_reserved",
            where={"library": "pbmc_1k_v3", "kind": list(COUNTING),
                   "what": ["pbmc_1k_v3", "pbmc_1k_v3_GRCh38", f"pbmc_1k_v3_exon50_{TARGET}"]},
            reduce="sum", note="core hours reserved by the steps that count the library again at the target release")


def _knowledge(d: Declare) -> None:
    kn = published("knowledge", RATES)
    for key, route, column, note in (
            ("knowledge.approved_symbols", "seurat_today", "n", "the approved human symbols given to each updater"),
            ("fig2.repair.symbols", "seurat_today", "n", "the approved human symbols given to each updater"),
            ("knowledge.updater_swapped", "seurat_today", "wrong",
             "approved symbols the toolkit's updater turns into another gene's"),
            ("fig2.repair.today", "seurat_today", "wrong",
             "approved symbols the toolkit's updater turns into another gene's"),
            ("knowledge.updater_swapped_2019", "seurat_2019", "wrong", "the same, by its rule of 2019"),
            ("knowledge.updater_second_swapped", "limma_table", "wrong", "the same, a second updater")):
        d.table(key, kn, V.count(), "both", "no_idtrack", column=column, where=CENSUS | {"route": route}, note=note)
    d.word("knowledge.cellcycle_swapped_word", kn, "both", "no_idtrack", column="n",
           where={"collection": "cc_genes_updated_2019", "route": "exact", "fold": "both", "stratum_kind": "cls",
                  "stratum": "another_gene"},
           note="positions of the shipped cell-cycle list whose symbol is another gene's, as a word")
    for key, stratum, note in (("knowledge.markers_missed_old", "until_2010",
                                "marker entries from papers until 2010 that exact matching does not read"),
                               ("knowledge.markers_missed_recent", "since_2016",
                                "marker entries from papers since 2016 that exact matching does not read")):
        d.table(key, kn, V.percent(0), "both", "no_idtrack", column="none_share",
                where={"collection": "cellmarker2", "route": "exact", "fold": "both", "stratum_kind": "year",
                       "stratum": stratum}, note=note)
    d.table("knowledge.case_gene_sets", published("knowledge", "scores/{label}/tables/census_changed_by_updaters.tsv"),
            V.count(), "open", "case", column="msigdb_sets",
            where={"updater": "seurat_today", "case": 1, "fold": "open"},
            note="sets of one gene-set collection that hold the approved symbol the updater replaces (the case's "
                 "symbol itself): the updater's case by the experiment's rule (`knowledge.report.case`: of the open "
                 "half's symbols it changes, the one the most sets hold)")


def _joins(d: Declare) -> None:
    safety = published("record", SAFETY)
    five = {"years": 5, "fold": "both", "gene_set": "protein_coding"}
    d.table("joins.id_kept_share", safety, V.percent(2), "both", "no_idtrack", column="kept_median",
            where=five | {"route": "id"}, note="protein-coding genes a join by gene id keeps, five years apart")
    d.word("joins.id_kept_in_100", safety, "both", "no_idtrack", column="kept_median", where=five | {"route": "id"},
           scale=100, bound="at_least", note="the same, in whole genes of 100 (rounded down: 'over')")
    d.table("joins.symbol_kept_share", safety, V.percent(2), "both", "no_idtrack", column="kept_median",
            where=five | {"route": "symbol"}, note="protein-coding genes a join by symbol keeps, five years apart")
    d.word("joins.symbol_lost_in_100", safety, "both", "no_idtrack", column="kept_median",
           where=five | {"route": "symbol"}, style="complement", scale=100,
           note="genes a join by symbol does not keep, in whole genes of 100")
    d.table("joins.symbol_wrong_share", safety, V.percent(2), "both", "no_idtrack", column="wrong_median",
            where=five | {"route": "symbol"}, note="protein-coding genes a join by symbol puts in a wrong row")
    table = published("record", JOINS_TABLE)
    across = {"basis": "every_pair", "list": "all", "assembly_change": 1, "gene_set": "protein_coding",
              "fold": "both"}
    d.table("joins.across_id_kept_share", table, V.percent(2), "both", "no_idtrack",
            column="kept_gene_record_share", where=across | {"route": "id"},
            note="genes a join by gene id keeps across the change of assembly")
    d.table("joins.across_symbol_kept_share", table, V.percent(2), "both", "no_idtrack",
            column=["kept_gene_record_share", "kept_transcript_record_share"], combine="sum",
            where=across | {"route": "symbol"}, note="genes a join by symbol keeps across the change of assembly")
    d.table("joins.across_symbol_wrong_share", table, V.percent(2), "both", "no_idtrack",
            column="wrong_by_record_share", where=across | {"route": "symbol"},
            note="genes a join by symbol puts in a wrong row across the change of assembly")


def _record(d: Declare) -> None:
    rec = lambda rel: published("record", rel)  # noqa: E731
    d.table("record.symbols_passed", rec(f"{HUMAN}/facts_{{label}}_census.tsv"), V.count(), "both", "no_idtrack",
            column="n", where={"gene_set": "all", "measure": "... passed between genes apart by record and by place"},
            note="human gene symbols that passed from one gene to another since 2007, by record and by place")
    d.word("record.studied_two_symbols_in_word", rec(f"{HUMAN}/facts_{{label}}_churn.tsv"), "both", "no_idtrack",
           column="share", where={"stratum": "studied:top1000", "measure": "renamed_named"}, style="reciprocal",
           note="n of 'one in n' of the thousand most studied human genes that carried more than one symbol")
    cohorts = rec(COHORTS)
    for key, fate, fmt, scale, note in (
            ("record.fates_unchanged_share", "same", V.percent(1), None, "human gene ids of 2007 unchanged today"),
            ("record.fates_ended_share", "no_recorded_successor", V.percent(1), None,
             "human gene ids of 2007 with no recorded successor"),
            ("record.fates_gene_tier_points", "replaced_gene_record", V.number(1), 100,
             "carried on by the gene's own record, in points of all ids"),
            ("record.fates_second_tier_points", "replaced_by_transcript_record", V.number(1), 100,
             "carried on only by the record of transcripts and translations, in points of all ids"),
            ("record.fates_ended_gene_at_place_points", "no_recorded_successor:gene_there", V.number(1), 100,
             "ended with no recorded successor and a gene at their place today, in points of all ids")):
        d.table(key, cohorts, fmt, "both", "no_idtrack", column="share", where=FIRST | {"fate": fate}, scale=scale,
                note=note)
    d.table("record.fates_carried_share", cohorts, V.percent(1), "both", "no_idtrack", column="share",
            where=FIRST | {"fate": ["replaced_gene_record", "replaced_by_transcript_record"]}, reduce="sum",
            note="human gene ids of 2007 the record carries on to another gene id (both tiers)")


TIE = (" (an answer of k genes that holds the judge's gene counts 1/k in the expected share; under 30 judged units "
       "the count stated is of answers that are exactly the judge's gene, so that a tie counts as not right)")
"""How a tie counts in the reliability experiment's shares (`docs/experiments/reliability.md`), for the notes of the
cells decided by a tie."""


def _engine(d: Declare) -> None:
    by_kind = sealed("reliability", BY_KIND)
    for key, decided_by, truth, note in (
            ("engine.holder", "content", "sequence", "answers decided by the holder of the gene's transcripts"),
            ("engine.right_copy", "tie", "sequence", "answers among several recorded successors (a tie)" + TIE),
            ("engine.kept_id_moved", "tie", "molecules", "listed ids kept while their content moved" + TIE),
            ("engine.record_ends.place", "place", "committees", "where the record ends: by the identical place "
             "(judged by the committees' identifiers: the sequence never judges a place)"),
            ("engine.record_ends.shared_identifier", "shared_identifier", "sequence",
             "where the record ends: by a shared identifier")):
        # the interval over the truth's own unit: the lineage for the sequence, the committee's id for the committees';
        # Wilson's over rows where a row is one unit (the molecules' truth: one row per gene)
        low, high = {"sequence": ("lineage_low", "lineage_high"),
                     "committees": ("truth_unit_low", "truth_unit_high")}.get(truth, ("low", "high"))
        d.held(key, by_kind, "sealed", "accuracy", where=SEALED_HUMAN | {"decided_by": decided_by, "truth": truth},
               estimate="share", low=low, high=high, judged="judged_units", k="right_exact", n="judged",
               inner=V.percent(1),
               note=f"IDTrack's expected share right, human: {note}")


def _contests(d: Declare) -> None:
    # the contest that kept the links through a shared identifier: its published table, the open half (an answer of
    # either side that names k genes, one of them right, scores 1/k)
    for column, fmt, note in (
            ("keys_right", V.number(1), "keys right (a key naming k genes, one of them right, counts 1/k)"),
            ("keys_another_gene", V.number(1), "keys on another gene, counted as the keys right are"),
            ("shared_right", V.number(1), "links through a shared identifier right, counted as the keys right are"),
            ("shared_another_gene", V.number(1), "links through a shared identifier on another gene, counted as the "
                                                 "keys right are"),
            ("judged", V.count(), "the judged lines (5,898 units)")):
        d.table(f"contests.keys_against_shared_identifiers.{column}", published("contests", KEYS_SHARED), fmt,
                "open", "no_sealed", column=column, where={"organism": HUMAN, "relation": "chain", "half": "open"},
                note=f"human through a chain, where record and content are silent (the contest that kept the links): "
                     f"{note}")


def declare(d: Declare) -> None:
    """Declare this part's numbers."""
    _recount(d)
    _knowledge(d)
    _joins(d)
    _record(d)
    _engine(d)
    _contests(d)
