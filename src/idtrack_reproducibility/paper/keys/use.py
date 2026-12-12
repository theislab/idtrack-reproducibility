"""The paper's numbers: identifiers across modalities (`crossmodal`), models in use (`uc_models`) and the cost of a
call (`keys`).

The scorecard's numbers are declared with its constants (`paper.design`); Figure 5 states the keys of the text (the
portal's, the vocabularies' and these)."""
from __future__ import annotations

from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.numbers import Declare, published, sealed

CM = "crossmodal"
UM = "uc_models"

RATES = published(CM, "scores/{label}/rates.tsv")
"""Every task's rates per table, route and half; the rows of IDTrack's readings held out lie in its twin."""
RATES_S = sealed(CM, "scores/{label}/rates_sealed.tsv")
DATING = published(CM, "scores/{label}/dating.tsv")
"""IDTrack's dating of every table read: an instrument's measure over both halves."""
NET_DATING_S = sealed(CM, "scores/{label}/network/dating_sealed.tsv")
EDGES = published(CM, "scores/{label}/network/edges.tsv")
EDGES_S = sealed(CM, "scores/{label}/network/edges_sealed.tsv")
FEATURES = published(CM, "scores/{label}/chromatin/outcome_features.tsv")
FEATURES_S = sealed(CM, "scores/{label}/chromatin/outcome_features_sealed.tsv")
CALLS = published(CM, "scores/{label}/pqtl/calls.tsv")
CALLS_S = sealed(CM, "scores/{label}/pqtl/calls_sealed.tsv")
GRAPH_ONLY_S = sealed(CM, "scores/{label}/graph_only_summary_sealed.tsv")
WITHDRAWN_S = sealed(CM, "scores/{label}/withdrawn_sealed.tsv")
CASES = published(CM, "scores/{label}/cases.tsv")
LEGACY = published(CM, "tables/legacy/instrument.tsv")
LEGACY_TABLE = "TCGA legacy RSEM (2016-01-28 run)"
"""The legacy task's one table (`legacy.routes.TABLE`)."""
NETWORK_TABLE = "v11.0:homo_sapiens"
"""The protein network the text states: the oldest version that the network's download site serves, of human cells
(the rule of the sentence; `network.units`: tables are `v<version>:<organism>`)."""

PAIRED_S = sealed(CM, "scores/{label}/paired_sealed.tsv")
"""IDTrack's readings against the routes compared with them, per task, table and half (every row reads IDTrack)."""
PAIRED_ROUTES = {
    "legacy": ("idtrack", "all", ("coalesced", "symbol_exact")),
    "mutations": ("idtrack", "all", ("coalesced", "symbol_exact")),
    "arrays": ("idtrack", "GPL570", ("coalesced", "symbol_exact", "ensembl_probeset")),
    "guides": ("idtrack", "geckov2_human", ("coalesced", "symbol_exact")),
    "chromatin": ("idtrack_dated", "geneAnnoHg38", ("coalesced", "symbol_exact")),
    "proteomes": ("idtrack", "all", ("coalesced", "name_exact", "uniprot_today")),
    "network": ("idtrack", NETWORK_TABLE, ("coalesced", "id_target", "alias_gene")),
    "pqtl": ("idtrack", "all", ("coalesced", "label_exact")),
    "antibodies": ("idtrack", "all", ("coalesced", "name_exact"))}
"""Per task: the reading of IDTrack the text states, the table it states, and the routes it is paired with (the roles
coalesced, usual and own_key of the experiment's `design.tsv`)."""

STUDIES = {"any": " (the interval resamples the fold's units, pairs of a symbol and a gene id; the rows come from 16 "
                   "studies, and the table's interval over the studies, its columns `_cluster`, is wider)",
           ("coalesced", "right"): " (the interval resamples the fold's units, pairs of a symbol and a gene id; the "
                                   "rows come from 16 studies, over which the table's interval, its columns "
                                   "`_cluster`, is -0.5 to 5.6 points)"}
"""What the interval of a paired difference of the mutations' task rests on, for its notes (`paired_sealed.tsv`)."""

PORTAL_MODELS = published(UM, "derived/tables/{label}/portal_models.tsv")
PORTAL_POOLED = published(UM, "derived/tables/{label}/portal_pooled.tsv")
PORTAL_POOLED_S = sealed(UM, "derived/tables/{label}/portal_pooled_sealed.tsv")
PORTAL_PAIRED_S = sealed(UM, "derived/tables/{label}/portal_paired_sealed.tsv")
PERTURB = published(UM, "derived/tables/{label}/perturb_routes.tsv")
INPUTS = published(UM, "derived/tables/{label}/finetune_inputs.tsv")
ENDPOINT = published(UM, "derived/tables/{label}/finetune_endpoint.tsv")
CLASSIFY_POOLED = published(UM, "derived/tables/{label}/classify_pooled.tsv")
CLASSIFY_POOLED_S = sealed(UM, "derived/tables/{label}/classify_pooled_sealed.tsv")
MODEL = "Immune_All_Low"
"""The classifier's default model, the one the text opens on."""


def _crossmodal(d: Declare) -> None:
    def rows(task: str, route: str, half: str = "sealed", table: str = "all") -> dict:
        return {"task": task, "table": table, "route": route, "per": "row", "half": half}

    def count(key, file, half, kind, column, where, paired=(), note=""):
        d.table(key, file, V.count(), half, kind, column=column, where=where, judged="judged_units", paired=paired,
                note=note)

    # the datings: IDTrack as the instrument (both halves), and the network's dating checked by sequence (sealed);
    # each is the range of the call `date_list` (`words.date` on a tree without source inference)
    for key, task, table, note in (
            ("crossmodal.legacy_dated_release", "legacy", LEGACY_TABLE, "the release the legacy matrix dates to"),
            ("crossmodal.dated_guides_release", "guides", "geckov2_human", "the release the guide library dates to"),
            ("crossmodal.dated_chromatin_release", "chromatin", "geneAnnoHg38",
             "the release the chromatin toolkit's annotation dates to")):
        d.table(key, DATING, V.span(V.count()), "both", "instrument", column=["band_lo", "band_hi"],
                where={"task": task, "table": table, "reading": "idtrack_dated"},
                note=f"{note}: the range of the call `date_list` (one release, or the lowest and the highest release "
                     "the table fits, which may hold releases between them that it does not fit)")
    for key, which, end in (("crossmodal.dated_network_low", "oldest", "lo"),
                            ("crossmodal.dated_network_high", "newest", "hi")):
        d.table(key, DATING, V.count(), "both", "instrument", column=f"band_{end}",
                where={"task": "network", "table": NETWORK_TABLE, "reading": "idtrack_dated"},
                note=f"the {which} release of the range the protein network dates to (the call `date_list`: the "
                     "lowest and the highest release the network fits)")
    net = {"table": NETWORK_TABLE, "half": "sealed"}
    count("crossmodal.dated_network_ids", NET_DATING_S, "sealed", "accuracy", "proteins", net,
          ("crossmodal.dated_network_ids_held",), "the network's proteins with a sequence, of the held-out half")
    count("crossmodal.dated_network_ids_held", NET_DATING_S, "sealed", "accuracy", "identical_at_found", net,
          ("crossmodal.dated_network_ids",),
          "of them, the proteins whose translation at the dated release is the network's own sequence")

    # the legacy matrix: the instrument's check (no answer of IDTrack) and the rows by route on the held-out half
    d.table("crossmodal.legacy_tumors", LEGACY, V.count(), "both", "no_idtrack", column="tumours", reduce="sum",
            note="the tumours of every cohort in both matrices")
    d.table("crossmodal.legacy_rows", LEGACY, V.count(), "both", "no_idtrack", column="legacy_rows", reduce="max",
            note="the rows of the legacy matrix (the same rows in every cohort)")
    count("crossmodal.legacy_judged_rows", RATES, "sealed", "comparator", "units", rows("legacy", "symbol_exact"),
          ("crossmodal.legacy_idtrack_lost",), "the legacy rows the truth judges, of the held-out half")
    count("crossmodal.legacy_symbol_lost", RATES, "sealed", "comparator", "none", rows("legacy", "symbol_exact"),
          ("crossmodal.legacy_idtrack_lost",), "held-out rows lost by a join by name")
    count("crossmodal.legacy_idtrack_lost", RATES_S, "sealed", "accuracy", "none", rows("legacy", "idtrack"),
          ("crossmodal.legacy_symbol_lost", "crossmodal.legacy_turn_lost"), "held-out rows lost by the call")
    count("crossmodal.legacy_symbol_supported", RATES, "sealed", "comparator", "right", rows("legacy", "symbol_exact"),
          ("crossmodal.legacy_idtrack_supported",), "held-out rows joined by name that the tumours support")
    count("crossmodal.legacy_idtrack_supported", RATES_S, "sealed", "accuracy", "right", rows("legacy", "idtrack"),
          ("crossmodal.legacy_symbol_supported", "crossmodal.legacy_turn_supported"),
          "held-out rows the call reads that the tumours support")
    count("crossmodal.legacy_turn_supported", RATES_S, "sealed", "accuracy", "right", rows("legacy", "coalesced"),
          ("crossmodal.legacy_idtrack_supported",), "held-out rows the sources tried in turn read that the tumours "
          "support (a route the authors composed)")
    count("crossmodal.legacy_turn_lost", RATES_S, "sealed", "accuracy", "none", rows("legacy", "coalesced"),
          ("crossmodal.legacy_idtrack_lost",), "held-out rows the sources tried in turn lose")
    count("crossmodal.legacy_turn_contradicted", RATES_S, "sealed", "accuracy", "another", rows("legacy", "coalesced"),
          ("crossmodal.legacy_idtrack_contradicted",), "held-out rows the tumours contradict, sources tried in turn")
    count("crossmodal.legacy_idtrack_contradicted", RATES_S, "sealed", "accuracy", "another",
          rows("legacy", "idtrack"), ("crossmodal.legacy_turn_contradicted",),
          "held-out rows the tumours contradict, the call")
    stops = published(CM, "tables/legacy/ncbi_stops.tsv")
    for key, reason in (("crossmodal.legacy_ncbi_later_gene", "later_gene"),
                        ("crossmodal.legacy_ncbi_no_gene", "no_gene")):
        d.table(key, stops, V.count(), "both", "alone", column="rows", where={"reason": reason},
                note=f"legacy rows where NCBI's record stops: {reason.replace('_', ' ')}")

    # the array, the guides, the chromatin toolkit: counts of the held-out half, the call beside the usual route
    d.table("crossmodal.array_samples", published(CM, "tables/arrays/platforms.tsv"), V.count(), "both", "no_idtrack",
            column="samples", where={"platform": "GPL570"},
            note="the platform's samples in the public archive, as the archive's own summary counted them on the day "
                 "it was fetched (the file's column `fetched`; the sentence says so)")
    gpl = lambda route: rows("arrays", route, table="GPL570")  # noqa: E731
    count("crossmodal.array_probe_sets", RATES, "sealed", "comparator", "units", gpl("symbol_exact"),
          ("crossmodal.array_idtrack_right",), "held-out probe sets judged by the probes' own sequences")
    count("crossmodal.array_symbol_lost", RATES, "sealed", "comparator", "none", gpl("symbol_exact"),
          ("crossmodal.array_idtrack_lost",), "held-out probe sets left without a gene by their symbols")
    count("crossmodal.array_idtrack_lost", RATES_S, "sealed", "accuracy", "none", gpl("idtrack"),
          ("crossmodal.array_symbol_lost", "crossmodal.array_turn_lost"), "held-out probe sets the call leaves "
          "without a gene")
    count("crossmodal.array_symbol_right", RATES, "sealed", "comparator", "right", gpl("symbol_exact"),
          ("crossmodal.array_idtrack_right",), "held-out probe sets right by their symbols")
    count("crossmodal.array_idtrack_right", RATES_S, "sealed", "accuracy", "right", gpl("idtrack"),
          ("crossmodal.array_symbol_right", "crossmodal.array_turn_right"), "held-out probe sets right by the call")
    count("crossmodal.array_turn_right", RATES_S, "sealed", "accuracy", "right", gpl("coalesced"),
          ("crossmodal.array_idtrack_right",), "held-out probe sets right by the sources tried in turn")
    count("crossmodal.array_turn_lost", RATES_S, "sealed", "accuracy", "none", gpl("coalesced"),
          ("crossmodal.array_idtrack_lost",), "held-out probe sets the sources tried in turn leave without a gene")
    gecko = lambda route: rows("guides", route, table="geckov2_human")  # noqa: E731
    count("crossmodal.guides_labels", RATES, "sealed", "comparator", "units", gecko("symbol_exact"),
          ("crossmodal.guides_idtrack_lost",), "held-out gene labels of the 2014 library that the guides judge")
    count("crossmodal.guides_symbol_lost", RATES, "sealed", "comparator", "none", gecko("symbol_exact"),
          ("crossmodal.guides_idtrack_lost",), "held-out labels a join by symbol loses")
    count("crossmodal.guides_idtrack_lost", RATES_S, "sealed", "accuracy", "none", gecko("idtrack"),
          ("crossmodal.guides_symbol_lost", "crossmodal.guides_turn_lost"), "held-out labels the call loses")
    count("crossmodal.guides_turn_lost", RATES_S, "sealed", "accuracy", "none", gecko("coalesced"),
          ("crossmodal.guides_idtrack_lost",), "held-out labels the sources tried in turn lose")
    d.table("crossmodal.guides_younger_ncbi_right_share", RATES, V.percent(1), "both", "alone", column="right",
            divide_by="units", where={"task": "guides", "table": ["brunello", "brie"], "route": "ncbi_record",
                                      "per": "row", "half": "both"},
            note="the 2016 libraries' labels read right by NCBI's own record")
    hg38 = lambda route: rows("chromatin", route, table="geneAnnoHg38")  # noqa: E731
    count("crossmodal.chromatin_genes", RATES, "sealed", "comparator", "units", hg38("symbol_exact"),
          ("crossmodal.chromatin_idtrack_lost",), "held-out genes of the toolkit's annotation that the truth judges")
    count("crossmodal.chromatin_name_lost", RATES, "sealed", "comparator", "none", hg38("symbol_exact"),
          ("crossmodal.chromatin_idtrack_lost",), "held-out genes a join by name leaves without a partner")
    count("crossmodal.chromatin_idtrack_lost", RATES_S, "sealed", "accuracy", "none", hg38("idtrack_dated"),
          ("crossmodal.chromatin_name_lost", "crossmodal.chromatin_turn_lost"),
          "held-out genes without a partner, read by the call at the annotation's date")
    count("crossmodal.chromatin_turn_lost", RATES_S, "sealed", "accuracy", "none", hg38("coalesced"),
          ("crossmodal.chromatin_idtrack_lost",), "held-out genes without a partner, sources tried in turn")
    count("crossmodal.chromatin_idtrack_another", RATES_S, "sealed", "accuracy", "another", hg38("idtrack_dated"),
          ("crossmodal.chromatin_turn_another",), "held-out genes on another gene, read by the call at the date")
    d.table("crossmodal.chromatin_turn_another", RATES_S, V.span(V.count()), "sealed", "accuracy", column="another",
            reduce="range", where=hg38(["coalesced", "coalesced_ensembl_first", "coalesced_name_first"]),
            judged="judged_units", paired=("crossmodal.chromatin_idtrack_another",),
            note="held-out genes on another gene, over the three orders of the sources tried in turn")
    feats = lambda route: {"route": route, "half": "sealed"}  # noqa: E731
    count("crossmodal.chromatin_features", FEATURES, "sealed", "comparator", "features", feats("symbol_exact"),
          ("crossmodal.chromatin_idtrack_lost_features",), "the integration's features, of the held-out half")
    count("crossmodal.chromatin_name_lost_features", FEATURES, "sealed", "comparator", "without",
          feats("symbol_exact"), ("crossmodal.chromatin_idtrack_lost_features",),
          "held-out features that lose their partner by name")
    count("crossmodal.chromatin_idtrack_lost_features", FEATURES_S, "sealed", "accuracy", "without",
          feats("idtrack_dated"), ("crossmodal.chromatin_name_lost_features",
                                   "crossmodal.chromatin_turn_lost_features"),
          "held-out features that lose their partner, read by the call at the date")
    count("crossmodal.chromatin_turn_lost_features", FEATURES_S, "sealed", "accuracy", "without", feats("coalesced"),
          ("crossmodal.chromatin_idtrack_lost_features",), "held-out features that lose their partner, sources "
          "tried in turn")

    # the protein network's strongest links (score 700 or more), of the held-out half
    link = lambda route: {"table": NETWORK_TABLE, "route": route, "half": "sealed"}  # noqa: E731
    for key, file, kind, route, paired in (
            ("crossmodal.network_id_kept_share", EDGES, "comparator", "id_target",
             ("crossmodal.network_idtrack_kept_share",)),
            ("crossmodal.network_alias_kept_share", EDGES, "comparator", "alias_gene",
             ("crossmodal.network_idtrack_kept_share",)),
            ("crossmodal.network_idtrack_kept_share", EDGES_S, "accuracy", "idtrack",
             ("crossmodal.network_id_kept_share", "crossmodal.network_alias_kept_share"))):
        d.held(key, file, "sealed", kind, where=link(route), estimate="kept_right_share", low="kept_right_low",
               high="kept_right_high", judged="judged_units", k="kept_right", n="links", paired=paired,
               note=f"held-out strongest links kept and on no other gene ({route})")
    count("crossmodal.network_id_lost", EDGES, "sealed", "comparator", "lost", link("id_target"),
          ("crossmodal.network_idtrack_lost",), "held-out links a join by protein id loses")
    count("crossmodal.network_id_another", EDGES, "sealed", "comparator", "another", link("id_target"),
          ("crossmodal.network_idtrack_another",), "held-out links a join by protein id puts on another gene")
    count("crossmodal.network_idtrack_lost", EDGES_S, "sealed", "accuracy", "lost", link("idtrack"),
          ("crossmodal.network_id_lost",), "held-out links the call loses")
    count("crossmodal.network_idtrack_another", EDGES_S, "sealed", "accuracy", "another", link("idtrack"),
          ("crossmodal.network_id_another",), "held-out links the call puts on another gene")

    # the plasma platform's associations
    call = lambda route: {"route": route, "half": "sealed"}  # noqa: E731
    count("crossmodal.pqtl_associations", CALLS, "sealed", "comparator", "rows", call("label_exact"),
          ("crossmodal.pqtl_idtrack_lost",), "held-out associations the truth calls cis or trans")
    count("crossmodal.pqtl_label_lost", CALLS, "sealed", "comparator", "no_call", call("label_exact"),
          ("crossmodal.pqtl_idtrack_lost",), "held-out associations lost by label")
    count("crossmodal.pqtl_idtrack_lost", CALLS_S, "sealed", "accuracy", "no_call", call("idtrack"),
          ("crossmodal.pqtl_label_lost",), "held-out associations lost by the call")

    # the proteomes' protein groups, pooled over the deposits
    d.held("crossmodal.proteome_groups_lost_share", RATES_S, "sealed", "accuracy",
           where=rows("proteomes", "idtrack"), estimate="none_share", low="none_low", high="none_high",
           judged="judged_units", k="none", n="units",
           note="held-out protein groups the call loses, pooled over the deposits")

    # the rows only IDTrack answers (beyond every source tried in turn), per task, of the held-out half
    d.held("crossmodal.graph_only_rows_share", GRAPH_ONLY_S, "sealed", "accuracy",
           where={"task": "legacy", "table": "all", "which": "only_idtrack", "half": "sealed"},
           estimate="rows_share", low="rows_low", high="rows_high", judged="table_units", k="rows", n="table_rows",
           note="held-out rows of the legacy matrix that only the call answers")
    for task in ("legacy", "mutations", "arrays", "guides", "chromatin", "proteomes", "network", "pqtl",
                 "antibodies"):
        where = {"task": task, "table": "all", "which": "only_idtrack", "half": "sealed"}
        d.held(f"crossmodal.graph_only_{task}_right_share", GRAPH_ONLY_S, "sealed", "accuracy", where=where,
               estimate="right_share", low="right_low", high="right_high", judged="judged_units", k="right",
               n="judged", note=f"held-out rows only the call answers that are right ({task})")
        count(f"crossmodal.graph_only_{task}_another", GRAPH_ONLY_S, "sealed", "accuracy", "another", where,
              note=f"held-out rows only the call answers that are on another gene ({task})")
    count("crossmodal.graph_only_legacy_supported", GRAPH_ONLY_S, "sealed", "accuracy", "right",
          {"task": "legacy", "table": "all", "which": "only_idtrack", "half": "sealed"},
          note="held-out legacy rows only the call answers that the tumours support")
    count("crossmodal.graph_only_legacy_contradicted", GRAPH_ONLY_S, "sealed", "accuracy", "another",
          {"task": "legacy", "table": "all", "which": "only_idtrack", "half": "sealed"},
          note="held-out legacy rows only the call answers that the tumours contradict")
    withdrawn = {"task": "arrays", "id_db": "ncbi_gene", "id_status": "withdrawn", "route": "idtrack",
                 "half": "sealed"}
    count("crossmodal.withdrawn_probe_sets", WITHDRAWN_S, "sealed", "accuracy", "units", withdrawn,
          note="held-out probe sets whose gene id NCBI has withdrawn, answered by the call")
    count("crossmodal.withdrawn_right", WITHDRAWN_S, "sealed", "accuracy", "right", withdrawn,
          note="of them, right by the probes")

    # IDTrack's reading against the routes compared with it, paired on the same held-out rows: per task, the reading
    # the text states (the call; at the table's date for the chromatin toolkit) on the table it states, against the
    # sources tried in turn, the usual join and the table's own key (`design.tsv`: the roles coalesced, usual and
    # own_key), each difference with a bootstrap over the fold's units
    for task, (idt, table, others) in PAIRED_ROUTES.items():
        for other in others:
            for what, words in (("right", "right"), ("another", "on another gene or answered with none")):
                key = f"crossmodal.paired.{task}.{other}.{what}"
                d.held(key, PAIRED_S, "sealed", "accuracy",
                       where={"task": task, "table": table, "idtrack": idt, "other": other, "half": "sealed"},
                       estimate=f"{what}_diff", low=f"{what}_diff_low_unit", high=f"{what}_diff_high_unit",
                       judged="judged_units", inner=V.points(1),
                       paired=(f"crossmodal.paired.{task}.{other}.{'another' if what == 'right' else 'right'}",),
                       note=f"held-out rows {words}: the call ({idt}) less the route {other} on the same rows "
                            f"({task}, table {table}), in points" + (STUDIES.get((other, what), STUDIES["any"])
                                                                     if task == "mutations" else ""))

    # the named case of the legacy matrix (open by its rule); the join by name lands the case on no gene, so the case
    # has no correlation by name
    case = {"task": "legacy", "rule": "idtrack_right_coalesced_another", "half": "open"}
    d.table("crossmodal.case_rho_dated", CASES, V.number(2), "open", "case", column="rho_idtrack", where=case,
            note="the case's correlation across the same tumours with the gene the call reads the row to")

    # independent of IDTrack, both halves
    d.table("crossmodal.derived_results", published(CM, "tables/mutations/studies.tsv"), V.count(), "both",
            "no_idtrack", column="study", reduce="count", note="the mutation tables read, one per study")
    d.word("crossmodal.name_lost_up_to_fraction_word", RATES, "both", "alone", column=["none", "units"],
           combine="ratio", per_row=True,
           where={"route": ["symbol_exact", "name_exact", "label_exact"], "per": "row", "half": "both",
                  "table": {"not": "all"}, "units": {"above": 0}},
           reduce="max", style="reciprocal", bound="at_least",
           note="the largest share of a table's rows a join by name loses, as 'one in n' (per table: none over "
                "units; the largest is a proteome table of which a join by name loses 4,925 rows of 4,926, so the "
                "word is 'one' and no fraction: the key is printed nowhere)")


def _uc_models(d: Declare) -> None:
    model = {"model": MODEL}  # a model's features read no answer of IDTrack: every model, whatever its half
    # the tutorial's screen: one unit of the open half, a case (counts only)
    tutorial = {"arm": "exact", "fold": "open"}
    d.table("uc_models.tutorial_targets", INPUTS, V.count(), "open", "case", column="targets", where=tutorial,
            note="the tutorial's perturbed genes")
    d.table("uc_models.tutorial_padded", INPUTS, V.count(), "open", "case", column="targets_padded", where=tutorial,
            note="of them, the genes exact matching leaves outside the vocabulary")
    screen = {"route": "exact", "fold": "open"}
    d.table("uc_models.tutorial_cells", PERTURB, V.count(), "open", "case", column="perturbed_cells", where=screen,
            note="the screen's perturbed cells")
    d.table("uc_models.tutorial_cells_padded", PERTURB, V.count(), "open", "case",
            column=["perturbed_cells", "perturbed_cells_target_fed"], combine="difference", where=screen,
            note="of them, the cells whose target exact matching pads")
    restored = {"idtrack": "idtrack_inferred:given", "recipe": "two_line", "updater": "updater",
                "release_dated": "release_dated", "release_latest": "release_latest"}
    for name, route in restored.items():
        d.table(f"uc_models.tutorial_restored_{name}", PERTURB, V.count(), "open", "case", column="targets_fed",
                where={"route": route, "fold": "open"},
                paired=tuple(f"uc_models.tutorial_restored_{n}" for n in restored if n != name),
                note=f"the tutorial's targets inside the vocabulary after the route {route}")
    primary = {"set": "padded_exact", "metric": "pearson_de_delta", "seed": "mean_of_seeds", "fold": "open"}
    d.table("uc_models.tutorial_output_exact", ENDPOINT, V.number(3), "open", "case", column="exact", where=primary,
            note="the model's output on the conditions whose target exact matching pads, arm exact")
    d.table("uc_models.tutorial_output_read", ENDPOINT, V.number(3), "open", "case", column="read", where=primary,
            note="the same, arm read (the targets read by IDTrack)")
    d.table("uc_models.tutorial_output_difference", ENDPOINT, V.number(3), "open", "case", column="difference",
            where=primary, note="read less exact, mean over seeds (a case: no interval)")
    d.table("uc_models.tutorial_output_conditions", ENDPOINT, V.count(), "open", "case", column="conditions",
            where=primary, note="the test conditions whose target exact matching pads")

    # the classifier's models against the portal's names (no answer of IDTrack: every model)
    d.table("uc_models.classifier_genes", PORTAL_MODELS, V.count(), "both", "no_idtrack", column="features",
            where=model, note="the default model's genes")
    d.table("uc_models.classifier_absent", PORTAL_MODELS, V.count(), "both", "no_idtrack", column="absent",
            where=model, note="of them, absent under the portal's names")
    d.table("uc_models.classifier_weight_share", PORTAL_MODELS, V.percent(1), "both", "no_idtrack",
            column="absent_weight_share", where=model, note="their share of the model's absolute weight")
    d.table("uc_models.classifier_clone_based", PORTAL_MODELS, V.count(), "both", "no_idtrack",
            column="absent_clone", where=model, note="of the absent features, clone-based names")
    human = {"organism": "homo_sapiens"}
    d.table("uc_models.classifier_models", PORTAL_MODELS, V.count(), "both", "no_idtrack", column="model",
            where=human, reduce="count", note="the classifier's models of human cells")
    d.table("uc_models.classifier_median_weight_share", PORTAL_MODELS, V.percent(1), "both", "no_idtrack",
            column="absent_weight_share", where=human, reduce="median",
            note="the share of a model's weight on absent features, median over the models")
    d.table("uc_models.classifier_max_weight_share", PORTAL_MODELS, V.percent(1), "both", "no_idtrack",
            column="absent_weight_share", where=human, reduce="max", note="the same, the highest")
    back = {"updater": ("updater", PORTAL_POOLED, "comparator"),
            "release": ("release_dated", PORTAL_POOLED, "comparator"),
            "archives": ("release_latest", PORTAL_POOLED, "comparator"),
            "idtrack": ("idtrack_inferred:given", PORTAL_POOLED_S, "accuracy")}
    for name, (route, file, kind) in back.items():
        d.held(f"uc_models.classifier_{name}_back_share", file, "sealed", kind,
               where={"organism": "homo_sapiens", "route": route, "fold": "sealed"}, estimate="share", low="lower",
               high="upper", judged="judged_units", k="reached", n="absent",
               paired=tuple(f"uc_models.classifier_{n}_back_share" for n in back if n != name),
               note=f"the absent features of the held-out human models for which {route} reaches a name of the "
                    "portal (no truth judges the name)")
    for name, (route, _, _) in back.items():
        if name == "idtrack":
            continue
        d.held(f"uc_models.classifier_idtrack_minus_{name}", PORTAL_PAIRED_S, "sealed", "accuracy",
               where={"organism": "homo_sapiens", "idtrack": back["idtrack"][0], "route": route, "fold": "sealed"},
               estimate="difference", low="lower", high="upper", judged="judged_units", inner=V.points(1),
               paired=("uc_models.classifier_idtrack_back_share", f"uc_models.classifier_{name}_back_share"),
               note=f"the share of absent features given back: IDTrack less {route} on the same held-out human "
                    "models, in points, with the same draws of models for both")

    # the classifier's labels on dated deposits against their authors' labels (the deposit is the unit)
    labels = {"exact": ("exact", CLASSIFY_POOLED, "comparator"), "updater": ("updater", CLASSIFY_POOLED, "comparator"),
              "careful": ("release_stated", CLASSIFY_POOLED, "comparator"),
              "release_dated": ("release_dated", CLASSIFY_POOLED, "comparator"),
              "archives": ("release_latest", CLASSIFY_POOLED, "comparator"),
              "idtrack": ("idtrack_inferred:given", CLASSIFY_POOLED_S, "accuracy")}
    for name, (route, file, kind) in labels.items():
        d.held(f"uc_models.classifier_labels_{name}", file, "sealed", kind,
               where={"reading": "cell", "level": "lineage", "route": route, "fold": "sealed"},
               estimate="share_right", low="share_right_low", high="share_right_high", judged="judged_units",
               k="right", n="scored", paired=tuple(f"uc_models.classifier_labels_{n}" for n in labels if n != name),
               note=f"the held-out deposits' cells whose label by the route {route} is the authors' lineage")
    # the repeated analysis under the careful route stated alone (no answer of IDTrack), against exact matching;
    # beside IDTrack (Fig. 5 f) the careful route is read on the held-out half (`classifier_labels_careful`)
    d.table("uc_models.accuracy_careful_minus_exact", CLASSIFY_POOLED, V.interval(V.percent(1), "95% CI"), "both",
            "alone", column=["minus_exact", "minus_exact_ci:low", "minus_exact_ci:high"],
            where={"reading": "cell", "level": "lineage", "route": "release_stated", "fold": "both"},
            note="the share of cells labelled right under the release the deposit states, less exact matching, "
                 "mean over deposits with a bootstrap interval over deposits")
    d.table("uc_models.accuracy_careful_deposits", CLASSIFY_POOLED, V.count(), "both", "alone", column="judged_units",
            where={"reading": "cell", "level": "lineage", "route": "release_stated", "fold": "both"},
            note="the deposits behind it")


def _cost(d: Declare) -> None:
    timed = published("recount", "undated_call/{label}.tsv")  # one row: one call without a release, on one core
    for key, column, note in (
            ("cost.strings", "strings", "the strings of the timed call that reads a whole list against every release"),
            ("cost.releases", "releases", "the releases it reads them at"),
            ("cost.seconds", "seconds", "its seconds on one core, without a network")):
        d.table(key, timed, V.count() if column != "seconds" else V.number(0), "none", "no_idtrack", column=column,
                where={"cores": 1}, note=note)


def declare(d: Declare) -> None:
    """Declare this part's numbers."""
    _crossmodal(d)
    _uc_models(d)
    _cost(d)
