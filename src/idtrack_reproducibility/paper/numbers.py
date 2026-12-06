"""The numbers and tables the paper states, each read from the file that holds it (docs/paper.md, "Numbers").

`define` registers every value of the paper in a `values.Registry`; `registry` returns it filled. A figure that
states a number in its words takes it from here too (its `plain` text), so that the figure and the prose cannot
disagree. `tables` gives every generated table with its records.

Drafts (keys `draft.*`) are placeholders that prove the chain; they are not results of the paper.
"""
from __future__ import annotations

import csv
from pathlib import Path

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.tables import Column, Table
from idtrack_reproducibility.target import TARGET

__all__ = ["CASES", "G_BY_DISTANCE", "SURVEY", "SURVEY_DATING", "VOCABULARIES", "define", "figure_values", "registry",
           "tables"]

SURVEY = "results/experiments/survey/records/summary.json"
"""The survey's pilot: the tables of its 288 sampled series (docs/experiments/survey.md, "The pilot")."""
SURVEY_DATING = "results/experiments/survey/records/summary_dating.json"
"""The pilot's lists by IDTrack's dating over both halves, the instrument's measures: their ages on the day of deposit
and their agreement within a series (docs/experiments/survey.md, "The pilot")."""
VOCABULARIES = "results/experiments/vocabularies/derived/scores/"
"""The lists that data are joined to, each dated (docs/experiments/vocabularies.md)."""

CASES = {figure: f"src/idtrack_reproducibility/paper/cases_{figure}.json" for figure in ("fig1", "fig2", "fig4")}
"""The stored cases of the illustrations, per figure (`paper.cases`): the numbers printed inside an illustration
are registered from them (keys `fig<n>.a.*`)."""

G_BY_DISTANCE = "results/g/main/all/by_distance.tsv"
"""Family G's lines of families A and A* by their distance in releases to release 115, per subject and organism: n
(the lines kept), right, and the share right among the lines the truth decides (docs/families/g.md, "Tables")."""
SERVICE = "ensembl_rest"
"""The subject of family G that poses the question of history itself: Ensembl's ID History Converter (REST)."""


def define(reg: V.Registry) -> None:
    """Register the paper's values."""
    service = {"subject": SERVICE}
    reg.tsv("draft.distance.organisms", G_BY_DISTANCE, V.count(), column="distance",
            where=service | {"distance": "0-0"}, reduce="count", note="the organisms the service was asked for")
    reg.tsv("draft.distance.current.lowest", G_BY_DISTANCE, V.percent(0, "at_least"), column="rate",
            where=service | {"distance": "0-0"}, reduce="min",
            note="the lowest share right among the organisms, for identifiers of the current release")
    reg.tsv("draft.distance.oldest.range", G_BY_DISTANCE, V.span(V.percent(0)), column="rate",
            where=service | {"distance": "31+"}, reduce="range",
            note="the shares right among the organisms, for the oldest identifiers asked")
    reg.tsv("draft.distance.oldest.organisms", G_BY_DISTANCE, V.count(), column="rate",
            where=service | {"distance": "31+"}, reduce="count",
            note="the organisms with identifiers in the oldest band")
    reg.tsv("draft.distance.oldest.n", G_BY_DISTANCE, V.count(), column="n",
            where=service | {"distance": "31+"}, reduce="sum", note="the lines of the oldest band, all organisms")
    reg.tsv("draft.distance.n.range", G_BY_DISTANCE, V.span(V.count()), column="n", where=service, reduce="range",
            note="the lines behind each point of the draft panel")


def _published(reg: V.Registry, key: str, path: str, fmt: V.Format, *, keys: list | None = None,
               column: str | None = None, where: dict | None = None, reduce: str | None = None,
               note: str = "") -> None:
    """Register a value of an experiment's table by its published path (`sources.locate`): read from the repository
    where the table is published, else from its source in the data root; a table that is awaited, or a field that
    the stored table does not hold yet (a table written before the field or the column was), registers nothing, and the
    figures print `___` for its numbers."""
    try:
        root, file = sources.locate(path, reg.repository, reg.data)
    except sources.Awaited:
        return
    if keys is not None:
        try:
            reg.add(key, V.Source(file, keys, root), fmt, note)
        except (KeyError, IndexError):  # the stored file lacks the field: awaited
            return
    else:
        try:
            sources.table(path, reg.repository, reg.data, reads=tuple(column if isinstance(column, list) else [column]),
                          **(where or {}))
        except sources.Awaited:  # the stored table lacks a column the value selects by or reads: awaited
            return
        reg.tsv(key, file, fmt, column=column, where=where, reduce=reduce, root=root, note=note)


def figure_values(reg: V.Registry) -> None:
    """The numbers that the figures' titles and notes state (keys `fig<n>.*`), each from its experiment's table."""
    # Figure 1: the survey's pilot and the lists that data are joined to
    pub = lambda key, fmt, *keys, note="": _published(reg, key, SURVEY, fmt, keys=list(keys), note=note)  # noqa: E731
    dating = lambda key, fmt, *keys, note="": _published(  # noqa: E731
        reg, key, SURVEY_DATING, fmt, keys=list(keys), note=note)
    one = ("dating", "within_series", "disagreeing", 0)
    dating("fig1.instance.older.low", V.count(), *one, "lists", 0, 1, note="the first release its ids fit, older list")
    dating("fig1.instance.older.high", V.count(), *one, "lists", 0, 2, note="the last release its ids fit, older list")
    dating("fig1.instance.newer.low", V.count(), *one, "lists", 2, 1, note="the first release its ids fit, newer list")
    dating("fig1.instance.newer.high", V.count(), *one, "lists", 2, 2, note="the last release its ids fit, newer list")
    case = ("validation", "disagreements", 0)
    pub("fig1.dates.ids", V.count(), *case, "n", note="the gene ids of the list that states another release")
    pub("fig1.dates.newest", V.count(), *case, "band_hi",
        note="the newest release of that list's band: the releases at which its ids fit best")
    pub("fig1.dates.oldest", V.count(), *case, "band_lo", note="the oldest release of that list's band")
    pub("fig1.dates.stated", V.count(), *case, "stated", 0, note="the release that deposit states")
    pub("fig1.dates.at_stated", V.count(), *case, "count_at_stated", "97",
        note="the ids of that list found at the release its deposit states")
    pub("fig1.census.sampled", V.count(), "stated", "series", note="the series of the pilot's sample")
    pub("fig1.census.universe", V.count(), "universe", "series", note="the series of the survey's universe")
    age = ("dating", "age_months", "from_newest", "ids_one_per_series")
    dating("fig1.census.dated", V.count(), *age, "n", note="the sampled series with a list of gene ids dated")
    dating("fig1.census.age.median", V.count(), *age, "p50",
        note="months from the newest release of the list's band to the deposit, median over series")
    dating("fig1.census.age.p90", V.count(), *age, "p90",
        note="months from the newest release of the list's band to the deposit, ninth decile over series")
    pub("fig1.stated.series", V.count(), "stated", "stated", note="sampled series that state a release")
    pub("fig1.stated.share", V.percent(0), "stated", "weighted_share_stated", "true",
        note="the share of the universe that states a release, weighted by stratum")
    pub("fig1.stated.assembly", V.count(), "stated", "with_assembly_only", note="series that state an assembly only")
    pub("fig1.stated.checked", V.count(), "validation", "of", "ids",
        note="lists of gene ids whose deposit states a release")
    pub("fig1.stated.held", V.count(), "validation", "held", "ids",
        note="of them, the lists whose dated range holds the stated release")
    table = VOCABULARIES + "table.tsv"
    _published(reg, "fig1.joined.lists", table, V.count(), column="list_id", reduce="count",
               note="the lists that data are joined to")
    _published(reg, "fig1.joined.dated", table, V.count(), column="list_id", where={"status": "read"},
               reduce="count", note="of them, the lists read and dated")
    _published(reg, "fig1.joined.oldest", table, V.number(1), column="years_from_target", where={"status": "read"},
               reduce="max", note="years from the oldest list's release to the target release")
    _published(reg, "fig1.dating.checked", VOCABULARIES + "validation.tsv", V.count(), column="n",
               where={"statement": "any"}, note="lists whose makers state a release")
    _published(reg, "fig1.dating.holds", VOCABULARIES + "validation.tsv", V.count(), column="holds",
               where={"statement": "any"}, note="of them, the lists whose dated range holds the stated release")

    def tsv(key: str, path: str, fmt: V.Format, column: str, note: str, reduce: str | None = None, **where) -> None:
        _published(reg, key, path, fmt, column=column, where=where, reduce=reduce, note=note)

    # Figure 1a: the numbers printed inside the overview, from its stored cases
    if (reg.repository / CASES["fig1"]).is_file():
        def case(key: str, note: str, *keys) -> None:
            reg.add(f"fig1.a.{key}", V.Source(CASES["fig1"], list(keys)), V.count(), note)

        whole = ("page", "whole")
        case("series.several", "sampled series with several gene lists", "page", "series_of_the_pilot",
             "with_several_lists")
        case("series.same", "of them, the series whose lists date to one release", "page", "series_of_the_pilot",
             "lists_of_one_release")
        case("older.rows", "rows of the older list of the instance", "page", "lists", 0, "rows")
        case("newer.rows", "rows of the newer list of the instance", "page", "lists", 1, "rows")
        case("window.first", "the first line of the older list drawn", "page", "window", "first_line")
        case("window.last", "the last line of the older list drawn", "page", "window", "last_line")
        case("window.rows", "the rows of the older list drawn", "page", "window", "rows")
        case("window.by_name", "of them, the rows that meet their gene's row by name", "page", "window",
             "by_name_right")
        case("window.by_id", "of them, the rows that meet their gene's row by gene id", "page", "window",
             "by_id_right")
        case("whole.by_name", "rows of the older list that meet their gene's row by name", *whole, "by_name", "right")
        case("whole.by_name.lost", "rows of the older list whose name the newer list does not hold", *whole,
             "by_name", "lost")
        case("whole.by_name.another", "rows of the older list whose name meets another gene's row", *whole,
             "by_name", "another_row_of_the_older_list")
        case("whole.by_id", "gene ids that both lists hold", *whole, "shared_ids")
        case("whole.no_partner", "rows of the older list whose gene id the newer list does not hold", *whole,
             "older_without_partner")
        case("whole.two_names", "gene ids that the two lists write under two names", *whole, "shared_ids_two_names")
        case("whole.two_genes", "names that the two lists write on two gene ids", *whole, "names_on_two_ids")
        read = (*whole, "without_partner_read")
        case("read.gene", "of the rows without a partner by gene id, those IDTrack reads to a gene of the release "
             "asked", *read, "to_a_gene")
        case("read.record", "of them, on Ensembl's record alone", *read, "record")
        case("read.inferred", "of them, on an inferred link", *read, "inferred")
        case("read.none", "rows without a partner by gene id that have no gene at the release asked", *read, "none")
        join = (*whole, "without_partner_asked_at_the_newer_release")
        case("join.meet", "rows without a partner by gene id that meet a row of the newer list when read at their "
             "list's release", *join, "meet")
        judged = (*whole, "read_and_asked_at_the_newer_release")
        case("join.own", "rows read at their list's release that arrive on their own gene id in the newer list",
             *judged, "on_the_own_id")
        case("join.another", "rows read at their list's release that arrive on another row of the newer list",
             *judged, "on_another_row")
        case("join.not_judged", "rows that meet a row of the newer list and are not judged: the newer list does "
             "not hold their gene id", *judged, "not_judged_meet")
        case("kind.inferred", "rows of the older list read on an inferred link", *whole, "read_by_id", "inferred")
        case("kind.another_id", "rows of the older list that the record carries to another gene id", *whole,
             "read_by_id", "another_id")
        case("kind.none", "rows of the older list with no gene at the release asked", *whole, "read_by_id", "none")
        case("crossing.kind", "UniProt accessions attached at some release and in no table of the last release",
             "crossings", 0, "identifiers_of_its_kind")
        case("crossing.releases", "releases at which the accession drawn was attached", "crossings", 0,
             "n_releases")

    # Figure 2: recounted reads (the pilot's library, release 93 and the target release; the part outside the
    # pseudoautosomal regions) and the symbol updaters
    recount = f"results/experiments/recount/truth/pbmc_1k_v3/exon50/93_{TARGET}/scores_{{label}}.tsv"
    main = {"fold": "open", "part": "main"}
    tsv("fig2.within.exact_id", recount, V.percent(2), "right_share", "molecules on the right gene, exact gene id",
        route="exact_id", **main)
    tsv("fig2.within.symbol", recount, V.percent(2), "right_share", "molecules on the right gene, exact symbol",
        route="exact_symbol", **main)
    tsv("fig2.within.best", recount, V.percent(2), "right_share",
        "molecules on the right gene, the best possible relabelling", route="oracle", **main)
    tsv("fig2.within.molecules", recount, V.count(), "molecules", "the molecules scored", route="oracle", **main)
    tsv("fig2.symbol.lost", recount, V.count(), "detected_lost", "detected genes lost by exact symbol",
        route="exact_symbol", **main)
    tsv("fig2.symbol.detected", recount, V.count(), "detected_genes", "the detected genes", route="exact_symbol",
        **main)
    tsv("fig2.unseen.genes", recount, V.count(), "detected_misplaced",
        "detected genes whose id was kept while their molecules moved", route="exact_id", **main)
    census = {"collection": "census_hgnc", "fold": "both", "stratum_kind": "all", "stratum": "all"}
    rates = "results/experiments/knowledge/scores/{label}/rates.tsv"
    tsv("fig2.repair.today", rates, V.count(), "wrong", "approved symbols an updater turns into another gene's",
        route="seurat_today", **census)
    tsv("fig2.repair.symbols", rates, V.count(), "n", "the approved human symbols asked", route="seurat_today",
        **census)
    # Figure 3: names in papers
    primers = "results/experiments/uc_lncrna/scores/{label}/headline.tsv"
    by_primer = {"truth": "primer", "stratum": "all", "fold": "open"}
    tsv("fig3.primers.names", primers, V.count(), "n", "names judged by the primers papers print",
        route="exact_target", **by_primer)
    tsv("fig3.primers.today", primers, V.percent(0), "right_share", "names read right by Ensembl's current table",
        route="exact_target", **by_primer)
    tsv("fig3.primers.idtrack", primers, V.percent(0), "right_share", "names read right by IDTrack with no release",
        route="idtrack_undated", **by_primer)
    places = "results/experiments/uc_gwas/scores/{label}/rates.tsv"
    changed = {"scope": "open", "subset": "changed"}
    tsv("fig3.places.names", places, V.count(), "units", "reported names that no current table holds",
        route="committee", **changed)
    tsv("fig3.places.papers", places, V.count(), "papers", "the papers that report them", route="committee",
        **changed)
    for key, route in (("committee", "committee"), ("recipe", "composite"), ("idtrack", "idtrack_date")):
        tsv(f"fig3.places.{key}", places, V.percent(1), "right_1mb_share",
            f"names read as a gene at the place of the paper's lead variant, {route}", route=route, **changed)
    signatures = "results/experiments/uc_lncrna/signatures/{label}/headline.tsv"
    clone = {"stratum": ["clone", "cited|clone"], "fold": "open"}
    tsv("fig3.signatures.n", signatures, V.count(), "complete", "signatures with a clone-based name", "count",
        route="exact_v36", **clone)
    tsv("fig3.signatures.newest", signatures, V.count(), "complete",
        "signatures computed whole by the newest archived table", "sum", route="newest", **clone)
    tsv("fig3.signatures.idtrack", signatures, V.count(), "complete", "signatures computed whole by IDTrack", "sum",
        route="idtrack_undated", **clone)
    # Figure 4: Ensembl's record
    outcomes = "results/experiments/rebuild/products/homo_sapiens/scores/outcomes.tsv"
    tier = {"stratum": "primary_within", "rule": "record_tier2", "fold": "both"}
    tsv("fig4.tier.human", outcomes, V.percent(0), "proposes",
        "human ids without a gene-tier successor that the second tier gives one", **tier)
    tsv("fig4.tier.agree", outcomes, V.percent(1), "recorded_found",
        "human ids for which the second tier names a successor of the first", **tier)
    followed = "results/experiments/tools/tables/followed.tsv"
    old = {"organism": "homo_sapiens", "subset": "a1+astar", "half": "open"}
    tsv("fig4.readings.service", followed, V.percent(1), "rate",
        "old human gene ids read right by Ensembl's service followed to the end", route="rest_followed", **old)
    tsv("fig4.readings.lines", followed, V.count(), "lines", "the old human gene ids asked", route="rest_followed",
        **old)
    steps = "results/experiments/rebuild/products/homo_sapiens/scores/by_step.tsv"
    last = {"new_release": [str(r) for r in range(TARGET - 9, TARGET + 1)], "fold": "both"}
    tsv("fig4.rebuilt.found", steps, V.count(), "primary_ids_found",
        "recorded successions of the last ten human steps found again from two gene sets", "sum", **last)
    tsv("fig4.rebuilt.recorded", steps, V.count(), "primary_ids_with_tier1",
        "recorded successions of the last ten human steps", "sum", **last)
    # Figure 5: in use
    migration = {"migration": "schema_7_0", "organism": "homo_sapiens", "region": "primary"}
    classes = "results/experiments/portal/scored_{label}/classes.tsv"
    tsv("fig5.portal.removed", classes, V.count(), "of", "human gene ids a portal's change of release removed",
        half="both", record_class="merged_into_present", **migration)
    tsv("fig5.portal.merged", classes, V.count(), "ids", "of them, merged by the record into a gene still present",
        half="both", record_class="merged_into_present", **migration)
    policies = "results/experiments/portal/scored_{label}/policies.tsv"
    tsv("fig5.portal.walk", policies, V.count(), "right_by_place", "removed ids the record walked restores rightly",
        half="open", policy="sum_recorded_tiers", **migration)
    tsv("fig5.portal.judged", policies, V.count(), "ids", "the removed ids judged", half="open",
        policy="sum_recorded_tiers", **migration)
    tsv("fig5.counts.old", "results/experiments/vocabularies/derived/scores/inputs.tsv", V.span(V.percent(1)),
        "restorable_counts_share", "counts of a 2016 dataset that a symbol-keyed vocabulary does not receive and "
        "the record walked puts back, over four vocabularies", "range",
        vocab=["scgpt_vocab", "scfoundation", "uce", "cellfm"], dataset="tenx_hg19_110", reference="walk",
        half="both")


def registry(repository: Path, data: Path | None = None) -> V.Registry:
    """The registry with every value of the paper read."""
    reg = V.Registry(Path(repository), Path(data) if data else None)
    define(reg)
    figure_values(reg)
    return reg


def _band_order(band: str) -> int:
    return int(band.split("-")[0].rstrip("+"))


def tables(repository: Path, data: Path | None = None) -> list[tuple[Table, list[dict[str, str]]]]:
    """Every generated table of the paper, with its records."""
    with open(Path(repository) / G_BY_DISTANCE, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["subject"] == SERVICE]
    rows.sort(key=lambda r: (r["organism"], _band_order(r["distance"])))
    for r in rows:
        r["organism_words"] = r["organism"].replace("_", " ").capitalize()
        r["band"] = r["distance"].replace("+", " or more").replace("-", "--") if r["distance"] != "0-0" else "0"
        r["rate"] = float(r["rate"]) if r["rate"] else ""
        r["n"], r["right"] = int(r["n"]), int(r["right"])
    draft = Table("draft_distance", (Column("organism_words", lambda r: "\\textit{" + r["organism_words"] + "}"),
                                     Column("band"), Column("n", V.count()), Column("right", V.count()),
                                     Column("rate", V.percent(1))),
                  V.Source(G_BY_DISTANCE, {"where": {"subject": SERVICE}, "column": ["organism", "distance", "n",
                                                                                     "right", "rate"]}))
    return [(draft, rows)]
