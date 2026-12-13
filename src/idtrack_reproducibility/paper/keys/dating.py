"""The paper's numbers: the census of public series and the lists that data are joined to, with Figure 1 (`keys`).

The census dates every list by the overlap of its identifiers with each release's gene table, without IDTrack
(docs/experiments/survey.md, "The census"): its numbers read the analysis file over every series (`all`), the seen ones
included, since nothing of IDTrack is judged in them. IDTrack's own dating of the census is the instrument, in its own
file over both halves, and is stated in the supplement beside them. The instance (one series whose two samples were
made with two references) and the stated case (GSE163218) are cases of the open half. The lists that data are joined to
are dated by overlap too (`vocabularies`)."""
from __future__ import annotations

from idtrack_reproducibility.experiments.survey import case as SURVEY_CASE
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.numbers import CASES, Declare, published, sealed

CENSUS = published("survey", "records/census/analysis_idtrack-{label}.json")
"""The census's analysis: every number by overlap over every series (`all`), and by halves where IDTrack is judged."""
CENSUS_SEALED = sealed("survey", "records/census/analysis_idtrack-{label}_sealed.json")
"""The census's summaries of IDTrack's dating judged on the sealed half and on both."""
INSTANCE = published("survey", f"records/census/instance_{SURVEY_CASE.SERIES}.json")
"""The instance's table (`instance_{series}.json` of the series `cases.FIG1` opens on): its two samples joined by name
and by id, and each list dated by overlap, its range in the fields `low` and `high`."""
PILOT_DATING = published("survey", "records/summary_dating.json")
"""The pilot's lists by IDTrack's dating over both halves (the instrument)."""
INSTANCE_MODULE = "src/idtrack_reproducibility/experiments/survey/instance.py"
"""The instance's code: the number of largest differences it looks at (`TOP`)."""
ANALYSIS_MODULE = "src/idtrack_reproducibility/experiments/survey/analysis.py"
"""The census's analysis code: the width from which a band is called wide (`WIDE`)."""
TABLE = published("vocabularies", "derived/scores/table.tsv")
VALIDATION = published("vocabularies", "derived/scores/validation.tsv")
INPUTS = published("vocabularies", "derived/scores/inputs.tsv")
OVERLAP = published("vocabularies", "derived/dating/overlap.tsv")

SYMBOL_KEYED = ["scgpt_vocab", "scfoundation", "uce", "cellfm"]
"""The four model vocabularies keyed by symbol."""
DATASET_2016 = "tenx_hg19_110"
DATASETS_LATER = ["tenx_grch38_300", "tenx_grch38_2020a"]
"""The vendor's datasets of 2016, and of 2018 and 2021."""
DATED = ["whole", "near", "no_single", "spread"]
"""The fits of a list that give it a range of releases (`vocabularies.date`): every fit but `none_found`."""
CASE = {"series": "GSE163218"}
"""The stated case: a mouse series whose list contradicts the release it states (of the open half)."""


def _census(d: Declare) -> None:
    c = CENSUS

    def interval(key, inner, *path, estimate="share", note=""):
        """A headline number of the census with its 95% interval: the estimate and its ends (`lo`, `hi`) at `path`."""
        d.json(key, c, V.interval(inner), "both", "no_idtrack", *[[*path, f] for f in (estimate, "lo", "hi")],
               note=note)

    states = ("front", "statements", "states_release", "all")
    d.json("survey.series", c, V.count(), "both", "no_idtrack", *states, "n",
           note="the census's series with a statement read")
    d.json("survey.universe", c, V.count(), "both", "no_idtrack", "reach", "universe",
           note="the series of the survey's universe")
    interval("survey.stated_share", V.percent(0), *states, note="series that state the release of their annotation")
    d.json("survey.stated_in_word", c, V.word("reciprocal"), "both", "no_idtrack", *states, "share",
           note="the n of 'one in n' series that state the release")
    d.json("survey.stated_assembly_only", c, V.count(), "both", "no_idtrack", "front", "statements", "assembly_only",
           "all", "k", note="series that state an assembly only")
    interval("survey.named_reference_share", V.percent(1), "front", "statements", "names_reference", "all",
             note="series that name a reference from which the release follows")
    nomeans = ("front", "no_means_to_know_the_release", "all", "share")
    interval("survey.no_means_share", V.percent(1), *nomeans[:-1], note="series that neither state a release nor name a reference")
    d.json("survey.no_means_in_word", c, V.word(scale=5, bound="at_least"), "both", "no_idtrack", *nomeans,
           note="the m of 'm in five' series that give no means to know the release")
    d.json("survey.contradicted_series", c, V.count(), "both", "no_idtrack", "validation_overlap",
           "series_any_contradicted", "k", note="pairs of a series and a release it states for which a dated list of "
           "the series contradicts the release (a series that states two releases counts twice)")
    d.json("survey.contradicted_stated", c, V.count(), "both", "no_idtrack", "validation_overlap",
           "series_any_contradicted", "n", note="pairs of a series and a release it states, of series that have a "
           "dated list (a series that states two releases counts twice)")
    d.json("survey.contradicted_in_word", c, V.word("reciprocal"), "both", "no_idtrack", "validation_overlap",
           "series_any_contradicted", "share", note="the n of 'one stated release in n is contradicted'")
    interval("survey.contradicted_share", V.percent(1), "validation_overlap", "series_any_contradicted",
             note="pairs of a series and a release it states, of series that have a dated list: those whose stated "
                  "release a list of the series contradicts")
    d.json("survey.arbiter_lists", c, V.count(), "both", "no_idtrack", "front", "arbiter",
           "with_a_packaged_reference", note="contradicted lists that are, id for id, a packaged reference")
    d.json("survey.arbiter_contradicted_lists", c, V.count(), "both", "no_idtrack", "front", "arbiter",
           "contradicted_lists", note="lists that contradict their deposit's stated release")
    whole = ("partial", "whole")
    d.json("survey.width_dated_lists", c, V.count(), "both", "no_idtrack", *whole, "lists",
           note="dated whole lists")
    d.json("survey.width_within_two_lists", c, V.count(), "both", "no_idtrack", *whole, "within_two", "k",
           note="dated whole lists whose range is one or two releases wide")
    d.json("survey.width_within_two_in_ten_word", c, V.word(scale=10, bound="at_least"), "both", "no_idtrack",
           *whole, "within_two", "share", note="the m of 'm whole lists in ten date to within two releases'")
    d.json("survey.width_wide_lists", c, V.count(), "both", "no_idtrack", *whole, "wide", "lists",
           note="whole lists whose range is at least the wide width")
    d.json("survey.width_wide_releases", ANALYSIS_MODULE, V.count(), "none", "design", "WIDE",
           note="the width in releases from which a range is called wide")
    d.json("survey.not_dated_lists", c, V.count(), "both", "no_idtrack", "front", "not_dated", "lists",
           note="lists read that were not dated")
    d.json("survey.not_dated_of_lists", c, V.count(), "both", "no_idtrack", "front", "not_dated", "of",
           note="every list read")
    # the age on the day of deposit, by overlap
    sub = ("age", "to_submission")
    interval("survey.age_median_months", V.number(0), *sub, estimate="median", note="months from the release a series' lists date to, to its submission, median over series")
    d.json("survey.series_dated", c, V.count(), "both", "no_idtrack", "dated_series",
           note="series with a list dated by overlap, over every series")
    d.json("survey.age_years_word", c, V.word(scale=1 / 12), "both", "no_idtrack", *sub, "median",
           note="the median age to submission in whole years")
    d.json("survey.age_public_months", c, V.number(0), "both", "no_idtrack", "age", "all", "median",
           note="months from the release to the series' first public date, median over series")
    by_year = ("age", "to_submission_by_year")
    interval("survey.age_first_year_months", V.number(0), *by_year, "2019", estimate="median", note="the median age to submission of the series deposited in 2019")
    interval("survey.age_last_year_months", V.number(0), *by_year, "2026", estimate="median", note="the median age to submission of the series deposited in 2026")
    d.json("survey.age_early_years_word", c, V.word(scale=1 / 12), "both", "no_idtrack", *by_year, "2021", "median",
           note="the median age to submission of the series of 2021, in whole years ('about')")
    d.json("survey.age_late_years_word", c, V.word(scale=1 / 12, bound="at_least"), "both", "no_idtrack", *by_year,
           "2026", "median", note="the median age to submission of the series of 2026, whole years rounded down "
           "('more than')")
    d.json("survey.age_growth_months_word", c, V.word(), "both", "no_idtrack", "age", "growth_by_year", "slope",
           note="months by which the median age grows with every year of deposit ('about')")
    interval("survey.age_growth_months", V.number(1), "age", "growth_by_year", estimate="slope",
             note="months by which the median age grows with every year of deposit, with its interval over series (the "
                  "least-squares slope of each year's median age at submission over the year, each year weighted by "
                  "its series)")
    lag = ("age", "vendor_lag")
    interval("survey.age_newest_reference_months", V.number(0), *lag, "age_at_newest", estimate="median",
             note="the median age of series on the vendor's newest packaged reference of their day, in months from "
                  "the release's date to the series' first public date")
    interval("survey.age_no_vendor_share", V.percent(0), *lag, "not_vendor", note="dated series whose list is no vendor's packaged reference")
    # series that mix releases, and the forms of their lists
    mixed = ("front", "mixed_series", "halves", "all")
    d.json("survey.mixed_series_count", c, V.count(), "both", "no_idtrack", *mixed, "k",
           note="series with several dated whole lists whose lists date to more than one release")
    d.json("survey.mixed_series_of", c, V.count(), "both", "no_idtrack", *mixed, "n",
           note="series with several dated whole lists")
    interval("survey.mixed_series_share", V.percent(1), *mixed, note="of series with several lists, those that mix releases")
    d.json("survey.mixed_series_in_word", c, V.word("reciprocal"), "both", "no_idtrack", *mixed, "share",
           note="the n of 'one series in n mixes releases'")
    symbols = ("front", "forms_by_series", "symbols_only", "all")
    d.json("survey.symbols_only_series", c, V.count(), "both", "no_idtrack", *symbols, "k",
           note="series whose lists carry no gene ids")
    d.json("survey.symbols_only_of", c, V.count(), "both", "no_idtrack", *symbols, "n", note="the series read")
    d.json("survey.symbols_only_in_word", c, V.word("reciprocal"), "both", "no_idtrack", *symbols, "share",
           note="the n of 'one public series in n is deposited with symbols alone'")
    interval("survey.symbols_only_share", V.percent(1), *symbols, note="series whose lists carry no gene ids")
    interval("survey.packaged_share", V.percent(1), "front", "packaged_references", "series", "all", note="dated series whose list is one of the packaged references")
    d.json("survey.packaged_references", c, V.count(), "both", "no_idtrack", "front", "packaged_references", "keys",
           note="id sets shared by enough series to be a packaged reference")
    blind = ("front", "blind_check", "all", "lists_held")
    d.json("survey.blind_held", c, V.count(), "both", "no_idtrack", *blind, "k",
           note="stated lists whose band by overlap holds the stated release")
    d.json("survey.blind_checked", c, V.count(), "both", "no_idtrack", *blind, "n",
           note="the stated lists checked")
    interval("survey.blind_held_share", V.percent(1), *blind,
             note="stated lists whose band by overlap holds the stated release, with the interval over series")
    d.json("survey.guessers_held", c, V.count(), "both", "alone", "guessers_common_by_half", "both", "all_organisms",
           "common", "all", "genevintage", "stated_in_answer_set", "k",
           note="of the stated lists the guessers were given (7,133, not every list checked), those the published "
                "guesser genevintage holds (its answer set)")
    # the stated case (open half): its list against the release it states
    case = ("validation_overlap", "disagreements", CASE)
    for key, fig in (("survey.case_ids", "fig1.dates.ids"),):
        for k in (key, fig):
            d.json(k, c, V.count(), "open", "case", *case, "counts", "ids", "n",
                   note="the gene ids of the stated case's list")
    for k in ("survey.case_best", "fig1.dates.newest"):
        d.json(k, c, V.count(), "open", "case", *case, "band_hi",
               note="the newest release of the stated case's band: where its ids fit best")
    d.json("fig1.dates.oldest", c, V.count(), "open", "case", *case, "band_lo",
           note="the oldest release of the stated case's band")
    for k in ("survey.case_stated", "fig1.dates.stated"):
        d.json(k, c, V.count(), "open", "case", *case, "stated", note="the release the stated case states")
    d.json("fig1.dates.at_stated", c, V.count(), "open", "case", *case, "counts", "ids", "at_stated",
           note="the stated case's ids found at the release it states")
    d.json("survey.case_fewer", c, V.count(), "open", "case", [*case, "counts", "ids", "n"],
           [*case, "counts", "ids", "at_stated"], combine="difference",
           note="the stated case's ids missing at the release it states (its ids less those found there)")


def _held_out_check(d: Declare) -> None:
    """IDTrack's dating against the stated releases on the sealed half: the paper's held-out statement about IDTrack's
    dating (the census's sealed validation; its unit is the series, its count the lists)."""
    s, b = ("validation_idtrack_sealed",), ("validation_idtrack_both",)
    d.json("survey.idtrack_check_held", CENSUS_SEALED, V.held(V.percent(1), "95% CI"), "sealed", "accuracy",
           [*s, "lists_held", "share"], [*s, "lists_held", "lo"], [*s, "lists_held", "hi"], [*s, "judged_units"],
           [*s, "lists_held", "k"], [*s, "lists_held", "n"], [*b, "lists_held", "k"], [*b, "lists_held", "n"],
           judged="judged_units", note="of the stated lists of the sealed half, those whose band by IDTrack holds "
           "the stated release (the band: the range of the call `date_list`, from the lowest to the highest release "
           "the list fits; agreement with the deposits' statements, not judged against a truth, of which about one in "
           "five is contradicted by the deposit's own dated lists)")


def _figure1(d: Declare) -> None:
    c = CENSUS
    states = ("front", "statements", "states_release", "all")
    d.json("fig1.census.sampled", c, V.count(), "both", "no_idtrack", *states, "n",
           note="the census's series with a statement read (every series of the universe: the census is not a "
                "sample)")
    d.json("fig1.census.universe", c, V.count(), "both", "no_idtrack", "reach", "universe",
           note="the series of the survey's universe")
    sub = ("age", "to_submission")
    d.json("fig1.census.dated", c, V.count(), "both", "no_idtrack", "dated_series",
           note="series with a list dated by overlap, over every series")
    d.json("fig1.census.age.median", c, V.number(0), "both", "no_idtrack", *sub, "median",
           note="months from the release to the submission, median over series")
    d.json("fig1.census.age.p90", c, V.number(0), "both", "no_idtrack", *sub, "p90",
           note="months from the release to the submission, ninth decile over series")
    d.json("fig1.stated.series", c, V.count(), "both", "no_idtrack", *states, "k",
           note="series that state a release")
    d.json("fig1.stated.share", c, V.percent(0), "both", "no_idtrack", *states, "share",
           note="the share of series that state a release")
    d.json("fig1.stated.assembly", c, V.count(), "both", "no_idtrack", "front", "statements", "assembly_only", "all",
           "k", note="series that state an assembly only")
    d.json("fig1.stated.checked", c, V.count(), "both", "no_idtrack", "validation_overlap", "lists_held", "n",
           note="dated lists whose deposit states a release, scored")
    d.json("fig1.stated.held", c, V.count(), "both", "no_idtrack", "validation_overlap", "lists_held", "k",
           note="of them, the lists whose band by overlap holds the stated release")
    mixed = ("front", "mixed_series", "halves", "all")
    d.json("fig1.a.series.several", c, V.count(), "both", "no_idtrack", *mixed, "n",
           note="series with several dated whole lists")
    d.json("fig1.a.series.same", c, V.count(), "both", "no_idtrack", [*mixed, "n"], [*mixed, "k"],
           combine="difference", note="of them, the series whose lists date to one release (those less the mixed)")
    # the instance's headline: one gene under two names among its largest differences
    d.json("fig1.instance.same", INSTANCE, V.count(), "open", "case", "measures", "log2_ratio",
           "one_gene_two_names", note="of the instance's largest differences in fold, those that are one gene under "
           "two names")
    d.json("fig1.instance.top", INSTANCE_MODULE, V.count(), "none", "design", "TOP",
           note="the instance's largest differences looked at")
    # the lists that data are joined to
    d.table("fig1.joined.lists", TABLE, V.count(), "both", "no_idtrack", column="list_id", reduce="count",
            note="the lists that data are joined to")
    d.table("fig1.joined.dated", TABLE, V.count(), "both", "no_idtrack", column="list_id",
            where={"status": "read", "fit": DATED}, reduce="count", note="of them, the lists read and dated")
    d.table("fig1.joined.oldest", TABLE, V.number(1), "both", "no_idtrack", column="years_from_target",
            where={"status": "read", "fit": DATED}, reduce="max",
            note="years from the oldest list's newest release to the target release")
    d.table("fig1.dating.checked", VALIDATION, V.count(), "both", "no_idtrack", column="n",
            where={"statement": "any"}, note="lists whose makers state a release")
    d.table("fig1.dating.holds", VALIDATION, V.count(), "both", "no_idtrack", column="holds",
            where={"statement": "any"}, note="of them, the lists whose dated range holds the stated release")


def _instance(d: Declare) -> None:
    """The instance, one series whose two samples were made with two references: a case of the open half."""
    first, second = ("lists", "older"), ("lists", "newer")
    for name, side, end, field in (("older_low", first, "oldest", "low"), ("older_high", first, "newest", "high"),
                                   ("newer_low", second, "oldest", "low"), ("newer_high", second, "newest", "high")):
        lst = "older" if name.startswith("older") else "newer"
        for k in (f"survey.instance_{name}", f"fig1.instance.{name.replace('_', '.')}"):
            d.json(k, INSTANCE, V.count(), "open", "case", *side, field,
                   note=f"the {end} release of the {lst} list's range by its gene ids")
    page = CASES["fig1"]
    years = ("page", "years")  # the years of the releases, from the release dates IDTrack ships (`cases`)
    d.json("survey.instance_older_year", page, V.count(), "open", "case", *years, "older",
           note="the year of the newest release the older list's ids date to")
    d.json("survey.instance_newer_year", page, V.count(), "open", "case", *years, "newer",
           note="the year of the newest release the newer list's ids date to")
    d.json("survey.instance_years_apart_word", page, V.word(), "open", "case", *years, "apart",
           note="the years between the newest releases the two lists date to")
    page = CASES["fig1"]
    for key, steps, note in (
            ("survey.instance_rows", ("page", "lists", 0, "rows"), "rows of the older list of the instance"),
            ("survey.instance_name_unmet", ("page", "whole", "by_name", "lost"),
             "rows of the older list that meet no row of the newer by name"),
            ("survey.instance_name_met", ("page", "whole", "by_name", "right"),
             "rows of the older list that meet their own gene's row by name"),
            ("survey.instance_name_another", ("page", "whole", "by_name", "another_row_of_the_older_list"),
             "rows of the older list whose name meets another gene's row"),
            ("survey.instance_id_met", ("page", "whole", "shared_ids"), "gene ids that both lists hold"),
            ("survey.instance_id_unmet", ("page", "whole", "older_without_partner"),
             "rows of the older list whose gene id the newer list does not hold")):
        d.json(key, page, V.count(), "open", "case", *steps, note=note)


def _figure1_cases(d: Declare) -> None:
    """The numbers printed inside Figure 1's overview, from its stored cases (`paper.cases`)."""
    page = CASES["fig1"]

    def case(key: str, note: str, *keys) -> None:
        d.json(f"fig1.a.{key}", page, V.count(), "open", "case", *keys, note=note)

    whole = ("page", "whole")
    case("older.rows", "rows of the older list of the instance", "page", "lists", 0, "rows")
    case("newer.rows", "rows of the newer list of the instance", "page", "lists", 1, "rows")
    case("window.first", "the first line of the older list drawn", "page", "window", "first_line")
    case("window.last", "the last line of the older list drawn", "page", "window", "last_line")
    case("window.rows", "the rows of the older list drawn", "page", "window", "rows")
    case("window.by_name", "of them, the rows that meet their gene's row by name", "page", "window", "by_name_right")
    case("window.by_id", "of them, the rows that meet their gene's row by gene id", "page", "window", "by_id_right")
    case("whole.by_name", "rows of the older list that meet their gene's row by name", *whole, "by_name", "right")
    case("whole.by_name.lost", "rows of the older list whose name the newer list does not hold", *whole, "by_name",
         "lost")
    case("whole.by_name.another", "rows of the older list whose name meets another gene's row", *whole, "by_name",
         "another_row_of_the_older_list")
    case("whole.by_id", "gene ids that both lists hold", *whole, "shared_ids")
    case("whole.no_partner", "rows of the older list whose gene id the newer list does not hold", *whole,
         "older_without_partner")
    case("whole.two_names", "gene ids that the two lists write under two names", *whole, "shared_ids_two_names")
    case("whole.two_genes", "names that the two lists write on two gene ids", *whole, "names_on_two_ids")
    case("read.rows", "rows of the older list whose gene id is of the open half: the rows IDTrack's reading is counted "
         "on", *whole, "read_half", "rows")
    read = (*whole, "without_partner_read")
    case("read.gene", "of the rows of the open half without a partner by gene id, those IDTrack reads to a gene of "
         "the release asked", *read, "to_a_gene")
    case("read.record", "of them, on Ensembl's record alone", *read, "record")
    case("read.inferred", "of them, on an inferred link", *read, "inferred")
    case("read.none", "rows of the open half without a partner by gene id that have no gene at the release asked",
         *read, "none")
    join = (*whole, "without_partner_asked_at_the_newer_release")
    case("join.meet", "rows of the open half without a partner by gene id that meet a row of the newer list when "
         "read at their list's release", *join, "meet")
    judged = (*whole, "read_and_asked_at_the_newer_release")
    case("join.own", "rows of the open half read at their list's release that arrive on their own gene id in the "
         "newer list", *judged, "on_the_own_id")
    case("join.another", "rows of the open half read at their list's release that arrive on another row of the newer "
         "list", *judged, "on_another_row")
    case("join.not_judged", "rows of the open half that meet a row of the newer list and are not judged: the newer "
         "list does not hold their gene id", *judged, "not_judged_meet")
    case("kind.inferred", "rows of the older list of the open half read on an inferred link", *whole, "read_by_id",
         "inferred")
    case("kind.another_id", "rows of the older list of the open half that the record carries to another gene id",
         *whole, "read_by_id", "another_id")
    case("kind.none", "rows of the older list of the open half with no gene at the release asked", *whole,
         "read_by_id", "none")
    d.json("fig1.a.crossing.kind", page, V.count(), "both", "no_idtrack", "crossings", 0, "identifiers_of_its_kind",
           note="UniProt accessions attached at some release and in no table of the last release")
    case("crossing.releases", "releases at which the accession drawn was attached", "crossings", 0, "n_releases")


def _vocabularies(d: Declare) -> None:
    dated = {"status": "read", "fit": DATED}
    d.table("vocabularies.lists", TABLE, V.count(), "both", "no_idtrack", column="list_id", reduce="count",
            note="the lists in use (rows of the roster)")
    d.table("vocabularies.lists_dated", TABLE, V.count(), "both", "no_idtrack", column="list_id", where=dated,
            reduce="count", note="lists obtained and dated: read, with a range of releases")
    d.table("vocabularies.lists_aged", TABLE, V.count(), "both", "no_idtrack", column="list_id", where=dated,
            reduce="count", note="the dated lists that the count of lists six or more years old is of")
    d.table("vocabularies.six_years_or_more", TABLE, V.count(), "both", "no_idtrack", column="list_id",
            where={**dated, "years_from_target": {"at_least": 6}}, reduce="count",
            note="dated lists whose newest release is six or more years before the target release")
    d.table("vocabularies.oldest_years", TABLE, V.number(1), "both", "no_idtrack", column="years_from_target",
            where=dated, reduce="max", note="years from the oldest list's newest release to the target release")
    d.word("vocabularies.span_years_word", TABLE, "both", "no_idtrack", column="years_from_target", where=dated,
           reduce="max", note="the years the lists span, rounded, as a word")
    d.table("vocabularies.dating_checked", VALIDATION, V.count(), "both", "no_idtrack", column="n",
            where={"statement": "any"}, note="lists that publish their release")
    d.table("vocabularies.dating_narrow", VALIDATION, V.count(), "both", "no_idtrack", column="dated_and_holds",
            where={"statement": "any"}, note="of them, lists whose range holds it and is at most three releases wide")
    gf = {"list_id": "gf_v1", "kind": "gene_id", "basis": "all"}
    d.table("vocabularies.mixed_ids", OVERLAP, V.count(), "both", "no_idtrack", column="n", where=gf,
            note="the gene-id tokens of Geneformer's first vocabulary")
    d.table("vocabularies.mixed_best_share", OVERLAP, V.percent(1), "both", "no_idtrack", column="best_share",
            where=gf, note="the largest share of those ids present at one release")
    d.table("vocabularies.mixed_union_share", OVERLAP, V.percent(2), "both", "no_idtrack", column="union2", where=gf,
            divide_by="n", note="the share held by the best union of two releases")
    walk = {"reference": "walk", "half": "both", "vocab": SYMBOL_KEYED}
    for key, column, dataset, note in (
            ("vocabularies.counts_missed_old", "dropped_counts_share", DATASET_2016,
             "the counts of the 2016 dataset that a symbol-keyed vocabulary does not receive, over the four"),
            ("vocabularies.counts_missed_later", "dropped_counts_share", DATASETS_LATER,
             "the same for the datasets of 2018 and 2021"),
            ("vocabularies.counts_back_old", "restorable_counts_share", DATASET_2016,
             "the counts of the 2016 dataset that the record walked puts back, over the four"),
            ("vocabularies.counts_back_later", "restorable_counts_share", DATASETS_LATER,
             "the same for the datasets of 2018 and 2021")):
        d.table(key, INPUTS, V.span(V.percent(1)), "both", "no_idtrack", column=column,
                where={**walk, "dataset": dataset}, reduce="range", note=note)


def declare(d: Declare) -> None:
    """Declare this part's numbers."""
    _census(d)
    _held_out_check(d)
    _figure1(d)
    _instance(d)
    _figure1_cases(d)
    _vocabularies(d)
