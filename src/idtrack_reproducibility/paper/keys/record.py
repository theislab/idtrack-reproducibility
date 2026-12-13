"""The paper's numbers: Ensembl's record judged by sequence, the record rebuilt, the tools that read it, the portal, the
committees' records and the connected identifiers, and the organisms on which nothing was developed (`keys`)."""
from __future__ import annotations

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.sequence.pipeline import ORGANISMS as SEQUENCE_ORGANISMS
from idtrack_reproducibility.paper import design
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.numbers import Declare, published, sealed
from idtrack_reproducibility.target import TARGET

DEVELOPED = {"human": "homo_sapiens", "mouse": "mus_musculus", "pig": "sus_scrofa", "rhesus": "macaca_mulatta",
             "cynomolgus": "macaca_fascicularis"}
"""The organisms on which development read (`config.ORGANISMS`), by the words the keys use."""
HELD_OUT = tuple(o for o in SEQUENCE_ORGANISMS if o not in CFG.ORGANISMS)
"""The organisms of the sequence experiment on which nothing was developed: every unit of theirs is held out."""
PRIMARY_HELD_OUT = tuple(o for o in HELD_OUT if o != "danio_rerio")
"""The held-out organisms that count toward the statement across organisms; zebrafish, judged before the freeze, is a
row of its own and never counted among them."""
NO_CALIBRATION = ("microcebus_murinus",)
"""The held-out organisms whose record holds, on the primary assembly, no identifier whose sequence names one gene and
no judged link: the calibration of the record (`item4_a_calibration.tsv`) has no row of theirs, so their agreement is
not defined and not stated. `paper check` names an organism of it whose row the calibration holds, and a held-out
organism outside it whose row it lacks (`calibration_problems`)."""
ORGANISM_BAR = 0.85
"""The bar by which an organism on which nothing was developed holds (the lower bound of its primary share at least
this) or fails (the upper bound below it), declared before any table of theirs was fetched."""
ORGANISM_JUDGED = 30
"""The judged lineages an organism needs for a conclusion on its primary share."""
GATE_PASSED = "passed"
"""The gate status (`item4_c_precision`'s column `gate`) of an organism whose counts and controls pass every gate (0: enough
retired ids without a recorded successor; 1: the instrument's sensitivity and specificity on its controls); another
status names the gate that failed."""

SUMMARY = "products/full/summary_{label}/"
"""The sequence experiment's summary folder."""
LOW_UNITS = {"human": "; it rests on 38 ids of 25 lineages", "mouse": "; it rests on 9 ids of 6 lineages"}
"""What the pooled rows below 0.9 of the calibration (`item4_a_calibration.tsv`) rest on, where it is under 30 lineages,
for their notes."""
ORGANISM_NOTES = {
    ("oryctolagus_cuniculus", "recorded_agreement"): "; 269 ids of 103 lineages, all within the assembly OryCun2.0: no "
                                                     "id across the change of assembly is judged",
    ("oryctolagus_cuniculus", "gate1_sensitivity"): "; 0 at one step, release 56 to 57, whose gene models lie on "
                                                    "scaffold names that the genome aligned to does not carry"}
"""What an organism's calibration or controls rest on, where a note needs it (read from `item4_a_calibration.tsv` and
`item4_controls.tsv`, and the release's annotation file)."""


def calibration_problems(repository, data=None) -> list[str]:
    """Where `NO_CALIBRATION` no longer says what the calibration of the record holds (`paper check`): an organism of
    it with a row of every scope and score (`all`, `all`) in `item4_a_calibration.tsv`, or a held-out organism outside
    it without one. Nothing while the table is awaited."""
    from idtrack_reproducibility.paper import sources
    try:
        rows = sources.table(published("sequence", SUMMARY + "item4_a_calibration.tsv"), repository, data,
                             scope="all", decile="all")
    except sources.Awaited:
        return []
    held = {r["organism"] for r in rows}
    return [f"{org}: in record.NO_CALIBRATION, and the calibration of the record has its row" for org in HELD_OUT
            if org in NO_CALIBRATION and org in held] + \
        [f"{org}: not in record.NO_CALIBRATION, and the calibration of the record has no row of it" for org in HELD_OUT
         if org not in NO_CALIBRATION and org not in held]


def _sequence(d: Declare) -> None:
    calibration = published("sequence", SUMMARY + "item4_a_calibration.tsv")
    counts = published("sequence", SUMMARY + "item4_counts.tsv")
    ends = published("sequence", SUMMARY + "item4_c_record_ends.tsv")
    tiers = published("sequence", SUMMARY + "item4_b_tiers.tsv")
    cases = published("sequence", SUMMARY + "item4_cases.tsv")
    ends_s = sealed("sequence", SUMMARY + "item4_c_record_ends_sealed.tsv")
    precision_s = sealed("sequence", SUMMARY + "item4_c_precision_sealed.tsv")
    chain_s = sealed("sequence", SUMMARY + "item4_c_chain_sealed.tsv")
    five = list(DEVELOPED.values())
    both_all = {"scope": "all", "fold": "both"}

    # Ensembl's mapping score against the sequence (no answer of IDTrack): ids across a change of assembly
    for word, org in DEVELOPED.items():
        d.table(f"sequence.high_right_{word}", calibration, V.percent(0), "both", "no_idtrack", column="include_exact",
                where={"organism": org, "scope": "across", "decile": "0.9"},
                note=f"{word} ids across a change whose recorded link scored 0.9 or more: the share whose links "
                     "include the gene that holds the old sequence")
        d.table(f"sequence.low_right_{word}", calibration, V.percent(0), "both", "no_idtrack", column="include_exact",
                where={"organism": org, "scope": "across", "decile": "below_0.9"},
                note=f"the same for {word} links scored below 0.9 (the pooled row of the tenths below 0.9"
                     f"{LOW_UNITS.get(word, '')})")
        d.table(f"sequence.contains_across_{word}_share", calibration, V.percent(1), "both", "no_idtrack",
                column="include_exact", where={"organism": org, "scope": "across", "decile": "all"},
                note=f"{word} retired ids across a change with a recorded successor: the share whose successors "
                     "include the gene that holds the old sequence")
        d.table(f"sequence.only_across_{word}_share", calibration, V.percent(1), "both", "no_idtrack",
                column="every_right", where={"organism": org, "scope": "across", "decile": "all"},
                note=f"the same ids whose every successor is right by sequence (a part of the sequence counts as "
                     f"right), {word}")
        d.table(f"sequence.ends_one_gene_{word}_share", ends, V.percent(1), "both", "no_idtrack", column="one_gene",
                where={"organism": org} | both_all,
                note=f"{word} retired ids with no recorded successor in either tier whose sequence names exactly one "
                     "gene")
    for n, word in enumerate(("first", "second", "third")):
        org = list(DEVELOPED.values())[n]
        d.table(f"sequence.contains_within_{word}_share", calibration, V.percent(1), "both", "no_idtrack",
                column="include_exact", where={"organism": org, "scope": "within", "decile": "all"},
                note=f"retired ids within one assembly whose successors include the gene of the old sequence, {org}")
    human = {"organism": "homo_sapiens"} | both_all
    d.table("sequence.ends_one_gene_human_ids", counts, V.count(), "both", "no_idtrack", column="record_none_one_gene",
            where=human, note="human retired ids with no recorded successor whose sequence names exactly one gene")
    d.table("sequence.record_names_gene_tier_human_share", counts, V.percent(1), "both", "no_idtrack",
            column="record_gene", divide_by="retired_primary", where=human,
            note="retired human ids on the primary assembly for which the gene-level record names a successor")
    d.table("sequence.record_names_gene_tier_human_ids", counts, V.count(), "both", "no_idtrack",
            column="record_gene", where=human, note="the count behind that share")
    d.table("sequence.record_names_human_retired", counts, V.count(), "both", "no_idtrack", column="retired_primary",
            where=human, note="retired human ids on the primary assembly")
    d.table("sequence.record_names_gene_tier_range_share", counts, V.span(V.percent(0)), "both", "no_idtrack",
            column=["record_gene", "retired_primary"], combine="ratio", reduce="range", per_row=True,
            where={"organism": five} | both_all,
            note="the share for which the gene-level record names a successor, lowest to highest over the five "
                 "development organisms (a ratio per row, then the range)")
    d.table("sequence.record_names_in_ten_word", counts, V.span(V.word("complement", 10)), "both", "no_idtrack",
            column=["record_none", "retired_primary"], combine="ratio", reduce="range", per_row=True,
            where={"organism": five} | both_all,
            note="retired ids in ten for which a tier names a successor, lowest to highest over the five, in words "
                 "(rounded outward: 11.5 to 31.2 % prints 'one to four')")
    d.table("sequence.ends_in_ten_word", counts, V.span(V.word("", 10)), "both", "no_idtrack",
            column=["record_none", "retired_primary"], combine="ratio", reduce="range", per_row=True,
            where={"organism": five} | both_all,
            note="retired ids in ten for which neither tier names a successor, lowest to highest over the five, in "
                 "words (rounded outward: 68.8 to 88.5 % prints 'six to nine')")
    for word in ("human", "mouse"):
        d.table(f"sequence.ends_{word}_share", counts, V.percent(1), "both", "no_idtrack", column="record_none",
                divide_by="retired_primary", where={"organism": DEVELOPED[word]} | both_all,
                note=f"retired {word} ids on the primary assembly for which neither tier names a successor")
    for scope in ("within", "across"):
        d.table(f"sequence.tier2_names_human_{scope}_share", tiers, V.percent(0), "both", "no_idtrack",
                column="second_tier_adds", where={"organism": "homo_sapiens", "scope": scope},
                note=f"human retired ids the gene tier leaves without a successor that the second tier gives one, "
                     f"{scope} an assembly")
    d.table("sequence.tier2_names_range_share", tiers, V.span(V.percent(0)), "both", "no_idtrack",
            column="second_tier_adds", reduce="range", where={"organism": five, "scope": "across"},
            note="the same across a change of assembly, lowest to highest over the five development organisms")
    d.table("sequence.tier2_right_range_share", tiers, V.span(V.percent(0)), "both", "no_idtrack",
            column="second_tier_exact", reduce="range", where={"organism": five, "scope": "across"},
            note="of the retired ids the gene tier leaves without a successor and the second tier of Ensembl's "
                 "record gives one, across a change of assembly: the share whose successor is the gene that holds the "
                 "old sequence, of every such id the instrument judges (every verdict but an equal copy of a "
                 "multi-copy gene; a successor that holds part of the old sequence or touches it, and an old sequence "
                 "that lies in another gene or in no gene of the target, count as not right: in human 1,204 judged, "
                 "283 of them in no gene), lowest to highest over the five (a plain reading of the record, not "
                 "IDTrack's answers)")
    d.table("sequence.organisms_word", counts, V.word(), "both", "no_idtrack", column="organism", reduce="distinct",
            where=both_all, note="the organisms judged by sequence, in words")

    # where the record ends: IDTrack's inferred links on the sealed half, per organism (each with its interval)
    for word, org in DEVELOPED.items():
        cell = {"organism": org, "scope": "all", "fold": "sealed"}
        d.held(f"sequence.inferred_answers_{word}_share", ends_s, "sealed", "accuracy", where=cell,
               estimate="idtrack_reaches", low="idtrack_reaches_lower", high="idtrack_reaches_upper",
               judged="idtrack_reaches_units", k="idtrack_reaches_k", n="idtrack_reaches_of",
               note=f"{word} ids where the record ends and the sequence names one gene: the share IDTrack answers "
                    "with exactly that gene")
        d.held(f"sequence.inferred_another_gene_{word}_share", ends_s, "sealed", "accuracy", where=cell,
               estimate="idtrack_other_gene", low="idtrack_other_gene_lower", high="idtrack_other_gene_upper",
               judged="idtrack_other_gene_units", k="idtrack_other_gene_k", n="idtrack_other_gene_of",
               note=f"the same {word} ids: the share IDTrack answers with another gene")
        d.held(f"sequence.inferred_right_{word}_share", precision_s, "sealed", "accuracy", where=cell,
               estimate="idtrack_exact_share", low="idtrack_exact_lower", high="idtrack_exact_upper",
               judged="idtrack_answers_inferred_units", k="idtrack_exact", n="idtrack_answers_inferred",
               note=f"of IDTrack's inferred answers where the sequence names one gene, the share that is exactly "
                    f"that gene, {word}")
        d.held(f"sequence.inferred_no_gene_{word}_share", precision_s, "sealed", "accuracy", where=cell,
               estimate="idtrack_silent_share", low="idtrack_silent_lower", high="idtrack_silent_upper",
               judged="idtrack_silent_units", k="idtrack_silent", n="idtrack_silent_of",
               note=f"of the ids whose sequence lies in no gene, the share IDTrack leaves unanswered, {word}")
    for word in ("human", "mouse"):
        org = DEVELOPED[word]
        cell = {"organism": org, "fold": "sealed"}
        d.held(f"sequence.place_right_{word}_share", chain_s, "sealed", "comparator", where=cell,
               estimate="place_reaches_share", low="place_reaches_lower", high="place_reaches_upper",
               judged="one_gene_units", k="place_reaches", n="one_gene", paired=(f"sequence.place_idtrack_{word}_share",),
               note=f"chained {word} ids where the record ends: the share the gene at the old gene's place is the "
                    "gene of the old sequence")
        d.held(f"sequence.place_idtrack_{word}_share", chain_s, "sealed", "accuracy", where=cell,
               estimate="idtrack_reaches_share", low="idtrack_reaches_lower", high="idtrack_reaches_upper",
               judged="one_gene_units", k="idtrack_reaches", n="one_gene", paired=(f"sequence.place_right_{word}_share",),
               note=f"the same {word} ids: the share IDTrack answers with exactly that gene")
    d.held("sequence.stricter_row", precision_s, "sealed", "accuracy",
           where={"organism": "homo_sapiens", "scope": "all", "fold": "sealed_strict"},
           estimate="idtrack_exact_share", low="idtrack_exact_lower", high="idtrack_exact_upper",
           judged="idtrack_answers_inferred_units", k="idtrack_exact", n="idtrack_answers_inferred",
           note="the stricter row of the human primary share: sealed lineages judged open in no truth development "
                "read (it does not leave out a lineage for being named in the development set of questions)")

    # the named cases (open half by their rule: human, the open half's ids)
    for key, case in (("inferred", "A_second_tier_only"), ("silent", "B_record_ends_place_agrees")):
        d.table(f"sequence.case_{key}_last_release", cases, V.count(), "open", "case", column="last_release",
                where={"organism": "homo_sapiens", "case": case, "rank": "1"},
                note=f"the release at which the case of class {case} was last listed")


def _organisms(d: Declare) -> None:
    """The organisms on which nothing was developed (every unit held out: the row of both draws)."""
    precision_s = sealed("sequence", SUMMARY + "item4_c_precision_sealed.tsv")
    ends_s = sealed("sequence", SUMMARY + "item4_c_record_ends_sealed.tsv")
    calibration = published("sequence", SUMMARY + "item4_a_calibration.tsv")
    controls = published("sequence", SUMMARY + "item4_controls.tsv")
    gate0 = published("sequence", SUMMARY + "item4_gate0.tsv")
    for org in HELD_OUT:
        cell = {"organism": org, "scope": "all", "fold": "both"}
        for name, k, what in (("primary_share", "idtrack_exact", "exactly that gene (the primary number)"),
                              ("another_gene_share", "idtrack_other_gene", "another gene"),
                              ("part_share", "idtrack_part", "a gene that holds part of the old sequence")):
            d.held(f"organisms.{org}.{name}", precision_s, "both", "organisms", where=cell,
                   estimate=f"{k}_share", low=f"{k}_lower", high=f"{k}_upper",
                   judged="idtrack_answers_inferred_units", k=k, n="idtrack_answers_inferred",
                   note=f"{org}: of IDTrack's inferred answers where the record ends and the sequence names one gene, "
                        f"the share on {what}")
        d.held(f"organisms.{org}.reach", ends_s, "both", "organisms", where=cell, estimate="idtrack_reaches",
               low="idtrack_reaches_lower", high="idtrack_reaches_upper", judged="idtrack_reaches_units",
               k="idtrack_reaches_k", n="idtrack_reaches_of",
               note=f"{org}: where the record ends and the sequence names one gene, the share IDTrack answers with "
                    "exactly it")
        if org not in NO_CALIBRATION:
            d.table(f"organisms.{org}.recorded_agreement", calibration, V.percent(1), "both", "no_idtrack",
                    column="include_exact", where={"organism": org, "scope": "all", "decile": "all"},
                    note=f"{org}: recorded links whose successors include the gene of the old sequence (agreement"
                         + ORGANISM_NOTES.get((org, "recorded_agreement"), "") + ")")
        d.table(f"organisms.{org}.gate0", gate0, V.count(), "both", "no_idtrack", column="retired_no_successor",
                where={"organism": org}, note=f"{org}: retired ids on the primary assembly with no recorded successor "
                                              "(gate 0: at least 540)")
        d.table(f"organisms.{org}.gate1_sensitivity", controls, V.percent(1), "both", "no_idtrack",
                column="sens_same", reduce="min", where={"organism": org},
                note=f"{org}: the instrument's sensitivity on the control's own gene, lowest over its controls (gate 1: "
                     "at least 0.85" + ORGANISM_NOTES.get((org, "gate1_sensitivity"), "") + ")")
        d.table(f"organisms.{org}.gate1_specificity", controls, V.number(3), "both", "no_idtrack",
                column="hard_spec_right", reduce="min", where={"organism": org},
                note=f"{org}: the instrument's specificity against the hard negatives, lowest over its controls "
                     "(gate 1: at least 0.98)")
    six = {"organism": list(PRIMARY_HELD_OUT), "scope": "all", "fold": "both", "gate": GATE_PASSED,
           "idtrack_answers_inferred_units": {"at_least": ORGANISM_JUDGED}}
    for key, extra, what in (
            ("judged", {}, "judged (past every gate, at least 30 judged lineages)"),
            ("hold", {"idtrack_exact_lower": {"at_least": ORGANISM_BAR}}, "that hold: lower bound at least the bar"),
            ("fail", {"idtrack_exact_upper": {"below": ORGANISM_BAR}}, "that fail: upper bound below the bar"),
            ("between", {"idtrack_exact_lower": {"below": ORGANISM_BAR},
                         "idtrack_exact_upper": {"at_least": ORGANISM_BAR}}, "between the two")):
        d.table(f"organisms.{key}", precision_s, V.word(), "both", "organisms", column="organism", reduce="count",
                where=six | extra, note=f"the six organisms on which no accuracy was ever computed, {what}")


def _rebuild(d: Declare) -> None:
    outcomes = published("rebuild", "products/homo_sapiens/scores/outcomes.tsv")
    steps = published("rebuild", "products/homo_sapiens/scores/by_step.tsv")
    tier = {"stratum": "primary_within", "rule": "record_tier2", "fold": "both"}
    d.table("rebuild.tier2_human_share", outcomes, V.percent(0), "both", "no_idtrack", column="proposes", where=tier,
            note="human ids without a gene-tier successor that the second tier gives one")
    d.table("rebuild.tier2_agree_share", outcomes, V.percent(1), "both", "no_idtrack", column="recorded_found",
            where=tier, note="human ids for which the second tier names a successor of the first")
    last = {"new_release": [str(r) for r in range(TARGET - 9, TARGET + 1)], "fold": "both"}
    d.table("rebuild.rebuilt_found", steps, V.count(), "both", "no_idtrack", column="primary_ids_found",
            reduce="sum", where=last,
            note="recorded successions of the last ten human steps found again from two gene sets")
    d.table("rebuild.rebuilt_recorded", steps, V.count(), "both", "no_idtrack", column="primary_ids_with_tier1",
            reduce="sum", where=last, note="recorded successions of the last ten human steps")


def _tools(d: Declare) -> None:
    followed_s = sealed("tools", "tables/followed_sealed.tsv")
    paired_s = sealed("tools", "tables/paired_sealed.tsv")
    # the lines that need history (`classes.block`): of the tools' lines (tasks a and b), the old ids (`classes.KINDS`,
    # `old_id`)
    old = {"organism": "homo_sapiens", "subset": "a1+astar", "block": "history", "half": "sealed"}
    idtrack = "idtrack_{label}_recorded"
    # every share over every kept line, a line without a determined answer counted not right (`rate_und_wrong`), so
    # that the shares and their paired differences (`paired`: the same denominator) are stated on one footing
    share = dict(estimate="rate_und_wrong", low="boot_low_und_wrong", high="boot_high_und_wrong", judged="judged_units")
    others = (("service_followed_share", "rest_followed", "Ensembl's service followed to its end"),
              ("service_once_share", "rest_one", "Ensembl's service asked once"),
              ("merged_share", "geneslator", "a table of past releases merged into one, read from the tool's "
                                             "published data (the tool was not run)"),
              ("walk_share", "walk", "a plain walk of the recorded events to the target release"),
              ("converter_all_share", "converter_all", "the documented reading of Ensembl's ID History Converter, "
                                                       "every current id of its tree, computed from Ensembl's record "
                                                       "(the web tool was not run)"),
              ("converter_best_share", "converter_best", "the documented reading of Ensembl's ID History Converter, "
                                                         "its best-scored branch, computed from Ensembl's record (the "
                                                         "web tool was not run)"))
    d.held("tools.idtrack_recorded_share", followed_s, "sealed", "accuracy", where=old | {"route": idtrack}, **share,
           paired=tuple(f"tools.{key}" for key, _, _ in others),
           note="old human gene ids read right by IDTrack's recorded links (of every kept line)")
    for key, route, words in others:
        d.held(f"tools.{key}", followed_s, "sealed", "comparator", where=old | {"route": route}, **share,
               paired=("tools.idtrack_recorded_share",),
               note=f"old human gene ids read right by {words} (of every kept line)")
    for key, route, words in (("walk_margin", "walk", "the plain walk"),
                              ("converter_all_margin", "converter_all",
                               "the converter's documented reading, every current id, computed from the record (the "
                               "web tool was not run)"),
                              ("converter_best_margin", "converter_best",
                               "the converter's documented reading, its best-scored branch, computed from the record "
                               "(the web tool was not run)")):
        d.held(f"tools.{key}", paired_s, "sealed", "accuracy", where=old | {"route": route, "reference": idtrack},
               estimate="right_minus_ref", low="right_low", high="right_high", judged="lineages", turned=True,
               paired=("tools.idtrack_recorded_share", f"tools.{route}_share" if route == "walk" else
                       f"tools.{key.replace('_margin', '_share')}"),
               note=f"IDTrack's recorded links less {words}, paired on the same lines, with a bootstrap over lineages "
                    "(the table's difference, the route less IDTrack, turned)")
    # another gene (`wrong_other`): an answer that is not empty, not a part of the truth's genes and not every one of
    # them with others (`tools.score.wrong_kind`)
    other_gene = "a gene the truth does not name, without every gene of the truth"
    d.table("tools.idtrack_recorded_another_gene", followed_s, V.count(), "sealed", "accuracy", column="wrong_other",
            where=old | {"route": idtrack}, judged="judged_units",
            paired=("tools.service_followed_another_gene", "tools.merged_another_gene"),
            note=f"old human gene ids IDTrack's recorded links read as another gene ({other_gene})")
    for key, route, column, words in (
            ("service_followed_another_gene", "rest_followed", "wrong_other", "read as another gene by the service "
                                                                              f"followed ({other_gene})"),
            ("merged_another_gene", "geneslator", "wrong_other", "read as another gene by the table of past "
                                                                 f"releases merged into one ({other_gene}; read from "
                                                                 "the tool's published data, the tool was not run)"),
            ("service_once_short", "rest_one", "wrong_incomplete", "that the service asked once answers with a part "
                                                                   "of the truth's genes and no other gene (a wrong "
                                                                   "answer that is incomplete; not the lines on which "
                                                                   "one request stops short of the record's end)")):
        d.table(f"tools.{key}", followed_s, V.count(), "sealed", "comparator", column=column,
                where=old | {"route": route}, judged="judged_units", paired=("tools.idtrack_recorded_another_gene",),
                note=f"old human gene ids {words}")
    # IDTrack's listing of every gene a statement names (`result.targets("all")`), judged by the same exact test under
    # a route of its own, beside its answer (`result.targets("best")`, the route the primary keys read)
    listing = "idtrack_{label}_recorded_listing"
    d.held("tools.idtrack_recorded_share_listing", followed_s, "sealed", "accuracy", where=old | {"route": listing},
           **share, paired=("tools.idtrack_recorded_share",),
           note="old human gene ids read right by IDTrack's recorded links when its listing of every gene a "
                "statement names is judged in place of its answer (of every kept line)")
    d.table("tools.idtrack_recorded_another_gene_listing", followed_s, V.count(), "sealed", "accuracy",
            column="wrong_other", where=old | {"route": listing}, judged="judged_units",
            paired=("tools.idtrack_recorded_another_gene",),
            note=f"old human gene ids that IDTrack's listing on recorded links reads as another gene ({other_gene})")
    # the lenient test (a non-empty part of the truth's genes is right): the table gives its rate without an
    # interval, and a rate of the sealed half is printed with its interval (the small rule), so the count of the
    # lines right by it is stated, of the same kept lines as the primary shares (`tools.old_ids`)
    for key, route, kind, words in (("idtrack_recorded_right_lenient", idtrack, "accuracy", "IDTrack's recorded links"),
                                    ("service_followed_right_lenient", "rest_followed", "comparator",
                                     "Ensembl's service followed to its end")):
        d.table(f"tools.{key}", followed_s, V.count(), "sealed", kind, column="right_lenient",
                where=old | {"route": route}, judged="judged_units",
                paired=(f"tools.{key.replace('_right_lenient', '_share')}", "tools.old_ids"),
                note=f"old human gene ids that {words} read right by the lenient test (a part of the truth's genes "
                     "is right), of the kept lines")
    # more genes than the truth: every gene of the truth and others (`wrong_more`)
    for key, route, kind, words in (("idtrack_recorded_more_genes", idtrack, "accuracy", "IDTrack's recorded links"),
                                    ("idtrack_recorded_more_genes_listing", listing, "accuracy",
                                     "IDTrack's listing on recorded links"),
                                    ("service_followed_more_genes", "rest_followed", "comparator",
                                     "Ensembl's service followed to its end")):
        d.table(f"tools.{key}", followed_s, V.count(), "sealed", kind, column="wrong_more",
                where=old | {"route": route}, judged="judged_units",
                paired=tuple(f"tools.{k}" for k in ("idtrack_recorded_more_genes", "service_followed_more_genes")
                             if k != key),
                note=f"old human gene ids that {words} read as every gene of the truth and others")
    d.table("tools.old_ids", followed_s, V.count(), "sealed", "comparator", column="lines",
            where=old | {"route": "rest_followed"}, judged="judged_units", paired=("tools.idtrack_recorded_share",),
            note="the old human gene ids asked (the lines kept, the same for every route)")
    d.held("table1.retired_ids.margin", paired_s, "sealed", "accuracy",
           where=old | {"route": "rest_followed", "reference": idtrack}, estimate="right_minus_ref",
           low="right_low", high="right_high", judged="lineages", turned=True,
           paired=("tools.idtrack_recorded_share", "tools.service_followed_share"),
           note="IDTrack's recorded links less the service followed, paired on the same lines (the table's "
                "difference, the service less IDTrack, turned)")
    # three readings of one record (the service followed to its end, the converter's tree, the plain walk), on the old
    # ids of the followed table's panel (block `history`): how often each gives the walk's gene set (no answer of
    # IDTrack, both halves)
    readings = published("tools", "tables/readings.tsv")
    history = {"organism": "homo_sapiens", "subset": "a1+astar", "block": "history"}
    d.table("fig4.readings.lines", readings, V.count(), "both", "no_idtrack", column="lines", where=history,
            note="the old human gene ids that the three readings of the record read")
    d.table("fig4.readings.service", readings, V.percent(1), "both", "no_idtrack", column="followed_eq_walk",
            divide_by="lines", where=history,
            note="of them, the share on which Ensembl's service followed to its end gives the gene set of the record "
                 "walked (human; the agreement of two readings of one record, Ensembl's, not an accuracy)")


def _portal(d: Declare) -> None:
    classes = published("portal", "derived/classes.tsv")
    policies = published("portal", "scored_{label}/policies.tsv")
    policies_s = sealed("portal", "scored_{label}/policies_sealed.tsv")
    cases = published("portal", "scored_{label}/named_cases.tsv")
    migration = {"migration": "schema_7_0", "organism": "homo_sapiens", "region": "primary"}
    d.table("portal.removed", classes, V.count(), "both", "no_idtrack", column="of",
            where=migration | {"half": "both", "record_class": "merged_into_present"},
            note="human gene ids the portal's change of release removed")
    d.table("portal.merged", classes, V.count(), "both", "no_idtrack", column="ids",
            where=migration | {"half": "both", "record_class": "merged_into_present"},
            note="of them, merged by the record into a gene still present")
    held = migration | {"half": "sealed"}
    ours = ("portal.idtrack_restored", "portal.idtrack_another_gene")
    d.table("portal.idtrack_restored", policies_s, V.count(), "sealed", "accuracy", column="right_by_place",
            where=held | {"policy": "idtrack_inferred"}, judged="judged_units",
            paired=("portal.walk_restored", "portal.rule_restored", "portal.judged"),
            note="removed ids IDTrack restores to the right gene, judged by place")
    d.table("portal.idtrack_another_gene", policies_s, V.count(), "sealed", "accuracy",
            column=["other_gene_at_place", "elsewhere"], combine="sum", where=held | {"policy": "idtrack_inferred"},
            judged="judged_units", paired=("portal.walk_another_gene",),
            note="removed ids IDTrack restores to another gene (at the place or elsewhere)")
    d.table("portal.walk_restored", policies, V.count(), "sealed", "comparator", column="right_by_place",
            where=held | {"policy": "sum_recorded_tiers"}, judged="judged_units", paired=ours,
            note="removed ids the record walked restores to the right gene")
    d.table("portal.walk_another_gene", policies, V.count(), "sealed", "comparator",
            column=["other_gene_at_place", "elsewhere"], combine="sum", where=held | {"policy": "sum_recorded_tiers"},
            judged="judged_units", paired=ours, note="removed ids the record walked restores to another gene")
    d.table("portal.rule_restored", policies, V.count(), "sealed", "comparator", column="right_by_place",
            where=held | {"policy": "portal"}, judged="judged_units", paired=ours,
            note="removed ids the portal's own rule restores to the right gene")
    d.table("portal.judged", policies, V.count(), "sealed", "comparator", column="ids",
            where=held | {"policy": "sum_recorded_tiers"}, judged="judged_units", paired=ours,
            note="the removed ids judged by place (the same for every policy)")
    # the paired table holds the primary assembly alone (`portal.score.paired`): it has no column of the region
    paired_s = sealed("portal", "scored_{label}/paired_sealed.tsv")
    on_primary = {k: v for k, v in held.items() if k != "region"}
    for key, other, comparator, words in (("idtrack_minus_rule", "portal", "portal.rule_restored", "the portal's rule"),
                                          ("idtrack_minus_walk", "sum_recorded_tiers", "portal.walk_restored",
                                           "the record walked")):
        d.held(f"portal.{key}", paired_s, "sealed", "accuracy",
               where=on_primary | {"a": "idtrack_inferred", "b": other, "judge": "right_by_place"},
               estimate="difference", low="lo", high="hi", judged="judged_units", inner=V.points(1),
               paired=("portal.idtrack_restored", comparator),
               note=f"the share of removed ids restored to the right gene: IDTrack less {words}, paired by id, in "
                    "points, with a bootstrap over lineages")
    case = {"rule": "most_cells_successor_in_pin", "migration": "schema_7_0", "organism": "homo_sapiens",
            "fold": "open", "rank": "1"}
    d.table("portal.case_nonzero_millions", cases, V.number(1), "open", "case", column="census_nnz", where=case,
            scale=1e-6, note="the case's non-zero values in the census build before the change, in millions (the case "
                             "the rule ranks first: an id the record replaced and the portal's own rule renames to "
                             "the right gene, so no case of loss)")
    d.table("portal.case_datasets", cases, V.count(), "open", "case", column="census_n_datasets", where=case,
            note="the datasets that measured the case's id (the case the rule ranks first: an id the record replaced "
                 "and the portal's own rule renames to the right gene, so no case of loss)")


def _authority_record(d: Declare) -> None:
    summary = published("authority_record", "results/summary_symbols_homo_sapiens.tsv")
    summary_s = sealed("authority_record", "results/summary_symbols_homo_sapiens_sealed.tsv")
    knows = {"reading": "truth", "table": "committee_knows", "group": "all", "half": "sealed"}
    rate = dict(estimate="right", low="right_lo", high="right_hi", judged="judged_units")
    d.held("authority_record.idtrack_share", summary_s, "sealed", "accuracy",
           where=knows | {"route": "idtrack_inferred"}, **rate,
           paired=("authority_record.committee_share", "table1.symbols.exact_share"),
           note="changed symbols that the committee's current file reads to a gene, at their dates: the share IDTrack "
                "reads right")
    d.held("authority_record.committee_share", summary, "sealed", "comparator", where=knows | {"route": "updater"},
           **rate, paired=("authority_record.idtrack_share",),
           note="the same symbols: the share the committee's own table (its updater) reads right")
    d.held("table1.symbols.exact_share", summary, "sealed", "comparator", where=knows | {"route": "exact_symbol"},
           **rate, paired=("authority_record.idtrack_share",),
           note="the same symbols: the share exact matching reads right (Table 1's usual route; a changed symbol "
                "is one whose committee symbol today differs from the one asked)")
    for key, route in (("idtrack_wrong_share", "idtrack_inferred"), ("committee_wrong_share", "updater")):
        ours = route.startswith("idtrack")
        d.held(f"table1.symbols.{key}", summary_s if ours else summary, "sealed", "accuracy" if ours else "comparator",
               where=knows | {"route": route}, estimate="wrong", low="wrong_lo", high="wrong_hi",
               judged="judged_units", paired=(("table1.symbols.committee_wrong_share",) if ours
                                              else ("table1.symbols.idtrack_wrong_share",)),
               note=f"the same symbols read as another gene by {route}")
    d.held("authority_record.committee_margin_points", summary_s, "sealed", "accuracy",
           where={"reading": "truth", "table": "committee_knows_paired", "group": "all", "half": "sealed",
                  "route": "idtrack_inferred", "against": "updater"},
           estimate="difference", low="difference_lo", high="difference_hi", judged="judged_units",
           turned=True, inner=V.points(1),
           paired=("authority_record.idtrack_share", "authority_record.committee_share"),
           note="the committee's table less IDTrack on the same symbols, paired, in points (the table's difference, "
                "IDTrack less the committee, turned)")
    d.held("authority_record.one_database_idtrack_share", summary_s, "sealed", "accuracy",
           where={"reading": "truth", "table": "one_database", "group": "all", "half": "sealed",
                  "route": "idtrack_inferred"}, **rate,
           note="names that only one database (NCBI) used: the share IDTrack reads right (88 % of the lines are "
                "placeholder names of the form LOC<number>)")


def _connected(d: Declare) -> None:
    def summary_s(org: str, by: str = "") -> str:
        return sealed("connected", f"derived/score/summary{by}_{org}_idtrack-{{label}}_sealed.tsv")

    def share(c: str) -> dict:
        # the share is over the units whose truth is a gene, one identifier each: those are its judged units
        return dict(estimate=f"{c}_share", low=f"{c}_bootstrap:low", high=f"{c}_bootstrap:high",
                    judged="truth_genes", k=c, n="truth_genes")

    for word, org in (("human", "homo_sapiens"), ("mouse", "mus_musculus")):
        current = {"family": "ncbi_gene", "record_status": "current", "truth_source": "record", "fold": "sealed"}
        d.held(f"connected.ncbi_another_gene_{word}_share", summary_s(org, "_by_record"), "sealed", "accuracy",
               where=current | {"route": "idtrack_inferred"}, **share("other_gene"),
               note=f"living {word} NCBI gene ids that today's Ensembl table no longer attaches: the share IDTrack "
                    "reads as another gene (of the ids NCBI itself pairs with an Ensembl gene; the truth is NCBI's "
                    "pairing)")
        d.table(f"connected.ncbi_decided_{word}", summary_s(org, "_by_record"), V.count(), "sealed", "comparator",
                column="judged_units", where=current | {"route": "release_walk"}, judged="judged_units",
                paired=(f"connected.ncbi_another_gene_{word}_share",),
                note=f"such {word} NCBI gene ids for which a truth decides (the ids NCBI itself pairs with an "
                     "Ensembl gene; the truth is NCBI's pairing)")
        d.table(f"connected.table_identical_{word}_ids", sealed("connected", f"derived/controls/{{label}}/counts_{org}"
                                                                              "_sealed.tsv"),
                V.count(), "sealed", "accuracy", column="identical", reduce="sum",
                where={"mode": "inferred", "fold": "sealed"}, judged="judged_units",
                note=f"{word} identifiers today's table attaches for which IDTrack returns exactly the table's genes "
                     "(a round trip through the table the graph is built from, not judged against a truth of its own)")
    d.held("connected.uniprot_unreviewed_right_share", summary_s("homo_sapiens", "_by_record"), "sealed", "accuracy",
           where={"family": "uniprot_unreviewed", "record_status": "primary", "truth_source": "record",
                  "fold": "sealed", "route": "idtrack_inferred"}, **share("right"),
           note="living unreviewed UniProt accessions (human) read right, by the maker's record")
    words = {"today_table": "a conversion table of today",
             "release_walk": "the table of the id's own release, then Ensembl's record"}
    for row, family, usual in (("ncbi", "ncbi_gene", ("today_table", "release_walk")),
                               ("protein", "uniprot_unreviewed", ("release_walk",))):
        main = {"family": family, "stratum": "main", "fold": "sealed"}
        ours = f"table1.{row}.idtrack_inferred_share"
        d.held(ours, summary_s("homo_sapiens"), "sealed", "accuracy", where=main | {"route": "idtrack_inferred"},
               **share("right"), paired=tuple(f"table1.{row}.{r}_share" for r in usual),
               note=f"human {family} identifiers of the census read right by IDTrack")
        for route in usual:
            d.held(f"table1.{row}.{route}_share", summary_s("homo_sapiens"), "sealed", "comparator",
                   where=main | {"route": route}, **share("right"), paired=(ours,),
                   note=f"the same identifiers read right by {words[route]}" + (
                       " (0 by the units' definition: identifiers that the last release attaches under no database)"
                       if route == "today_table" else ""))
        d.held(f"table1.{row}.margin", sealed("connected", "derived/score/paired_homo_sapiens_idtrack-{label}"
                                                            "_sealed.tsv"),
               "sealed", "accuracy", where=main | {"route": "idtrack_inferred", "against": "release_walk"},
               estimate="difference", low="difference_low", high="difference_high", judged="judged_units",
               paired=(ours, f"table1.{row}.release_walk_share"),
               note=f"IDTrack less the release's table walked on the same {family} identifiers, paired, with a "
                    "bootstrap over clusters")
        if row == "ncbi":  # the sentence that names NCBI's own table as the best reading of living NCBI gene ids
            d.held("table1.ncbi.today_margin", sealed("connected", "derived/score/paired_homo_sapiens_idtrack-{label}"
                                                                    "_sealed.tsv"),
                   "sealed", "accuracy", where=main | {"route": "idtrack_inferred", "against": "today_table"},
                   estimate="difference", low="difference_low", high="difference_high", judged="judged_units",
                   paired=(ours, "table1.ncbi.today_table_share"),
                   note="IDTrack less a conversion table of today on the same NCBI gene ids, paired, with a bootstrap "
                        "over clusters (the table of today answers none of them by their definition, so the margin "
                        "is IDTrack's share again)")


RELATIONS = ("same", "chain", "none")
SITUATIONS = (("split", "content_as_separator", "as_worded", "sequence", RELATIONS),
              ("content", "content_where_record_silent", "identical", "committees", RELATIONS),
              ("moved", "first_exception", "id_listed", "molecules", ("same", "chain")),
              ("ends", "identical_place", "place_where_record_silent", "committees", ("same", "chain")))
"""Fig. 4g's four situations: (key word, the contest that judges it, its class, the truth the cell reads, the
relations of the assemblies a truth judges in that contest: no truth judges a gene moved or a place across two
assemblies with no chain between them, and the contest writes that cell without a truth)."""


def _situations(d: Declare) -> None:
    """Fig. 4g: each situation's cell per relation of the assemblies, human, on the sealed half of its contest's
    outcome twin; the panel words each by the line (held at the bar, short of it, fails, under 30: no conclusion)."""
    d.design("contests.bar", V.number(2), "CONTEST_BAR",
             note="the bar at which a rule adopted by a contest is measured on the sealed half")
    # what IDTrack answers where the contest's rule is one it does not apply (`docs/experiments/contests.md`, the
    # table of the rules' words): there the cell measures the rule, not IDTrack's answers
    not_applied = {("split", rel): "IDTrack answers the tie of the record's genes there" for rel in RELATIONS}
    not_applied |= {("moved", "same"): "IDTrack answers a tie there",
                    ("moved", "chain"): "IDTrack answers the id itself there, as the record names it"}
    for word, contest, cls, truth, relations in SITUATIONS:
        for rel in relations:
            answer = not_applied.get((word, rel))
            alone = " (the class `identical` alone)" if word == "content" else ""
            what = (f"the share a rule that IDTrack 0.2.0 does not apply would name right ({answer})" if answer else
                    f"the share of IDTrack's answers so decided that the judge confirms{alone}")
            verdict = (f"the verdict at the bar, in words, of a rule that IDTrack 0.2.0 does not apply ({answer})"
                       if answer else f"the verdict at the bar, in words, of IDTrack's answers so decided{alone}")
            d.held(f"fig4.situations.{word}.{rel}", sealed("contests", f"{{label}}/outcomes/{contest}_{rel}_sealed.tsv"),
                   "sealed", "contest", where={"relation": rel, "cls": cls, "organism": "homo_sapiens",
                                               "truth": truth, "half": "sealed"},
                   estimate="share", low="low", high="high", judged="judged_units", k="right", n="judged",
                   note=f"{contest} ({cls}, judged by {truth}, {rel}): {what}")
            d.table(f"fig4.situations.{word}.{rel}.verdict",
                    sealed("contests", f"{{label}}/outcomes/{contest}_{rel}_sealed.tsv"), V.bar(design.CONTEST_BAR),
                    "sealed", "contest", column=["share", "low", "high", "judged_units"],
                    where={"relation": rel, "cls": cls, "organism": "homo_sapiens", "truth": truth, "half": "sealed"},
                    judged="judged_units", paired=(f"fig4.situations.{word}.{rel}",),
                    note=f"{contest} ({cls}, judged by {truth}, {rel}): {verdict}")


def _record(d: Declare) -> None:
    d.held("record.stricter_row", sealed("record", "homo_sapiens/agree_{label}_summary_sealed.tsv"), "sealed",
           "accuracy", where={"organism": "homo_sapiens", "release": "all", "step": "all", "fold": "sealed_strict",
                              "gene_set": "all", "comparison": "recorded_vs_record", "verdict": "agree"},
           estimate="share", low="lo", high="hi", judged="units", k="n", n="total",
           note="human gene ids whose answer by IDTrack's recorded links agrees with the gene-level record: the "
                "stricter row (sealed lineages judged open in no truth development read; it does not leave out a "
                "lineage for being named in the development set of questions)")


def declare(d: Declare) -> None:
    """Declare this part's numbers."""
    _sequence(d)
    _organisms(d)
    _rebuild(d)
    _tools(d)
    _portal(d)
    _authority_record(d)
    _connected(d)
    _record(d)
    _situations(d)
