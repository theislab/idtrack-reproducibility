"""Part 5.13 of the table of analyses made after the opening: entries in which the patterns found no release, read by
hand (row 13.1 of the paper's note), and the heads of the pilot's dense tables (row 13.2), from the analysis
`experiments.survey.unstated_read`, whose docstring is the rule (docs/experiments/survey.md, "Entries without a
release read by hand").

The judgements are kept beside this module (`JUDGED`: series, class, judgement, the words, one line of reason), one
per entry drawn. The part stores three tables under `results/paper/after/` (`tables`), each computed from the
survey's records in the data root: each entry drawn (`unstated_read.sheet`: its class, half, whether it is dated, its
samples and the lines read) with its judgement, stopping where an entry drawn has no judgement, a judgement names no
entry drawn or a judgement is not one of the rule's; the population's counts (the census's series by class, all and
dated, checked against the census by the analysis); and the heads of the pilot's dense tables of genes as rows
(`unstated_read.heads`). The rows:

- 13.1: per class drawn, the entries read of the class's series and of its dated series, and the share of each
  judgement among the entries read (Wilson's interval); the share of the census's series that state a release once
  the entries the patterns missed are counted in, the same with the references named, the share that name a
  reference, and the share that state a release counting the undecided entries as stating one (the analysis'
  stratified interval, `unstated_read.stratified`); the same two first shares among the dated series, where the sample
  holds a dated entry of each class (else a row of text that says so); the share of the census's series, and of its
  dated series, that neither state a release nor name a reference once the entries read are counted in, the
  complement of the share that state or name one with its interval's ends from the same draws (`_complement`); and
  the entries read over both classes;
- 13.2: the pilot's dense tables whose head was read, those of genes as rows, and of these the first column's kind
  (Ensembl gene ids; names with ids in another column; names alone); of names alone, those dated by their names and
  those whose names fit every release, those of an organism not dated, and each table's series and band.
"""

from __future__ import annotations

import csv
import io
import json
from pathlib import Path

from idtrack_reproducibility.paper.after.base import Row
from idtrack_reproducibility.paper.after.common import REPOSITORY, count, read_tsv, row

PART = "5.13"
EXPERIMENT = "survey"
JUDGED = Path(__file__).with_name("unstated_entries_judged.tsv")
"""The judgements, one per entry drawn. Each entry's packet (`unstated_read.sheet`) was read through a view of it that
shows whole every line holding a word of a genome, an annotation, a version or a counting tool, the first 200
characters of every other line, and the samples' lines of description (characteristics, source, organism, molecule,
library, instrument, growth, treatment) only where they hold such a word; then every packet of an entry judged `no` or
`undecided` was searched whole for the words of a release, a reference package or an annotation, and each hit read in
its context. The search changed no judgement."""
ENTRIES = "results/paper/after/unstated_entries.tsv"
POPULATION = "results/paper/after/unstated_population.tsv"
HEADS = "results/paper/after/dense_heads.tsv"
STORED = (ENTRIES, POPULATION, HEADS)
SUMMARY = "results/experiments/survey/records/summary.json"
"""The pilot's published summary: its count of the dense tables by orientation (`table_heads`)."""
JUDGED_COLUMNS = ("series", "class", "judgement", "words", "reason")
JUDGEMENT_WORDS = {
    "states_release": "the entry states an Ensembl or GENCODE release of the annotation its gene expression data were "
                      "counted with",
    "names_reference": "the entry names something from which that release follows unambiguously (a vendor's "
                       "reference package by name or version, or an annotation with the date it was taken)",
    "no": "the entry states no such release and names nothing from which it follows",
    "undecided": "the stored entry cannot decide",
}
CLASS_WORDS = {"assembly_only": "the census's series whose entry the patterns class as naming an assembly only",
               "neither": "the census's series whose entry the patterns class as naming no release, reference or "
                          "assembly"}
POPULATION_KEYS = ("series", "states_release", "names_reference", "assembly_only", "neither")


def judged() -> list[dict]:
    """The judgements (`JUDGED`)."""
    with open(JUDGED, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _tsv(rows: list[dict], cols) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def tables() -> dict[str, str]:
    """{path in the repository: text} of `STORED` (module docstring)."""
    import collections

    from idtrack_reproducibility.experiments.survey import unstated_read as UR

    pop = UR.population()
    sheet, _ = UR.sheet(pop)
    by = {r["series"]: r for r in judged()}
    keys = [r["series"] for r in sheet]
    missing = [k for k in keys if k not in by]
    extra = sorted(set(by) - set(keys))
    bad = sorted({r["judgement"] for r in by.values()} - set(UR.JUDGEMENTS))
    wrong = sorted(r["series"] for r in sheet if r["series"] in by and by[r["series"]]["class"] != r["class"])
    if missing or extra or bad or wrong:
        raise ValueError(f"the judgements: {len(missing)} entries drawn without one, {len(extra)} of no entry drawn, "
                         f"judgements outside the rule {bad}, classes other than the draw's {wrong}")
    entries = [dict(r, judgement=by[r["series"]]["judgement"], words=by[r["series"]]["words"],
                    reason=by[r["series"]]["reason"]) for r in sheet]
    c_all = collections.Counter(pop["classes"].values())
    c_dated = collections.Counter(c for a, c in pop["classes"].items() if a in pop["dated"])
    population = [dict(what=k, all=len(pop["classes"]) if k == "series" else c_all[k],
                       dated=sum(c_dated.values()) if k == "series" else c_dated[k]) for k in POPULATION_KEYS]
    heads = UR.heads()
    with open(REPOSITORY / SUMMARY, encoding="utf-8") as fh:
        want = json.load(fh)["table_heads"]["counts"].get("genes_as_rows", 0)
    if len(heads) != want:
        raise ValueError(f"the heads of genes as rows: {len(heads)}, the pilot's summary {want}")
    return {ENTRIES: _tsv(entries, UR.COLUMNS + ("judgement", "words", "reason")),
            POPULATION: _tsv(population, ("what", "all", "dated")),
            HEADS: _tsv(heads, UR.HEAD_COLUMNS)}


def _shares(entries: list[dict], pop: dict, among: str, yes) -> tuple[float, float, float] | None:
    """The stratified share (`unstated_read.stratified`) of the census's series (`among` "all" or "dated") that state
    (`yes`: the judgements counted) once the entries read are counted in; None where a class has no entry read."""
    from idtrack_reproducibility.experiments.survey import unstated_read as UR

    known = sum(pop[k][among] for k in yes if k in ("states_release", "names_reference"))
    strata = []
    for cls in UR.CLASSES:
        read = [e for e in entries if e["class"] == cls and (among == "all" or e["dated"] == "1")]
        if not read:
            return None
        strata.append((pop[cls][among], sum(1 for e in read if e["judgement"] in yes), len(read)))
    return UR.stratified(known, pop["series"][among], strata)


def _complement(got: tuple[float, float, float]) -> tuple[float, float, float]:
    """(estimate, low, high) of the complement of a share given as (estimate, low, high) from the same draws: one less
    the estimate, one less each end, the ends swapped."""
    est, lo, hi = got
    return 1 - est, 1 - hi, 1 - lo


def rows() -> list[Row]:
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import unstated_read as UR

    entries = read_tsv(REPOSITORY / ENTRIES)
    pop = {r["what"]: dict(all=int(r["all"]), dated=int(r["dated"])) for r in read_tsv(REPOSITORY / POPULATION)}
    out = []
    for cls in UR.CLASSES:
        mine = [e for e in entries if e["class"] == cls]
        dated = [e for e in mine if e["dated"] == "1"]
        base = f"{CLASS_WORDS[cls]}: the entries drawn (seeded) and read by hand"
        out.append(count(PART, "13.1", f"after.survey.unstated_entries.{cls}.read", EXPERIMENT, "both", len(mine),
                         pop[cls]["all"], f"{CLASS_WORDS[cls]}: those drawn (seeded) and read by hand",
                         f"{ENTRIES}; {POPULATION}"))
        out.append(count(PART, "13.1", f"after.survey.unstated_entries.{cls}.dated_read", EXPERIMENT, "both",
                         len(dated), pop[cls]["dated"], f"{CLASS_WORDS[cls]} that are dated (a dated whole list): "
                         "those drawn and read by hand", f"{ENTRIES}; {POPULATION}"))
        for j in UR.JUDGEMENTS:
            w = AN.wilson(sum(1 for e in mine if e["judgement"] == j), len(mine))
            out.append(row(PART, "13.1", f"after.survey.unstated_entries.{cls}.{j}", EXPERIMENT, "both", "share",
                           w["k"] / w["n"], f"{base}: those judged {j} ({JUDGEMENT_WORDS[j]})", ENTRIES, k=w["k"],
                           n=w["n"], low=w["lo"], high=w["hi"], interval="wilson"))
    what = ("of the census's series, those that {verb}, the census's count by its patterns plus, for each class in "
            "which the patterns found no release, the class's {among}series times the share of its entries read by "
            "hand that {verb}")
    for name, yes, verb in (
            ("states_release", ("states_release",), "state an Ensembl or GENCODE release of their annotation"),
            ("names_reference", ("names_reference",), "name a reference from which the release follows"),
            ("states_release_or_reference", ("states_release", "names_reference"),
             "state a release or name a reference from which it follows"),
            ("states_release_or_undecided", ("states_release", "undecided"),
             "state a release, counting the entries read that cannot be decided as stating one")):
        for among, words in (("all", ""), ("dated", "dated ")):
            if among == "dated" and name in ("names_reference", "states_release_or_undecided"):
                continue
            key = f"after.survey.unstated_entries.{'universe' if among == 'all' else 'dated'}.{name}"
            got = _shares(entries, pop, among, yes)
            definition = what.format(verb=verb, among=words)
            if among == "dated":
                definition = definition.replace("of the census's series", "of the census's dated series")
            if got is None:
                out.append(row(PART, "13.1", key, EXPERIMENT, "both", "text", "not computed: the sample holds no "
                               f"{words}entry of a class", definition, f"{ENTRIES}; {POPULATION}"))
                continue
            est, lo, hi = got
            out.append(row(PART, "13.1", key, EXPERIMENT, "both", "share", est, definition,
                           f"{ENTRIES}; {POPULATION}", n=pop["series"][among], low=lo, high=hi, interval="jeffreys"))
    for among, words in (("all", ""), ("dated", "dated ")):
        key = f"after.survey.unstated_entries.{'universe' if among == 'all' else 'dated'}.no_means"
        definition = (f"of the census's {words}series, those that neither state an Ensembl or GENCODE release of their "
                      "annotation nor name a reference from which it follows: one less the share that state a release "
                      "or name a reference, the census's count by its patterns plus, for each class in which the "
                      f"patterns found no release, the class's {words}series times the share of its entries read by "
                      "hand that state or name one")
        got = _shares(entries, pop, among, ("states_release", "names_reference"))
        if got is None:
            out.append(row(PART, "13.1", key, EXPERIMENT, "both", "text", "not computed: the sample holds no "
                           f"{words}entry of a class", definition, f"{ENTRIES}; {POPULATION}"))
            continue
        est, lo, hi = _complement(got)
        out.append(row(PART, "13.1", key, EXPERIMENT, "both", "share", est, definition, f"{ENTRIES}; {POPULATION}",
                       n=pop["series"][among], low=lo, high=hi, interval="jeffreys"))
    out.append(count(PART, "13.1", "after.survey.unstated_entries.read", EXPERIMENT, "both", len(entries),
                     sum(pop[c]["all"] for c in UR.CLASSES), "the census's series whose entry the patterns class as "
                     "naming an assembly only or nothing: those drawn (seeded) and read by hand, both classes",
                     f"{ENTRIES}; {POPULATION}"))
    out += _heads()
    return out


def _heads() -> list[Row]:
    heads = read_tsv(REPOSITORY / HEADS)
    with open(REPOSITORY / SUMMARY, encoding="utf-8") as fh:
        th = json.load(fh)["table_heads"]["counts"]
    tables_n = sum(th.values())
    read = tables_n - th.get("unread", 0)
    out = [count(PART, "13.2", "after.survey.dense_heads.read", EXPERIMENT, "both", read, tables_n,
                 "the pilot's dense tables: those whose stored head (its first 64 KiB) could be read",
                 f"{SUMMARY}: table_heads.counts"),
           count(PART, "13.2", "after.survey.dense_heads.genes_as_rows", EXPERIMENT, "both", len(heads), read,
                 "the pilot's dense tables whose head was read: those that hold genes as rows", HEADS)]
    for kind, words in (("ids", "whose first column holds Ensembl gene ids"),
                        ("names_with_ids", "whose first column holds names and another column Ensembl gene ids"),
                        ("names_alone", "whose first column holds names and no column Ensembl gene ids")):
        out.append(count(PART, "13.2", f"after.survey.dense_heads.{kind}", EXPERIMENT, "both",
                         sum(1 for h in heads if h["first_column"] == kind), len(heads),
                         f"the pilot's dense tables of genes as rows: those {words}", HEADS))
    alone = [h for h in heads if h["first_column"] == "names_alone"]
    for kind, words in (("dates", "whose names, dated by overlap as the census dates a list's names, leave out a "
                                  "release read (the head dates the table)"),
                        ("every_release", "whose names fit every release read"),
                        ("organism_not_dated", "of a series not of one organism among the census's five, not dated"),
                        ("no_name_found", "none of whose names any release holds")):
        out.append(count(PART, "13.2", f"after.survey.dense_heads.names_alone.{kind}", EXPERIMENT, "both",
                         sum(1 for h in alone if h["dates"] == kind), len(alone),
                         f"the pilot's dense tables of genes as rows with names alone in their first column: those "
                         f"{words}", HEADS))
    bands = "; ".join(f"{h['series']} {h['organisms']} {h['band_lo']}-{h['band_hi']}" for h in alone
                      if h["dates"] in ("dates", "every_release"))
    out.append(row(PART, "13.2", "after.survey.dense_heads.names_alone.bands", EXPERIMENT, "both", "text", bands,
                   "the pilot's dense tables of genes as rows with names alone in their first column, dated by "
                   "overlap: each table's series, organism and band of releases", HEADS))
    return out
