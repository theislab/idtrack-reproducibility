"""Part 5.12 of the table of analyses made after the opening: contradicted statements read by hand (row 12.1 of the
paper's note), from the analysis `experiments.survey.statements_read`, whose docstring is the rule
(docs/experiments/survey.md, "Contradicted statements read by hand").

The judgements are kept beside this module (`JUDGED`: series, list, stated release, class, one line of reason), one
per check drawn. The part stores one table under `results/paper/after/` (`tables`): each check drawn as the analysis
reads it from the census's records in the data root (`statements_read.sheet`: the stated release as read, the matched
words, the record and field, the list's dated range, the sentence that states it) with its judgement; it stops where
a check drawn has no judgement, a judgement names no check drawn, or a class is not one of the rule's. The rows: the
checks drawn per class, the population they are drawn from (the census's contradicted checks of releases stated
outright, of all such checks), and the series among the checks drawn.
"""

from __future__ import annotations

import csv
import io
import json
from pathlib import Path

from idtrack_reproducibility.paper.after.base import Row
from idtrack_reproducibility.paper.after.common import REPOSITORY, count, read_tsv
from idtrack_reproducibility.paper.sources import LABEL

PART = "5.12"
ROW = "12.1"
EXPERIMENT = "survey"
JUDGED = Path(__file__).with_name("contradicted_statements_judged.tsv")
"""The judgements, one per check drawn, written by a person who read each check in full."""
TABLE = "results/paper/after/contradicted_statements.tsv"
STORED = (TABLE,)
CENSUS = f"results/experiments/survey/records/census/analysis_idtrack-{LABEL}.json"
JUDGED_COLUMNS = ("series", "list", "stated", "class", "reason")
CLASS_WORDS = {
    "stated_for_this_list": "the statement names an Ensembl or GENCODE release for the annotation of this list's "
                            "organism, data, step and samples, and the list is not of that release",
    "misread": "the census's patterns read a release the matched words do not state",
    "other_organism": "the release is stated for another organism's annotation",
    "other_data": "the release is stated for another assay or data type of the series",
    "other_step": "the release is stated for another step than the one that made the gene list, or is a tool's "
                  "version",
    "other_samples": "the release is stated for other samples of the series than those whose list this is",
    "undecided": "the stored text cannot decide",
}


def judged() -> list[dict]:
    """The judgements (`JUDGED`)."""
    with open(JUDGED, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def tables() -> dict[str, str]:
    """{`TABLE`: text}: each check drawn (`statements_read.sheet`) with its judgement."""
    from idtrack_reproducibility.experiments.survey import statements_read as SR

    sheet, _ = SR.sheet()
    by = {(r["series"], r["list"], str(r["stated"])): r for r in judged()}
    keys = [(r["series"], r["list"], str(r["stated"])) for r in sheet]
    missing = [k for k in keys if k not in by]
    extra = sorted(set(by) - set(keys))
    bad = sorted({r["class"] for r in by.values()} - set(SR.CLASSES))
    if missing or extra or bad:
        raise ValueError(f"the judgements: {len(missing)} checks drawn without one, {len(extra)} of no check drawn, "
                         f"classes outside the rule {bad}")
    buf = io.StringIO()
    w = csv.DictWriter(buf, SR.COLUMNS + ("class", "reason"), delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r, k in zip(sheet, keys):
        w.writerow(dict(r, **{"class": by[k]["class"], "reason": by[k]["reason"]}))
    return {TABLE: buf.getvalue()}


def rows() -> list[Row]:
    from idtrack_reproducibility.experiments.survey import statements_read as SR

    table = read_tsv(REPOSITORY / TABLE)
    out = []
    what = ("the checks drawn (seeded) from the census's checks in which a deposit states an Ensembl or GENCODE "
            "release outright and its whole list, dated by overlap, does not hold it, each read by hand in the "
            "series' stored text")
    for cls in SR.CLASSES:
        out.append(count(PART, ROW, f"after.survey.contradicted_statements.{cls}", EXPERIMENT, "both",
                         sum(1 for r in table if r["class"] == cls), len(table),
                         f"{what}: those judged {cls} ({CLASS_WORDS[cls]})", TABLE))
    with open(REPOSITORY / CENSUS, encoding="utf-8") as fh:
        held = json.load(fh)["validation_overlap"]["other_references"]["lists_held"]
    out.append(count(PART, ROW, "after.survey.contradicted_statements.population", EXPERIMENT, "both",
                     held["n"] - held["k"], held["n"], "the census's checks of a whole list against a release its "
                     "series states outright (no vendor's reference named): those whose list's band does not hold "
                     "the stated release, the population drawn from", CENSUS))
    out.append(count(PART, ROW, "after.survey.contradicted_statements.series_drawn", EXPERIMENT, "both",
                     len({r["series"] for r in table}), held["series"], f"{what}: their series, of the series of "
                     "every check of a release stated outright", f"{TABLE}; {CENSUS}"))
    return out
