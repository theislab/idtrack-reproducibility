"""Part 5.10 of the table of analyses made after the opening: names alone on the census's shared references (row 10.1
of the paper's note), the test of the vendor's lists with their ids hidden run on every shared reference of the census
that a stored list carries with a name beside every gene id (`experiments.uc_lists.shared_references`, whose
docstring is the rule; docs/experiments/uc_lists.md, "Names alone on the census's shared references").

The part stores four tables under `results/paper/after/` (`tables`), each the analysis' stored file as its command
wrote it in the analysis' folder (`experiments.after_store`, `<store>/uc_lists/derived/shared_references/`): the
frame (every shared reference, tested or not, with its reason), the outcomes per reference and route, the
outcomes pooled per organism, half and route, and the frame's counts (`frame.json`: the shared references, those
tested, the census's dated series and those that carry a shared and a tested reference). The frame's counts of shared
references and of the dated series that carry one are checked against the census's analysis in the data root. The
rows read the stored tables:

- per organism (both, human, mouse) and reported route, over the scored rows of both halves: the rows right, on
  another gene, returned as a tie and with no gene (`count`, k of the scored rows), and each outcome's share weighted
  by the series that carry each reference (`share`, with the analysis' bootstrap over references); the rows at issue
  (those exact matching does not get right) that the route gets right;
- the references tested, by organism, and those not tested, by reason; the share of the census's dated series that
  carry a tested reference, beside the share that carry any shared reference.
"""

from __future__ import annotations

import json
import os

from idtrack_reproducibility.paper.after.base import Row
from idtrack_reproducibility.paper.after.common import REPOSITORY, count, read_tsv, row
from idtrack_reproducibility.paper.sources import LABEL

PART = "5.10"
ROW = "10.1"
EXPERIMENT = "uc_lists"
FRAME = "results/paper/after/shared_references_frame.tsv"
REFERENCES = "results/paper/after/shared_references.tsv"
POOLED = "results/paper/after/shared_references_pooled.tsv"
COVERAGE = "results/paper/after/shared_references_coverage.tsv"
STORED = (FRAME, REFERENCES, POOLED, COVERAGE)
COVERAGE_KEYS = ("shared_references", "tested", "dated_series", "series_carrying_a_shared_reference",
                 "series_carrying_a_tested_reference")
"""The frame's counts (`frame.json`) the coverage table holds, one per line."""
ORGANISMS = (("both", "all", "human and mouse"), ("homo_sapiens", "human", "human"),
             ("mus_musculus", "mouse", "mouse"))
ROUTES = (("exact_target", "exact matching to today's table"),
          ("table_right", "the release's own file, each gene carried by Ensembl's gene history"),
          ("table_right_tiers", "the release's own file through Ensembl's gene history and the successor by "
                                "transcripts"),
          ("idtrack_undated", "IDTrack given no release"),
          ("idtrack_selfdated", "IDTrack dating the list by itself"),
          ("idtrack_given", "IDTrack given the release the census dates the list to by its ids"))
OUTCOMES = (("right", "right", "on the row's own gene"), ("wrong", "another_gene", "on another gene"),
            ("several", "tie", "returned as a tie of several genes"), ("none", "no_gene", "with no gene"))
REASONS = (("organism", "organism", "of another organism than human and mouse"),
           ("no list with a name beside every id", "no_named_list", "none of whose lists gives a name beside every "
                                                                     "gene id"))


def _files(store: str | None = None) -> dict[str, str]:
    """The analysis' stored files in its folder (`shared_references.folder`)."""
    from idtrack_reproducibility.experiments.uc_lists import shared_references as SR

    base = SR.folder(store)
    return {FRAME: os.path.join(base, "frame.tsv"),
            REFERENCES: os.path.join(base, "scores", LABEL, "references.tsv"),
            POOLED: os.path.join(base, "scores", LABEL, "pooled.tsv"),
            "frame.json": os.path.join(base, "frame.json")}


def tables() -> dict[str, str]:
    """{path in the repository: text} of `STORED`: the analysis' stored files as its command wrote them, with the
    frame's counts checked against the census's analysis in the data root (`front.packaged_references`)."""
    from idtrack_reproducibility.experiments.survey import census as CE
    from idtrack_reproducibility.experiments.uc_lists import shared_references as SR

    files = _files()
    with open(files["frame.json"], encoding="utf-8") as fh:
        meta = json.load(fh)
    got = (meta["shared_references"], meta["series_carrying_a_shared_reference"], meta["dated_series"])
    want = SR.census_counts(CE)
    if want is None or got != (want["keys"], want["series_k"], want["series_n"]):
        raise ValueError(f"the analysis' frame ({got}) is not the census's ({want})")
    out = {}
    for rel in (FRAME, REFERENCES, POOLED):
        with open(files[rel], encoding="utf-8") as fh:
            out[rel] = fh.read()
    out[COVERAGE] = "what\tcount\n" + "".join(f"{k}\t{meta[k]}\n" for k in COVERAGE_KEYS)
    return out


def rows() -> list[Row]:
    pooled = read_tsv(REPOSITORY / POOLED)
    frame = read_tsv(REPOSITORY / FRAME)
    out = []
    for org, word, what in ORGANISMS:
        for route, says in ROUTES:
            p = next(r for r in pooled if (r["organism"], r["half"], r["route"], r["rows"]) ==
                     (org, "both", route, "scored"))
            base = (f"the scored rows of the census's shared references of {what} that a stored list carries with a "
                    f"name beside every gene ID, the IDs hidden, each judged by its own gene ID followed through "
                    f"Ensembl's gene history and then its events of transcripts and translations "
                    f"({p['references']} references, both halves), read by {says}")
            for o, name, words in OUTCOMES:
                out.append(count(PART, ROW, f"after.uc_lists.shared_references.{word}.{route}.{name}", EXPERIMENT,
                                 "both", int(p[o]), int(p["n"]), f"{base}: the rows {words}", POOLED))
                w, lo, hi = p[f"{o}_weighted"], p[f"{o}_weighted_lo"], p[f"{o}_weighted_hi"]
                out.append(row(PART, ROW, f"after.uc_lists.shared_references.{word}.{route}.{name}_weighted",
                               EXPERIMENT, "both", "share", float(w),
                               f"{base}: the share of rows {words}, the mean of the references' shares weighted by "
                               "the series that carry each", POOLED,
                               low=float(lo) if lo != "" else None, high=float(hi) if hi != "" else None,
                               interval="bootstrap over references" if lo != "" else ""))
            q = next(r for r in pooled if (r["organism"], r["half"], r["route"], r["rows"]) ==
                     (org, "both", route, "at_issue"))
            out.append(count(PART, ROW, f"after.uc_lists.shared_references.{word}.{route}.right_at_issue",
                             EXPERIMENT, "both", int(q["right"]), int(q["n"]),
                             f"the rows at issue (those exact matching to today's table does not get right) of the "
                             f"census's shared references of {what} read with their ids hidden "
                             f"({q['references']} references, both halves): the rows {says} gets right", POOLED))
    tested = [r for r in frame if r["tested"] == "1"]
    out.append(count(PART, ROW, "after.uc_lists.shared_references.references_tested", EXPERIMENT, "both",
                     len(tested), len(frame), "the census's shared references (a gene set found id for id among the "
                     "whole lists of at least three series): those tested", FRAME))
    for org, word, what in ORGANISMS[1:]:
        out.append(count(PART, ROW, f"after.uc_lists.shared_references.references_tested.{word}", EXPERIMENT, "both",
                         sum(1 for r in tested if r["organism"] == org),
                         sum(1 for r in frame if r["organism"] == org),
                         f"the census's shared references of {what}: those tested", FRAME))
    for reason, word, what in REASONS:
        out.append(count(PART, ROW, f"after.uc_lists.shared_references.not_tested.{word}", EXPERIMENT, "both",
                         sum(1 for r in frame if r["reason"] == reason), len(frame),
                         f"the census's shared references not tested: those {what}", FRAME))
    meta = _frame_meta()
    out.append(row(PART, ROW, "after.uc_lists.shared_references.series_covered", EXPERIMENT, "both", "share",
                   meta["series_carrying_a_tested_reference"] / meta["dated_series"],
                   "the census's dated series: those with a whole list of a tested shared reference", COVERAGE,
                   k=meta["series_carrying_a_tested_reference"], n=meta["dated_series"]))
    out.append(row(PART, ROW, "after.uc_lists.shared_references.series_covered_by_any", EXPERIMENT, "both", "share",
                   meta["series_carrying_a_shared_reference"] / meta["dated_series"],
                   "the census's dated series: those with a whole list of any shared reference", COVERAGE,
                   k=meta["series_carrying_a_shared_reference"], n=meta["dated_series"]))
    return out


def _frame_meta() -> dict:
    """{what: count} of the stored coverage table (`COVERAGE`)."""
    return {r["what"]: int(r["count"]) for r in read_tsv(REPOSITORY / COVERAGE)}
