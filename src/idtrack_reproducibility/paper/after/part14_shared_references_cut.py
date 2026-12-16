"""Part 5.14 of the table of analyses made after the opening: a random cut of every tested shared reference (row 14.1
of the paper's note), the test of names alone on the census's shared references run again on a seeded draw of each
tested list's scored rows (`experiments.uc_lists.shared_references_cut`, whose docstring is the rule;
docs/experiments/uc_lists.md, "A random cut of every tested shared reference").

The part stores three tables under `results/paper/after/` (`tables`), each the analysis' stored file as its command
wrote it in the analysis' folder (`experiments.after_store`, `<store>/uc_lists/derived/shared_references_cut/`): the
outcomes per reference, route and list (the cut, and the whole list's answers on the same rows), the outcomes
pooled, and IDTrack's dating of each cut beside the whole list's. The cut's frame (`frame.json`) is checked against
the stored table of the whole lists (part 5.10): the same references, each with at most 2,000 rows drawn. The rows:

- per organism (both, human, mouse) and reported route, over the cut's scored rows of both halves: the rows right, on
  another gene, tied and with no gene (`count`), each outcome's share weighted by the series that carry each
  reference (`share`, with the analysis' bootstrap over references), and the rows right of the same rows as the
  whole list's answers give them; the rows whose answer differs between the cut and the whole list;
- the references tested, the rows drawn; per relation of the cut's dating to the whole list's, the references; the
  cuts whose range holds the release the census dates the list to.
"""

from __future__ import annotations

import json
import os

from idtrack_reproducibility.paper.after.base import Row
from idtrack_reproducibility.paper.after.common import REPOSITORY, count, read_tsv, row
from idtrack_reproducibility.paper.after.part10_shared_references import ORGANISMS, OUTCOMES, ROUTES
from idtrack_reproducibility.paper.sources import LABEL

PART = "5.14"
ROW = "14.1"
EXPERIMENT = "uc_lists"
REFERENCES = "results/paper/after/shared_references_cut.tsv"
POOLED = "results/paper/after/shared_references_cut_pooled.tsv"
DATING = "results/paper/after/shared_references_cut_dating.tsv"
STORED = (REFERENCES, POOLED, DATING)
RELATION_WORDS = {"same": "at the same release or range as the whole list",
                  "inside": "within the whole list's range",
                  "around": "at a range that holds the whole list's",
                  "overlapping": "at a range that overlaps the whole list's without holding it",
                  "apart": "at a range apart from the whole list's",
                  "cut_not_dated": "not dated while the whole list is",
                  "whole_not_dated": "dated while the whole list is not",
                  "neither_dated": "not dated, as the whole list is not"}


def _files(store: str | None = None) -> dict[str, str]:
    from idtrack_reproducibility.experiments.uc_lists import shared_references_cut as SC

    base = SC.folder(store)
    return {REFERENCES: os.path.join(base, "scores", LABEL, "references.tsv"),
            POOLED: os.path.join(base, "scores", LABEL, "pooled.tsv"),
            DATING: os.path.join(base, "scores", LABEL, "dating.tsv"),
            "frame.json": os.path.join(base, "frame.json")}


def tables() -> dict[str, str]:
    """{path in the repository: text} of `STORED`: the analysis' stored files as its command wrote them, the cut's
    frame checked against the whole lists' stored table (part 5.10's)."""
    from idtrack_reproducibility.experiments.uc_lists import shared_references_cut as SC

    files = _files()
    with open(files["frame.json"], encoding="utf-8") as fh:
        meta = json.load(fh)
    whole = read_tsv(REPOSITORY / "results/paper/after/shared_references.tsv")
    scored = {r["content"]: int(r["scored"]) for r in whole if r["route"] == "exact_target"}
    want = dict(references=len(scored), scored_whole=sum(scored.values()),
                rows_drawn=sum(min(v, SC.N) for v in scored.values()))
    got = {k: meta[k] for k in want}
    if got != want:
        raise ValueError(f"the cut's frame ({got}) is not the whole lists' table ({want})")
    out = {}
    for rel in STORED:
        with open(files[rel], encoding="utf-8") as fh:
            out[rel] = fh.read()
    return out


def rows() -> list[Row]:
    pooled = read_tsv(REPOSITORY / POOLED)
    refs = read_tsv(REPOSITORY / REFERENCES)
    dating = read_tsv(REPOSITORY / DATING)
    out = []
    for org, word, what in ORGANISMS:
        for route, says in ROUTES:
            def pick(which):
                return next(r for r in pooled if (r["answers_from"], r["organism"], r["half"], r["route"],
                                                  r["rows"]) == (which, org, "both", route, "scored"))
            p, w = pick("cut"), pick("whole")
            base = (f"the census's shared references of {what} cut to at most 2,000 of their scored rows drawn by a "
                    f"seed ({p['references']} references, both halves), the IDs hidden, each row judged by its own "
                    f"gene ID followed through Ensembl's gene history and then its events of transcripts and "
                    f"translations, read by {says} on the cut list")
            for o, name, words in OUTCOMES:
                out.append(count(PART, ROW, f"after.uc_lists.shared_references_cut.{word}.{route}.{name}", EXPERIMENT,
                                 "both", int(p[o]), int(p["n"]), f"{base}: the rows {words}", POOLED))
                v, lo, hi = p[f"{o}_weighted"], p[f"{o}_weighted_lo"], p[f"{o}_weighted_hi"]
                out.append(row(PART, ROW, f"after.uc_lists.shared_references_cut.{word}.{route}.{name}_weighted",
                               EXPERIMENT, "both", "share", float(v),
                               f"{base}: the share of rows {words}, the mean of the references' shares weighted by "
                               "the series that carry each", POOLED,
                               low=float(lo) if lo != "" else None, high=float(hi) if hi != "" else None,
                               interval="bootstrap over references" if lo != "" else ""))
            out.append(count(PART, ROW, f"after.uc_lists.shared_references_cut.{word}.{route}.right_whole",
                             EXPERIMENT, "both", int(w["right"]), int(w["n"]),
                             f"the same rows drawn of the census's shared references of {what}, read by {says} on "
                             "the whole list (its stored answers): the rows on the row's own gene", POOLED))
            mine = [r for r in refs if r["answers_from"] == "cut" and r["route"] == route
                    and (org == "both" or r["organism"] == org)]
            out.append(count(PART, ROW, f"after.uc_lists.shared_references_cut.{word}.{route}.differ", EXPERIMENT,
                             "both", sum(int(r["answers_differ"]) for r in mine), sum(int(r["rows"]) for r in mine),
                             f"the rows drawn of the census's shared references of {what}: those {says} answers "
                             "otherwise on the cut list than on the whole list", REFERENCES))
    cut = [r for r in refs if r["answers_from"] == "cut" and r["route"] == "exact_target"]
    out.append(count(PART, ROW, "after.uc_lists.shared_references_cut.references", EXPERIMENT, "both", len(cut),
                     len(cut), "the tested shared references of the census, each cut to at most 2,000 of its scored "
                     "rows drawn by a seed", REFERENCES))
    out.append(count(PART, ROW, "after.uc_lists.shared_references_cut.rows_drawn", EXPERIMENT, "both",
                     sum(int(r["rows"]) for r in cut), sum(int(r["rows"]) for r in cut),
                     "the rows of the cut lists of the tested shared references", REFERENCES))
    for rel, words in RELATION_WORDS.items():
        out.append(count(PART, ROW, f"after.uc_lists.shared_references_cut.dating.{rel}", EXPERIMENT, "both",
                         sum(1 for d in dating if d["relation"] == rel), len(dating),
                         f"the cut lists of the tested shared references, dated by IDTrack from their names alone: "
                         f"those {words}", DATING))
    out.append(count(PART, ROW, "after.uc_lists.shared_references_cut.dating.holds_r_star", EXPERIMENT, "both",
                     sum(int(d["cut_holds_r_star"]) for d in dating), len(dating),
                     "the cut lists of the tested shared references, dated by IDTrack from their names alone: those "
                     "whose release or range holds the newest release of the band the census dates the whole list "
                     "to by its gene ids", DATING))
    return out
