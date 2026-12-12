"""Part 5.1 of the table of analyses made after the opening: the census and the opening example (experiment `survey`).

- 1.1: of the rows of the older list of the opening instance that meet no row of the newer list by name, those whose
  name is a placeholder by the survey's own rule (`survey.pairs.placeholder`: an identifier of the gene itself, a
  sequence accession with its version, a clone-based name, `LOC` and a number, `Gm` and a number, a RIKEN clone name);
- 1.2: of the stated lists that both published guessers were run on, those whose band by overlap holds the stated
  release (the survey's table of the guessers' answers, both halves, every organism);
- 1.3: of the series that state a release and have a dated whole list, those contradicted, in three forms: a stated
  release outside the band of one of its lists (the survey's blind check, one row per series); none of its stated
  releases inside the band of any of its lists; one of its lists whose band holds none of its stated releases. Each
  with Wilson's interval over series (`survey.analysis.wilson`).
"""

from __future__ import annotations

import collections
import json

from idtrack_reproducibility.paper.after.common import REPOSITORY, data_root, row, share

PART = "5.1"
EXPERIMENT = "survey"
CASES = "src/idtrack_reproducibility/paper/cases_fig1.json"
ANALYSIS = "results/experiments/survey/records/census/analysis_idtrack-0.2.0.json"
RECORDS = "experiments/survey/records/census"


def instance() -> list:
    """Row 1.1 (the opening instance is a case of the open half)."""
    from idtrack_reproducibility.experiments.survey import pairs as PA
    from idtrack_reproducibility.paper import cases

    with open(REPOSITORY / CASES, encoding="utf-8") as fh:
        files = [entry["file"] for entry in json.load(fh)["page"]["lists"]]
    older, newer = (cases._rows(data_root() / f) for f in files)
    names = {r[1] for r in newer}
    unmet = [r for r in older if r[1] not in names]
    k = sum(PA.placeholder(r[1]) for r in unmet)
    return [row(PART, "1.1", "after.survey.instance_unmet_placeholders", EXPERIMENT, "open", "count", k,
                "of the rows of the older list of the opening instance that meet no row of the newer list by name, "
                "those whose name is a placeholder by the survey's rule (an identifier of the gene itself, a sequence "
                "accession with its version, a clone-based name, LOC and a number, Gm and a number, a RIKEN clone "
                "name)", f"{CASES}; {files[0]}; {files[1]}", k=k, n=len(unmet))]


def overlap_held() -> list:
    """Row 1.2, read from the survey's stored analysis."""
    with open(REPOSITORY / ANALYSIS, encoding="utf-8") as fh:
        common = json.load(fh)["guessers_common_by_half"]["both"]["all_organisms"]["common"]["all"]
    held = common["overlap"]["stated_in_answer_set"]
    return [row(PART, "1.2", "after.survey.lists_held_by_overlap", EXPERIMENT, "both", "count", held["k"],
                "of the stated lists both published guessers were run on (both halves, every organism), those whose "
                "band by overlap holds the stated release",
                f"{ANALYSIS}: guessers_common_by_half.both.all_organisms.common.all.overlap.stated_in_answer_set",
                k=held["k"], n=held["n"])]


def blind_checks() -> list[dict]:
    """The survey's blind check, one row per whole list and stated release (`survey.analysis.part_front`): the
    series, the list and whether the list's band holds the release (or, for a release stated with the older assembly,
    release 75)."""
    from idtrack_reproducibility.experiments import bands as B
    from idtrack_reproducibility.experiments.survey import analysis as AN

    series_by = AN.last_by(AN.rows("series.jsonl"), "accession")
    stated_by = AN.last_by(AN.rows("stated.jsonl"), "accession")
    ov = [d for d in AN.overlap_datings() if d["series"] in series_by and AN.whole(d) and not AN.grch37_frozen(d)]
    out = []
    for d in ov:
        stx = stated_by.get(d["series"]) or {}
        rel = AN.stated_releases_of(stx, d["organism"]) if stx.get("stated") else {}
        band = AN.list_band(d)
        for r, ev in rel.items():
            r = int(r)
            if r > AN.MAX_RELEASE or not band:
                continue
            g37 = any(AN.GRCH37.search(e["text"]) for e in ev)
            out.append(dict(series=d["series"], list=d["list"], held=B.holds(band, r) or (g37 and B.holds(band, 75))))
    return out


def contradicted() -> list:
    """Row 1.3: each form's count of series over the series checked, with Wilson's interval over series."""
    from idtrack_reproducibility.experiments.survey import analysis as AN

    by = collections.defaultdict(list)
    for c in blind_checks():
        by[c["series"]].append(c)
    n = len(by)

    def lists_of(checks):
        out = collections.defaultdict(list)
        for c in checks:
            out[c["list"]].append(c["held"])
        return out.values()

    forms = (
        ("after.survey.series_contradicted", lambda cs: not all(c["held"] for c in cs),
         "of the series that state a release and have a dated whole list, those with a stated release outside the "
         "band by overlap of one of their lists (a series counted once)"),
        ("after.survey.series_contradicted_by_every_list", lambda cs: not any(c["held"] for c in cs),
         "of the same series, those none of whose stated releases lies in the band by overlap of any of their "
         "lists"),
        ("after.survey.series_with_a_list_holding_none", lambda cs: any(not any(h) for h in lists_of(cs)),
         "of the same series, those with a list whose band by overlap holds none of the releases the series states"),
    )
    source = f"{RECORDS}/series.jsonl; {RECORDS}/stated.jsonl; {RECORDS}/readings.jsonl; {RECORDS}/overlap.jsonl"
    out = []
    for name, test, definition in forms:
        k = sum(1 for cs in by.values() if test(cs))
        w = AN.wilson(k, n)
        out.append(row(PART, "1.3", name, EXPERIMENT, "both", "share", share(k, n), definition + "; every series of "
                       "the census, those seen before the freeze included", source, k=k, n=n, low=w["lo"],
                       high=w["hi"], interval="wilson"))
    return out


def rows() -> list:
    """Every row of part 5.1."""
    return instance() + overlap_held() + contradicted()
