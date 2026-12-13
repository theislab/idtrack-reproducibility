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
- 1.4: GEO's SuperSeries (a series that groups other series, its SubSeries, whose samples it lists again) in the
  census, read from the head of each series' SOFT file in the survey's store (`!Series_relation = SuperSeries of: ...`
  and `SubSeries of: ...`): of the universe's series, those that are SuperSeries; of the dated series (whose
  annotation the census dates: `survey.series_dated`), those that are SuperSeries and those that are SubSeries of a
  dated SuperSeries; and the census's headline, the median age in months of the annotation of a dated series on the
  day it was submitted (`survey.age_median_months`, by the census's own function `survey.analysis.part_age`), over
  every dated series and without the SuperSeries.
"""

from __future__ import annotations

import collections
import json
import re
import zlib

from idtrack_reproducibility.paper.after.common import REPOSITORY, count, data_root, row, share

PART = "5.1"
EXPERIMENT = "survey"
CASES = "src/idtrack_reproducibility/paper/cases_fig1.json"
ANALYSIS = "results/experiments/survey/records/census/analysis_idtrack-0.2.0.json"
RECORDS = "experiments/survey/records/census"
UNIVERSE = "universe_2026-11-30.jsonl"
SOFT_CHUNK = 1 << 14
"""The bytes read at a time of a SOFT file, until its series block, which stands at its head, ends."""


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


_RELATION = re.compile(r"^!Series_relation\s*=\s*(SuperSeries of|SubSeries of)\s*:\s*(GSE\d+)", re.IGNORECASE)


def _series_block(path: str) -> list[str]:
    """The lines of the series block of a stored SOFT file (`^SERIES` to the next entity), read in chunks of
    `SOFT_CHUNK` bytes until the block ends; a gzipped file (whole, or the first bytes the census fetched) is
    decompressed as far as its bytes go."""
    lines, rest, started, unzip = [], "", False, None
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(SOFT_CHUNK)
            if unzip is None:
                unzip = zlib.decompressobj(16 + zlib.MAX_WBITS) if chunk[:2] == b"\x1f\x8b" else False
            if unzip:
                try:
                    chunk = unzip.decompress(chunk)
                except zlib.error:
                    return lines
            parts = (rest + chunk.decode("utf-8", "replace")).split("\n")
            rest = parts.pop() if chunk else ""
            for line in parts:
                if line.startswith("^"):
                    if started:
                        return lines
                    started = line.startswith("^SERIES")
                elif started:
                    lines.append(line)
            if not chunk:
                return lines


def relations() -> tuple[int, dict[str, set], dict[str, set]]:
    """The universe's series count, and its SuperSeries and SubSeries ({series: the series it names}), read from the
    series block of each series' SOFT file in the survey's store (`_series_block`; the whole file where the store
    holds it, else the first bytes the census fetched)."""
    from idtrack_reproducibility.experiments.survey import census as CE
    from idtrack_reproducibility.experiments.survey import pilot as P
    from idtrack_reproducibility.experiments.survey import store as S

    store = S.Store()
    universe = sorted({u["accession"] for u in CE.F.read_jsonl(f"{S.records_root()}/{UNIVERSE}")})
    sup, sub = {}, {}
    for acc in universe:
        name = f"{acc}/{acc}_family.soft.gz"
        name = name if store.has(name) else P.soft_name(acc)
        if not store.has(name):
            continue
        named = {"superseries": set(), "subseries": set()}
        for line in _series_block(store.path(store.by_name[name]["file"])):
            m = _RELATION.match(line)
            if m:
                named[m.group(1).split()[0].lower()].add(m.group(2))
        if named["superseries"]:
            sup[acc] = named["superseries"]
        if named["subseries"]:
            sub[acc] = named["subseries"]
    return len(universe), sup, sub


def superseries() -> list:
    """Row 1.4: the SuperSeries of the census and its headline without them (every series, both halves)."""
    from idtrack_reproducibility.experiments import spine
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import steps as ST

    n_universe, sup, sub = relations()
    series_by = AN.last_by(AN.rows("series.jsonl"), "accession")
    stated_by = AN.last_by(AN.rows("stated.jsonl"), "accession")
    ov = [d for d in AN.overlap_datings() if d["series"] in series_by and AN.whole(d) and not AN.grch37_frozen(d)]
    srel = AN.series_releases(ov)
    dates = ST.RELEASE_DATES.format(idtrack_package=spine.idtrack_package())
    with open(dates, encoding="utf-8") as fh:
        rdates = {r["release"]: (r["year"], r["month"]) for r in json.load(fh)["releases"]}
    dated = {acc for acc, _ in srel}
    dated_sup = dated & set(sup)
    dated_sub = {acc for acc in dated & set(sub) if sub[acc] & dated_sup}
    without = AN.part_age({k: v for k, v in srel.items() if k[0] not in sup}, series_by, stated_by, rdates,
                          None)[0]["to_submission"]
    soft = f"the survey's store: <series>/<series>_family.soft.gz (or its first bytes); {RECORDS}/{UNIVERSE}"
    census = f"{RECORDS}/series.jsonl; {RECORDS}/stated.jsonl; {RECORDS}/overlap.jsonl; {dates.rsplit('/', 2)[-2]}/" \
             f"{dates.rsplit('/', 1)[-1]} (IDTrack's)"
    return [
        count(PART, "1.4", "after.survey.superseries.universe", EXPERIMENT, "both", len(sup), n_universe,
              "of the census's universe of series, those that are a SuperSeries of GEO (the series block of their SOFT "
              "file names a series it is the SuperSeries of)", soft),
        count(PART, "1.4", "after.survey.superseries.dated", EXPERIMENT, "both", len(dated_sup), len(dated),
              "of the dated series (a whole list dated by overlap, the census's headline population), those that are "
              "a SuperSeries", f"{soft}; {census}"),
        count(PART, "1.4", "after.survey.superseries.dated_subseries", EXPERIMENT, "both", len(dated_sub),
              len(dated), "of the dated series, those that are a SubSeries of a dated SuperSeries (whose lists the "
              "SuperSeries may hold again)", f"{soft}; {census}"),
        row(PART, "1.4", "after.survey.superseries.age_median_months_without", EXPERIMENT, "both", "months",
            without["median"], "the census's headline, the median age in months of the annotation of a dated series "
            "on the day it was submitted (survey.age_median_months, by survey.analysis.part_age), over the dated "
            "series that are no SuperSeries; a series dated in several organisms gives a row in each, and the "
            "interval is the bootstrap over series", f"{soft}; {census}", n=without["series"], low=without["lo"],
            high=without["hi"], interval="bootstrap over series"),
    ]


def rows() -> list:
    """Every row of part 5.1."""
    return instance() + overlap_held() + contradicted() + superseries()
