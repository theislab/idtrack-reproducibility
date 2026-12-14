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
- 1.5: the opening instance's record (`instance_<series>.json`, the series of `experiments/survey/case.py`): of the
  largest fold differences between its two samples that are one gene under two names, those whose name is no
  placeholder by the survey's rule, those that name a gene of ATP synthase (a gene whose HGNC gene group names ATP
  synthase, read by the row's gene id from the stored HGNC table) and those genes, and the molecules and molecules per
  million of the least expressed (on the sample that holds it); of the largest differences that keep at least half
  their difference joined by gene id, those that are and are not one gene under two names; and the older list's rows
  of the open half joined to the newer list by name (on another gene's row, without a partner) and by gene id.
- 1.6: the census's stored analysis (`analysis_idtrack-0.2.0.json`): the series that state a release, as a share;
  the median age of 2020; the dated lists on the vendor's newest reference of their day, on an older one and on none,
  with the median age of the last two; the contradicted lists that their deposits name as a vendor's package and
  those of them whose reference gives the release the dating gives; the stated lists whose band holds the statement
  and is one release wide; the agreement of the dating with a statement that names a vendor's reference and with any
  other statement. Each with the interval the census stores (Wilson's over series, or its bootstrap over series).
  And the arbiter computed again from the survey's records by the census's own functions, checked against its stored
  counts: the arbitrated lists whose reference gives the release the deposit states, another release, or none.
- 1.7: two dated series of one organism taken at random (the unmixed dated series of the census's first figure,
  `figure1_series.tsv`, each at its release, the newest of its band): the probability that they are of different
  releases; the three commonest pairs of different releases with their probability; and what a join of two such
  series' lists loses, from the stored joins between releases' lists (experiment `joins`, the older release's list
  joined to the newer's: all genes of the vendor's filter, and the named protein-coding genes of the whole list) by
  name and by gene id, with the genes a join by name puts in another gene's row; for human, where the pooled
  datasets hold the pair, the same from their pair table (experiment `integration`, the mean over the pairs of datasets
  of those two releases). And the expectation over every pair of two series, weighted by the census (a pair of one
  release loses nothing), and over the pairs of different releases, with the share of pairs the stored joins cover.
  Intervals: a bootstrap over series (`SERIES_REPS` resamples, seed `SERIES_SEED`).
- 1.8: the opening instance's names that are one gene under two names with every gene id of the open half: those
  IDTrack, reading the names alone, reads as one gene, and the genes they name.
- 1.9: the census's stored analysis: the median age at submission by the year a series became public, with its
  series; and the census's table of series: the last day on which one became public.
"""

from __future__ import annotations

import collections
import json
import re
import zlib

from idtrack_reproducibility.experiments.survey import case as CASE
from idtrack_reproducibility.paper.after.common import REPOSITORY, count, data_root, iter_tsv, read_tsv, row, share
from idtrack_reproducibility.paper.sources import LABEL

PART = "5.1"
EXPERIMENT = "survey"
CASES = "src/idtrack_reproducibility/paper/cases_fig1.json"
ANALYSIS = "results/experiments/survey/records/census/analysis_idtrack-0.2.0.json"
RECORDS = "experiments/survey/records/census"
UNIVERSE = "universe_2026-11-30.jsonl"
INSTANCE = f"results/experiments/survey/records/census/instance_{CASE.SERIES}.json"
"""The opening instance's record, relative to the repository."""
HGNC = "truth/homo_sapiens/hgnc/hgnc_complete_set.txt"
"""HGNC's table of approved human genes (its gene groups by Ensembl gene id), relative to the data root."""
ATP_SYNTHASE = "ATP synthase"
"""Row 1.5: a gene of ATP synthase is one whose HGNC gene group holds these words."""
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


def _hgnc_groups() -> dict[str, str]:
    """{Ensembl gene id: its HGNC gene groups} of the stored HGNC table."""
    import csv

    with open(data_root() / HGNC, encoding="utf-8", newline="") as fh:
        return {r["ensembl_gene_id"]: r["gene_group"] for r in csv.DictReader(fh, delimiter="\t")
                if r["ensembl_gene_id"]}


def opening() -> list:
    """Row 1.5 (the opening instance is a case of the open half; its record's whole lists are split by the fold of
    each row's gene id)."""
    from idtrack_reproducibility.experiments.survey import pairs as PA

    with open(REPOSITORY / INSTANCE, encoding="utf-8") as fh:
        inst = json.load(fh)
    top = inst["measures"]["log2_ratio"]["top"]
    same = {n: d for n, d in top.items() if d["one_gene_two_names"]}
    groups = _hgnc_groups()

    def genes(d):
        return set(d["ids"]["older"]) | set(d["ids"]["newer"])

    atp = {n: d for n, d in same.items() if any(ATP_SYNTHASE in groups.get(g, "") for g in genes(d))}
    atp_genes = set().union(*(genes(d) for d in atp.values())) if atp else set()
    all_genes = set().union(*(genes(d) for d in same.values())) if same else set()
    least = min(same.values(), key=lambda d: max(d["molecules"].values()))
    side = max(least["molecules"], key=lambda k: least["molecules"][k])
    pop = ("of the largest fold differences between the two samples of the opening instance (a join by name), those "
           "that are one gene under two names")
    src = INSTANCE
    named = sum(not PA.placeholder(n) for n in same)
    out = [count(PART, "1.5", "after.survey.instance_same_gene_named", EXPERIMENT, "open", named, len(same),
                 f"{pop}: those whose name is no placeholder by the survey's rule", src),
           count(PART, "1.5", "after.survey.instance_same_gene_atp_synthase_names", EXPERIMENT, "open", len(atp),
                 len(same), f"{pop}: those that name a gene whose HGNC gene group names {ATP_SYNTHASE}", f"{src}; {HGNC}"),
           count(PART, "1.5", "after.survey.instance_same_gene_atp_synthase_genes", EXPERIMENT, "open", len(atp_genes),
                 len(all_genes), f"{pop}: the genes they name whose HGNC gene group names {ATP_SYNTHASE}, of the genes "
                 "they name", f"{src}; {HGNC}"),
           row(PART, "1.5", "after.survey.instance_same_gene_least_molecules", EXPERIMENT, "open", "count",
               int(least["molecules"][side]), f"{pop}: the molecules of the least expressed of them, on the sample that "
               "holds it", src),
           row(PART, "1.5", "after.survey.instance_same_gene_least_per_million", EXPERIMENT, "open", "count",
               least["per_million"][side], f"{pop}: the molecules per million of the least expressed of them, on the "
               "sample that holds it", src)]
    remain = [d for d in top.values() if d["remains_by_id"]]
    for name, test, words in (("other", lambda d: not d["one_gene_two_names"], "not one gene under two names"),
                              ("renamed", lambda d: d["one_gene_two_names"], "one gene under two names")):
        k = sum(1 for d in remain if test(d))
        out.append(count(PART, "1.5", f"after.survey.instance_remain_by_id.{name}", EXPERIMENT, "open", k, len(remain),
                         "of the largest fold differences between the two samples of the opening instance, those that "
                         f"keep at least half their difference joined by gene id: those {words}", src))
    whole = inst["whole_lists"]["older_to_newer"]
    n = sum(whole["by_id"][k]["open"] for k in ("meet", "no_partner"))
    for name, cell, words in (("by_name_another", ("by_name", "meet_on_another_genes_row"),
                               "joined by name, on a row of the newer list that carries another gene id"),
                              ("by_name_no_partner", ("by_name", "no_partner"),
                               "joined by name, without a partner in the newer list"),
                              ("by_id_meet", ("by_id", "meet"), "joined by gene id, met by the row of their own id")):
        k = whole[cell[0]][cell[1]]["open"]
        out.append(count(PART, "1.5", f"after.survey.instance_open.{name}", EXPERIMENT, "open", k, n,
                         f"the rows of the older list of the opening instance whose gene id is of the open half: those "
                         f"{words}", f"{src}: whole_lists.older_to_newer"))
    return out


def census() -> list:
    """Row 1.6, read from the census's stored analysis."""
    with open(REPOSITORY / ANALYSIS, encoding="utf-8") as fh:
        a = json.load(fh)
    out = []
    st = a["front"]["statements"]["states_release"]["all"]
    out.append(row(PART, "1.6", "after.survey.states_release_share", EXPERIMENT, "both", "share",
                   share(st["k"], st["n"]), "of the census's series, those that state the release of their gene "
                   "list", f"{ANALYSIS}: front.statements.states_release.all", k=st["k"], n=st["n"], low=st["lo"],
                   high=st["hi"], interval="wilson"))
    y = a["age"]["to_submission_by_year"]["2020"]
    out.append(row(PART, "1.6", "after.survey.age_by_year.2020", EXPERIMENT, "both", "months", y["median"],
                   "the dated series submitted in 2020: the median age in months of their gene list on the day of "
                   "submission", f"{ANALYSIS}: age.to_submission_by_year.2020", n=y["series"], low=y["lo"],
                   high=y["hi"], interval="bootstrap over series"))
    lag = a["age"]["vendor_lag"]
    pop = ("the dated series of the census, one per series and organism, for which the vendor had published a "
           "reference by the day the series became public")
    for name, words in (("at_newest_vendor", "on the vendor's newest reference of the day the series became public"),
                        ("at_older_vendor", "on an older reference of the vendor"),
                        ("not_vendor", "on none of the vendor's references")):
        c = lag[name]
        out.append(row(PART, "1.6", f"after.survey.vendor_lag.{name}", EXPERIMENT, "both", "share",
                       share(c["k"], c["n"]), f"{pop}: those {words}", f"{ANALYSIS}: age.vendor_lag.{name}", k=c["k"],
                       n=c["n"], low=c["lo"], high=c["hi"], interval="bootstrap over series"))
    for name, words in (("age_at_older", "on an older reference of the vendor"),
                        ("age_not_vendor", "on none of the vendor's references")):
        c = lag[name]
        median = int(c["median"]) if float(c["median"]).is_integer() else c["median"]
        out.append(row(PART, "1.6", f"after.survey.vendor_lag.{name}", EXPERIMENT, "both", "months", median,
                       f"{pop}, those {words}: the median age in months of the release of their list on the day "
                       "the series became public", f"{ANALYSIS}: age.vendor_lag.{name}", n=c["n"], low=c["lo"], high=c["hi"],
                       interval="bootstrap over series"))
    arb = a["front"]["arbiter"]
    out.append(count(PART, "1.6", "after.survey.arbiter.vendor_named", EXPERIMENT, "both",
                     arb["with_a_vendor_named_reference"], arb["contradicted_lists"], "of the stated lists whose band "
                     "by overlap does not hold the stated release, those whose gene ids are a shared reference that "
                     "deposits name as a vendor's package", f"{ANALYSIS}: front.arbiter"))
    out.append(count(PART, "1.6", "after.survey.arbiter.agrees", EXPERIMENT, "both",
                     arb["arbiter_agrees_with_the_dating"], arb["with_a_vendor_named_reference"], "of those, the lists "
                     "whose reference, by the release its vendor's name gives, is of a release the list's band holds",
                     f"{ANALYSIS}: front.arbiter"))
    blind = a["front"]["blind_check"]["all"]
    one_wide = blind["width_of_hits"]["1"]
    out.append(count(PART, "1.6", "after.survey.blind_check.held_width_one", EXPERIMENT, "both", one_wide,
                     blind["lists_held"]["k"], "of the stated lists whose band by overlap holds the stated release, "
                     "those whose band is one release wide", f"{ANALYSIS}: front.blind_check.all"))
    for name, words in (("vendor_references", "that name a vendor's reference"),
                        ("other_references", "that state a release otherwise")):
        c = a["validation_overlap"][name]["lists_held"]
        out.append(row(PART, "1.6", f"after.survey.validation.{name}", EXPERIMENT, "both", "share",
                       share(c["k"], c["n"]), f"of the stated lists of statements {words}, those whose band by "
                       "overlap holds the stated release", f"{ANALYSIS}: validation_overlap.{name}.lists_held",
                       k=c["k"], n=c["n"], low=c["lo"], high=c["hi"], interval="bootstrap over series"))
    return out


def arbiter() -> list:
    """Row 1.6, the arbiter's other lists: the census's arbiter (`survey.analysis.part_front`) computed again from the
    survey's records by its own functions, each contradicted list whose gene ids are a shared reference that deposits
    name as a vendor's package classed by the release that name gives (`survey.stated.releases_of` of the name most
    deposits give the reference): one the list's band holds (the arbiter agrees with the dating, checked against the
    stored count), the release the list's deposit states, another release, or none. The stored counts of contradicted
    and arbitrated lists are checked too."""
    from idtrack_reproducibility.experiments import bands as B
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import pairs as PA

    series_by = AN.last_by(AN.rows("series.jsonl"), "accession")
    stated_by = AN.last_by(AN.rows("stated.jsonl"), "accession")
    ov = [d for d in AN.overlap_datings() if d["series"] in series_by and AN.whole(d) and not AN.grch37_frozen(d)]
    _, key_series, _ = AN.part_coverage(ov, AN.series_releases(ov), stated_by)
    named = {}
    for k, ser in key_series.items():
        if len(ser) >= PA.SHARED:
            named[k] = collections.Counter(
                e["text"] for a in ser for rl in ((stated_by.get(a) or {}).get("releases") or {}).values()
                for ev in rl.values() for e in ev[:1] if e["pattern"] in AN.REFERENCE_PATTERNS).most_common(1)
    misses = []
    for d in ov:
        stx = stated_by.get(d["series"]) or {}
        band = AN.list_band(d)
        for r, ev in (AN.stated_releases_of(stx, d["organism"]) if stx.get("stated") else {}).items():
            r = int(r)
            if r > AN.MAX_RELEASE or not band:
                continue
            g37 = any(AN.GRCH37.search(e["text"]) for e in ev)
            if not (B.holds(band, r) or (g37 and B.holds(band, 75))):
                misses.append((d, r, band))
    org_of = {d["list"]: d["organism"] for d in ov}  # as the census reads a list's organism and band
    band_of = {}
    for d in ov:
        band_of.setdefault(d["list"], AN.list_band(d))
    classes = collections.Counter()
    for d, stated, _ in misses:
        name = named.get(AN.idset_key(d))
        if not name:
            continue
        org, band = org_of[d["list"]], band_of[d["list"]]
        gives = set()
        for name_, groups, _hit in AN.ST.matches(name[0][0]):
            r = AN.ST.releases_of(name_, groups, [org]).get(org)
            gives.update(r if isinstance(r, list) else ([r] if r else []))
        classes["agrees" if any(B.holds(band, x) for x in gives) else "stated" if stated in gives
                else "another" if gives else "none"] += 1
    with open(REPOSITORY / ANALYSIS, encoding="utf-8") as fh:
        stored = json.load(fh)["front"]["arbiter"]
    arbitrated = sum(classes.values())
    if (len(misses), arbitrated, classes["agrees"]) != (stored["contradicted_lists"],
                                                        stored["with_a_vendor_named_reference"],
                                                        stored["arbiter_agrees_with_the_dating"]):
        raise ValueError(f"the arbiter computed again ({len(misses)}, {arbitrated}, {classes['agrees']}) is not the "
                         "stored one")
    src = (f"{RECORDS}/series.jsonl; {RECORDS}/stated.jsonl; {RECORDS}/readings.jsonl; {RECORDS}/overlap.jsonl; "
           f"{ANALYSIS}: front.arbiter")
    pop = ("of the contradicted lists whose gene ids are a shared reference that deposits name as a vendor's package, "
           "those whose reference, by the release the name most deposits give it implies,")
    return [count(PART, "1.6", f"after.survey.arbiter.gives_{name}", EXPERIMENT, "both", classes[name], arbitrated,
                  f"{pop} {words}", src)
            for name, words in (("stated", "is of the release the list's deposit states, which the list's band does "
                                           "not hold"),
                                ("another", "is of a release neither the list's band holds nor its deposit states"),
                                ("none", "is of no release"))]


SERIES_TABLE = "results/experiments/survey/records/census/figure1_series.tsv"
"""The census's table of dated series: each series and organism with its release and whether its lists mix bands."""
JOINS = "results/experiments/joins/{organism}/" + LABEL + "/pairs.tsv.gz"
"""The stored joins between the lists of two releases (experiment `joins`), by organism."""
POOL_PAIRS = f"results/experiments/integration/scored_{LABEL}/pairs.tsv"
"""The pair table of the pooled datasets (experiment `integration`, human)."""
SERIES_ORGANISMS = (("homo_sapiens", "human"), ("mus_musculus", "mouse"))
SERIES_COMMONEST = ("commonest", "second commonest", "third commonest")
"""Row 1.7: the commonest pairs of different releases given, per organism, in words by rank."""
SERIES_REPS = 2000
SERIES_SEED = 20261203
"""Row 1.7: the bootstrap over series, its resamples and seed (the census's seed, `survey.analysis.SEED`)."""
JOIN_LISTS = (("all", "vendor", "all", "all:all", "the genes of the vendor's filter of the older release's list"),
              ("pc", "all", "protein_coding", "names:named",
               "the named protein-coding genes of the older release's list"))
"""Row 1.7: the genes counted, as `joins` stores them: (tag, list, gene set, stratum, words)."""
JOIN_ROUTES = (("name", "symbol", "a join by name"), ("id", "id", "a join by gene id"))


def _joins_lost(organism: str) -> dict:
    """{(older, newer, tag, route): (genes lost, genes of the list, genes put in another gene's row)} of the stored
    joins: a gene lost is one of the classes `lost_*` (`joins`' rule)."""
    out = {}
    lists = {(lst, gs, st): tag for tag, lst, gs, st, _ in JOIN_LISTS}
    routes = {r: tag for tag, r, _ in JOIN_ROUTES}
    for r in iter_tsv(REPOSITORY / JOINS.format(organism=organism)):
        tag = lists.get((r["list"], r["gene_set"], r["stratum"]))
        if tag and r["route"] in routes:
            lost = sum(int(v) for c, v in r.items() if c.startswith("lost_"))
            out[(int(r["r1"]), int(r["r2"]), tag, routes[r["route"]])] = (lost, int(r["genes"]), int(r["harm"]))
    return out


def pair_probabilities(counts):
    """For series counted per release (`counts`, an array), the probability of each unordered pair of releases a < b
    when two distinct series are drawn (an upper-triangular matrix; the diagonal is zero)."""
    import numpy as np

    n = counts.sum()
    p = np.outer(counts, counts) / (n * (n - 1))
    return 2 * np.triu(p, 1)


def series_pairs() -> list:
    """Row 1.7 (module docstring)."""
    import numpy as np

    table = read_tsv(REPOSITORY / SERIES_TABLE)
    pool = {}
    for r in read_tsv(REPOSITORY / POOL_PAIRS):
        a, b = sorted((int(r["release_a"]), int(r["release_b"])))
        pool.setdefault((a, b, r["route"]), []).append(r)
    out = []
    for organism, word in SERIES_ORGANISMS:
        rel = np.array([int(x["release"]) for x in table if x["organism"] == organism and x["mixed"] == "False"
                        and x["release"]])
        releases = sorted(set(rel.tolist()))
        at = {r: i for i, r in enumerate(releases)}
        joins = _joins_lost(organism)
        size = len(releases)
        lost = {(tag, route): np.zeros((size, size)) for tag, *_ in JOIN_LISTS for route, *_ in JOIN_ROUTES}
        another = np.zeros((size, size))
        covered = np.zeros((size, size))
        for a in releases:
            for b in releases:
                if a < b and all((a, b, t, r) in joins for t, r in lost):
                    covered[at[a], at[b]] = 1
                    for (t, r), m in lost.items():
                        m[at[a], at[b]] = joins[(a, b, t, r)][0]
                    another[at[a], at[b]] = joins[(a, b, "all", "name")][2]
        index = np.array([at[r] for r in rel.tolist()])

        def measures(counts):
            p = pair_probabilities(counts)
            differ = p.sum()
            m = {"differ": differ, "covered": (p * covered).sum() / differ}
            for (t, r), x in lost.items():
                m[f"expected.{r}_lost_{t}"] = (p * x).sum()
                m[f"expected_differing.{r}_lost_{t}"] = (p * x).sum() / differ
            m["expected.name_another_all"] = (p * another).sum()
            m["expected_differing.name_another_all"] = (p * another).sum() / differ
            return m

        counts = np.bincount(index, minlength=size).astype(float)
        est = measures(counts)
        rng = np.random.default_rng(SERIES_SEED)
        draws = [measures(np.bincount(rng.choice(index, len(index)), minlength=size).astype(float))
                 for _ in range(SERIES_REPS)]
        ends = {k: np.quantile([d[k] for d in draws], [0.025, 0.975]) for k in est}
        stem = f"after.survey.series_pairs.{word}"
        pop = (f"two distinct {word} series drawn at random from the census's unmixed dated series ({len(rel)}, each "
               "at its release, the newest of its band)")
        src = f"{SERIES_TABLE}; {JOINS.format(organism=organism)}"
        boot = "bootstrap over series"
        lo, hi = ends["differ"]
        out.append(row(PART, "1.7", f"{stem}.differ", EXPERIMENT, "both", "share", est["differ"],
                       f"{pop}: the probability that they are of different releases", SERIES_TABLE, n=len(rel), low=lo,
                       high=hi, interval=boot))
        lo, hi = ends["covered"]
        out.append(row(PART, "1.7", f"{stem}.covered", EXPERIMENT, "both", "share", est["covered"],
                       f"{pop}, of different releases: the share of such pairs whose two releases' lists the stored "
                       "joins hold", src, n=len(rel), low=lo, high=hi, interval=boot))
        for (t, r), _ in lost.items():
            words = dict((x[0], x[4]) for x in JOIN_LISTS)[t]
            rwords = dict((x[0], x[2]) for x in JOIN_ROUTES)[r]
            for scope, swords in (("expected", "the expectation over every such pair (a pair of one release loses "
                                               "nothing)"),
                                  ("expected_differing", "the expectation over the pairs of different releases")):
                name = f"{scope}.{r}_lost_{t}"
                lo, hi = ends[name]
                out.append(row(PART, "1.7", f"{stem}.{name}", EXPERIMENT, "both", "count", est[name],
                               f"{pop}: {words} that {rwords} of the newer's list loses (the stored joins), "
                               f"{swords}", src, n=len(rel), low=lo, high=hi, interval=boot))
        for scope, swords in (("expected", "the expectation over every such pair"),
                              ("expected_differing", "the expectation over the pairs of different releases")):
            name = f"{scope}.name_another_all"
            lo, hi = ends[name]
            out.append(row(PART, "1.7", f"{stem}.{name}", EXPERIMENT, "both", "count", est[name],
                           f"{pop}: the genes of the vendor's filter of the older release's list that a join by name "
                           f"puts in another gene's row of the newer's list (the stored joins), {swords}", src,
                           n=len(rel), low=lo, high=hi, interval=boot))
        p = pair_probabilities(counts)
        ranked = sorted(((p[i, j], releases[i], releases[j]) for i in range(size) for j in range(i + 1, size)),
                        key=lambda x: (-x[0], x[1], x[2]))[:len(SERIES_COMMONEST)]
        for rank, (prob, a, b) in enumerate(ranked, 1):
            cs = f"{stem}.commonest_{rank}"
            cpop = f"{pop}, the {SERIES_COMMONEST[rank - 1]} pair of different releases"
            out.append(row(PART, "1.7", f"{cs}.releases", EXPERIMENT, "both", "text", f"{a} and {b}",
                           f"{cpop}: its two releases", SERIES_TABLE))
            out.append(row(PART, "1.7", f"{cs}.share", EXPERIMENT, "both", "share", prob,
                           f"{cpop}: the probability of drawing it", SERIES_TABLE, n=len(rel)))
            for t, *_rest in JOIN_LISTS:
                words = dict((x[0], x[4]) for x in JOIN_LISTS)[t]
                for r, _jr, rwords in JOIN_ROUTES:
                    k, n, _ = joins[(a, b, t, r)]
                    out.append(count(PART, "1.7", f"{cs}.joins.{r}_lost_{t}", EXPERIMENT, "both", k, n,
                                     f"{cpop}: of {words}, those that {rwords} of the newer release's list loses "
                                     "(the stored joins)", JOINS.format(organism=organism)))
            _, n, k = joins[(a, b, "all", "name")]
            out.append(count(PART, "1.7", f"{cs}.joins.name_another_all", EXPERIMENT, "both", k, n,
                             f"{cpop}: of the genes of the vendor's filter of the older release's list, those that a "
                             "join by name puts in another gene's row of the newer's (the stored joins)",
                             JOINS.format(organism=organism)))
            if organism != "homo_sapiens":
                continue
            for route, words, cols in (("name", "a join by name", ("lost", "lost_pc", "wrong")),
                                       ("id", "a join by gene id", ("lost", "lost_pc"))):
                got = pool.get((a, b, route))
                if not got:
                    raise ValueError(f"the pooled datasets hold no pair of releases {a} and {b}")
                for c in cols:
                    what = {"lost": "genes of the truth's shared space lost",
                            "lost_pc": "named protein-coding genes of the truth's shared space lost",
                            "wrong": "keys whose rows join two genes"}[c]
                    out.append(row(PART, "1.7", f"{cs}.pool.{route}_{c}", "integration", "open", "count",
                                   sum(float(x[c]) for x in got) / len(got),
                                   f"{cpop}: of the pooled datasets' pairs of these two releases, joined by {words}, "
                                   f"the {what}, mean over the pairs", POOL_PAIRS, n=len(got)))
    return out


def names_alone() -> list:
    """Row 1.8: the names of the opening instance's ranking (log2 ratio) that are one gene under two names and whose
    gene ids are all of the open half (the stated keys `uc_lists.instance_names_alone_pairs` and
    `..._same_gene_read`): how many IDTrack, reading the names alone, reads as one gene, and how many genes they
    name."""
    with open(REPOSITORY / INSTANCE, encoding="utf-8") as fh:
        inst = json.load(fh)
    x = inst["idtrack_names_only"]
    top = inst["measures"]["log2_ratio"]["top"]
    read = [p["name"] for p in x["pairs_read"]]
    genes = {g for n in read for g in set(top[n]["ids"]["older"]) | set(top[n]["ids"]["newer"])}
    pop = ("the names of the largest fold differences between the two samples of the opening instance that are one "
           "gene under two names and whose gene ids are all of the open half")
    n = int(x["pairs_one_gene_two_names"])
    if len(read) != n:
        raise ValueError(f"{len(read)} names read, not the {n} the record counts")
    return [count(PART, "1.8", "after.survey.instance_names_alone.read_as_one_gene", EXPERIMENT, "open",
                  int(x["pairs_read_as_one_gene"]), n, f"{pop}: those IDTrack, reading the names alone (each list at "
                  "the release it dates), reads as the gene of their other name", INSTANCE),
            row(PART, "1.8", "after.survey.instance_names_alone.genes", EXPERIMENT, "open", "count", len(genes),
                f"{pop}: the distinct genes they name", INSTANCE, n=n)]


def age_by_year() -> list:
    """Row 1.9: per year in which the census's dated series became public (`survey.analysis`: the year of a series'
    day of publication, its age counted to its day of submission), the median age in months of their gene list on
    the day of submission, with the series counted; and the last day of publication the census holds."""
    with open(REPOSITORY / ANALYSIS, encoding="utf-8") as fh:
        a = json.load(fh)
    out = []
    for year, y in sorted(a["age"]["to_submission_by_year"].items()):
        median = int(y["median"]) if float(y["median"]).is_integer() else y["median"]  # whole months, as stated
        out.append(row(PART, "1.9", f"after.survey.age_by_public_year.{year}", EXPERIMENT, "both", "months",
                       median, f"the dated series that became public in {year}: the median age in months of their "
                       "gene list on the day of their submission", f"{ANALYSIS}: age.to_submission_by_year.{year}",
                       n=y["series"], low=y["lo"], high=y["hi"], interval="bootstrap over series"))
    days = [r["pdat"] for r in iter_tsv(REPOSITORY / SERIES_TABLE) if r["pdat"]]
    last = max(days)
    pop = "the census's series, one row per series and organism"
    out.append(row(PART, "1.9", "after.survey.last_public_day", EXPERIMENT, "both", "text", last,
                   f"{pop}: the last day on which one of them became public", SERIES_TABLE, n=len(days)))
    out.append(count(PART, "1.9", "after.survey.last_public_day.series", EXPERIMENT, "both",
                     sum(d == last for d in days), len(days), f"{pop}: those that became public on that last day",
                     SERIES_TABLE))
    return out


def rows() -> list:
    """Every row of part 5.1."""
    return (instance() + overlap_held() + contradicted() + superseries() + opening() + census() + arbiter()
            + series_pairs() + names_alone() + age_by_year())
