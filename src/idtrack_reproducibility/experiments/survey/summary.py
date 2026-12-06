"""The pilot's tables, from its records alone (no network): `records/summary.json` and `records/summary.md`
(docs/experiments/survey.md, "The pilot").

Usage: python -m idtrack_reproducibility.experiments.survey.summary [--release-dates <ensembl_release_dates.json>]

Shares of the universe are weighted by stratum (a series drawn from a stratum of N series of which n were drawn stands
for N / n); counts of the pilot itself are given unweighted beside them. The age of a list on the day of deposit is the
months from the month of its band's newest release (Ensembl's release dates, the file IDTrack ships) to the month of
the series' first public date (`age_months.from_newest`); the age from the band's oldest release stands beside it
(`age_months.from_oldest`). Two lists date to one release when their bands meet (`experiments/bands.py`). The
projection of the full survey multiplies the pilot's means per series by the universe's size, at the store's rates
(survey.store.HOSTS).

**The fold** (the series accession is the unit; `experiments/fold.py`, `survey.halves`): IDTrack's dating of the
lists (`dating`: by kind the lists dated, the errors, the band widths, the share of ids not found; the lists dated by
ids and symbols both; the series dated and of them those that state a release) and its validation against the
releases deposits state (`validation`) are computed for the open half, the sealed half (the survey's series seen
before the freeze left out) and both, each with its judged series and the series left out. The open half is published
in `records/summary.json`; the sealed half (`dating`, `validation`) and both (`dating_both`, `validation_both`) lie in
`records/summary_sealed.json`, read by no table until the fold is opened (docs/reproduce.md, "The sealed half"). The
measures that use IDTrack's dating as the instrument over both halves (the newest release of each kind's bands, the
agreement within a series, the ages on the day of deposit, the newest release by year of deposit) lie in
`records/summary_dating.json`, under the same keys (`dating.*`); of the series whose lists date to more than one
release, listed with their bands, a series held out that states a release lies in `summary_sealed.json`
(`dating_within_series_disagreeing`; `survey.halves.listed`). The reach, the fetches, the reader and the statements
hold no answer of IDTrack and are published whole. The costs of the steps (seconds of the fetches, the reader, the
dating and the range trials, and the projection of the full survey's time, bytes and requests) are not numbers about
the units: they lie in `records/measures.json`, which no published table holds.

IDTrack's dating of each list is an answer per unit, so it is published by the series' half
(`write_series_datings`): `records/series_datings_<organism>.jsonl` holds the lists of the series not held out
(`fold.held_out` of the series' half and the organism), `records/series_datings_<organism>_sealed.jsonl` the lists of
the series held out, read by no table until the fold is opened; the seconds of each inference lie in neither.
"""
import argparse
import collections
import json
import os
import statistics

from idtrack_reproducibility.experiments import bands as B
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as ST
from idtrack_reproducibility.experiments.survey import frame as F
from idtrack_reproducibility.experiments.survey import halves as H
from idtrack_reproducibility.experiments.survey import store as S


def rec(name):
    return os.path.join(S.records_root(), name)


def load(name):
    p = rec(name)
    return F.read_jsonl(p) if os.path.exists(p) else []


def q(values, ps=(0.5, 0.9, 1.0)):
    v = sorted(x for x in values if x is not None)
    if not v:
        return {}
    return {f"p{int(p * 100)}": v[min(len(v) - 1, int(round(p * (len(v) - 1))))] for p in ps} | dict(
        n=len(v), mean=round(statistics.fmean(v), 3), sum=round(sum(v), 3))


def weighted_shares(series, key):
    w = collections.Counter()
    tot = 0.0
    for s in series:
        wt = s["stratum_size"] / s["stratum_drawn"]
        w[key(s)] += wt
        tot += wt
    return {k: round(v / tot, 4) for k, v in sorted(w.items(), key=lambda kv: -kv[1])}, tot


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--release-dates", default=None)
    ap.add_argument("--day", default="2026-11-30")
    a = ap.parse_args(argv)
    universe = load(f"universe_{a.day}.jsonl")
    series = load("pilot_series.jsonl")
    fetches = load("pilot_fetches.jsonl")
    lists = load("lists.jsonl")
    names = [n for n in sorted(os.listdir(S.records_root())) if n.startswith("datings_") and n.endswith(".jsonl")]
    datings = {d["list"]: d for name in names for d in load(name)}
    stated = {s["accession"]: s for s in load("stated.jsonl")}
    trials = load("range_trials.jsonl")
    out = {}
    # ----- the frame
    in_years = [u for u in universe if u.get("year") and 2015 <= u["year"] <= 2026]
    sf = collections.Counter(t for u in universe for t in u.get("suppfile") or [])
    out["universe"] = dict(series=len(universe), in_2015_2026=len(in_years),
                           suppfile={k: sf[k] for k in ("MTX", "TSV", "H5", "H5AD", "LOOM", "RDS", "TXT", "CSV", "TAR")},
                           any_mtx_h5_h5ad=sum(1 for u in universe if {"MTX", "H5", "H5AD"} & set(u.get("suppfile") or [])))
    shares, total_w = weighted_shares(series, lambda s: s["reach"])
    out["reach"] = dict(weighted=shares, counts=dict(collections.Counter(s["reach"] for s in series)),
                        estimated_series={k: round(v * len(in_years)) for k, v in shares.items()},
                        listing_problems=[(s["accession"], s["listing"]) for s in series if s["listing"] != "ok"])
    by_org = {}
    for g in ("homo_sapiens", "mus_musculus", "other"):
        ss = [s for s in series if s["stratum"].endswith(g)]
        by_org[g] = weighted_shares(ss, lambda s: s["reach"])[0] if ss else {}
    out["reach_by_organism"] = by_org
    gtype = {u["accession"]: u.get("gdstype") or "" for u in universe}
    hts = [s for s in series if "Expression profiling by high throughput sequencing" in gtype.get(s["accession"], "")]
    out["reach_hts_expression"] = dict(series=len(hts), weighted=weighted_shares(hts, lambda s: s["reach"])[0] if hts else {},
                                       counts=dict(collections.Counter(s["reach"] for s in hts)),
                                       universe=sum(1 for u in in_years if "Expression profiling by high throughput "
                                                    "sequencing" in (u.get("gdstype") or "")))
    out["reach_not_hts"] = dict(collections.Counter(s["reach"] for s in series if s not in hts))
    by_year = {}
    for y in range(2015, 2027):
        ss = [s for s in series if s["year"] == y]
        by_year[y] = dict(collections.Counter(s["reach"] for s in ss))
    out["reach_by_year"] = by_year
    kinds = collections.Counter()
    for s in series:
        for k in s["kinds"]:
            kinds[k] += 1
    out["series_with_kind"] = dict(kinds.most_common())
    out["per_series"] = dict(
        files=q([s["n_files"] for s in series]), list_files=q([s["n_list_files"] for s in series]),
        list_places=q([s["n_list_places"] for s in series if s["reach"] == "alone"]),
        list_bytes_listed=q([s["list_bytes_listed"] for s in series if s["reach"] == "alone"]),
        bytes_listed=q([s["bytes_listed"] for s in series]), soft_bytes=q([s["soft_bytes"] for s in series]))
    measures = dict(per_series=dict(seconds=q([s["seconds"] for s in series])))
    # ----- the fetches
    ok = [f for f in fetches if f["status"] == 200 and not f["error"]]
    measures["fetches"] = dict(seconds=q([f["seconds"] for f in ok]))
    out["fetches"] = dict(n=len(fetches), ok=len(ok), bytes=q([f["bytes"] for f in ok]),
                          failures=collections.Counter(f"{f['status']} {(f['error'] or '')[:60]}".strip()
                                                       for f in fetches if f not in ok).most_common())
    # ----- the reader
    forms = collections.Counter(l.get("form") or l.get("problem") for l in lists)
    out["reader"] = dict(lists=len(lists), forms=dict(forms.most_common()),
                         problems=[(l["list"], l.get("problem")) for l in lists if l.get("problem")],
                         organisms=dict(collections.Counter(l.get("organism") for l in lists).most_common()),
                         versioned_lists=sum(1 for l in lists if l.get("versioned")),
                         header_lists=sum(1 for l in lists if l.get("header")),
                         set_apart=dict(sum((collections.Counter(l.get("set_apart") or {}) for l in lists),
                                            collections.Counter()).most_common()),
                         lists_with_set_apart=sum(1 for l in lists if l.get("set_apart")))
    measures["reader"] = dict(read_seconds=q([l.get("read_seconds") for l in lists]))
    # ----- the dating: IDTrack's by halves; the instrument's measures over both halves
    rows = [d for d in datings.values()]
    write_series_datings(rows, organisms=sorted({n[len("datings_"):-len(".jsonl")] for n in names}))
    measures["dating"] = {kind: dict(seconds=q([d.get(f"{kind}_seconds") for d in rows
                                                if d.get(f"{kind}_band") and not d.get("dated_as")]))
                          for kind in ("ids", "symbols")}
    dated, dated_sealed = H.summarise(rows, lambda rs: dating_summary(rs, stated))
    out["dating"] = dated["open"]
    instrument, disagreeing_sealed = dating_instrument(rows, series, stated, a.release_dates)
    # ----- stated releases
    st_rows = list(stated.values())
    out["stated"] = dict(series=len(st_rows), stated=sum(1 for s in st_rows if s.get("stated")),
                         partial_soft=sum(1 for s in st_rows if s.get("soft_partial")),
                         with_assembly_only=sum(1 for s in st_rows if not s.get("stated") and s.get("assemblies")),
                         patterns=dict(collections.Counter(e["pattern"] for s in st_rows for o in (s.get("releases") or {}).values()
                                                           for ev in o.values() for e in ev[:1]).most_common()))
    from idtrack_reproducibility.experiments.survey import stated as ST
    out["stated"]["reading_sample"] = ST.reading_sample(st_rows)
    sw, _ = weighted_shares([s for s in series if s["accession"] in stated],
                            lambda s: bool(stated[s["accession"]].get("stated")))
    out["stated"]["weighted_share_stated"] = sw
    checks = []
    for d in rows:
        s = stated.get(d["series"]) or {}
        rel = (s.get("releases") or {}).get(d["organism"]) or (s.get("releases") or {}).get("_unknown")
        if not rel:
            continue
        stated_set = sorted(int(r) for r in rel)
        for kind in ("ids", "symbols"):
            band = d.get(f"{kind}_band")
            if not band:
                continue
            counts = d.get(f"{kind}_counts") or {}
            checks.append(dict(list=d["list"], series=d["series"], organism=d["organism"], kind=kind,
                               stated=stated_set,
                               band_lo=d[f"{kind}_band_lo"], band_hi=d[f"{kind}_band_hi"],
                               held=any(B.holds(band, r) for r in stated_set),
                               all_held=all(B.holds(band, r) for r in stated_set),
                               count_at_newest=counts.get(str(d[f"{kind}_band_hi"])), n=d.get(f"{kind}_n"),
                               count_at_stated={r: counts.get(str(r)) for r in stated_set},
                               evidence={r: rel[str(r)][:2] for r in stated_set}))
    published, sealed = H.summarise(checks, validation)
    out["validation"] = published["open"]
    timed = ("seconds", "wall_seconds")
    out["range_trials"] = [{k: v for k, v in t.items() if k not in timed} for t in trials if t["kind"] != "table"]
    measures["range_trials"] = [dict({k: t.get(k) for k in ("kind", "series", "file", "member")},
                                     **{k: t[k] for k in timed if k in t}) for t in trials]
    out["table_heads"] = table_orientation([t for t in trials if t["kind"] == "table"])
    # ----- projection
    n_univ = len(universe)
    reqs = collections.Counter()
    asked = load_index()
    for r in asked:
        nm = r["endpoint"]
        kind = ("eutils" if nm.startswith("_eutils/") else "listing" if "/_listing_" in nm else
                "filelist" if nm.endswith("/filelist.txt") else "soft" if "_family.soft.gz" in nm else
                "range" if ".range-" in nm else "list")
        reqs[kind] += 1
    out["requests"] = dict(reqs)
    out["index_bytes"] = sum(r.get("bytes") or 0 for r in asked)
    measures["projection"] = projection(universe, series, asked, rows)
    sealed_out = dict(sealed_summary(sealed), **sealed_summary(dated_sealed, "dating"),
                      dating_within_series_disagreeing=disagreeing_sealed)
    for name, o in (("summary.json", out), ("summary_sealed.json", sealed_out),
                    ("summary_dating.json", dict(dating=instrument)), ("measures.json", measures)):
        with open(rec(name), "w") as fh:
            json.dump(o, fh, indent=1, sort_keys=True, default=str)
    print(json.dumps({k: out[k] for k in ("universe", "reach", "fetches", "requests")}, indent=1, default=str))
    return out


def series_held_out(row):
    """Whether a list's dating lies in the sealed twin: its series' half (`fold.fold`) is held out for its organism
    (`fold.held_out`)."""
    return FO.held_out(FO.fold(row["series"]), row.get("organism"))


def write_series_datings(rows, organisms):
    """IDTrack's dating of each list by the half of its series: per organism, `series_datings_<organism>.jsonl` the
    lists of the series not held out, its twin `series_datings_<organism>_sealed.jsonl` the lists of the series held
    out (`series_held_out`), each in the order of the dating's own file and without the seconds of an inference (the
    module's text). Every organism dated has both files, empty or not."""
    for organism in organisms:
        mine = [{k: v for k, v in r.items() if not k.endswith("_seconds")} for r in rows
                if r.get("organism") == organism]
        path = rec(f"series_datings_{organism}.jsonl")
        for p, part in ((path, [r for r in mine if not series_held_out(r)]),
                        (ST.twin_path(path), [r for r in mine if series_held_out(r)])):
            with open(p, "w") as fh:
                fh.writelines(json.dumps(r, sort_keys=True) + "\n" for r in part)


def sealed_summary(sealed, name="validation"):
    """The sealed file's summaries `name`: `name` the sealed half (the key path of the published file's open half),
    `<name>_both` both halves, and `<name>_open` the open half of an organism on which nothing was developed where one
    has rows."""
    return {(name if h == "sealed" else f"{name}_{h}"): v for h, v in sealed.items()}


def dating_summary(rows, stated):
    """IDTrack's dating of the lists `rows`: by kind (ids, symbols) the lists dated, the errors, the band widths and
    the share of a list's entries not found; the lists dated by both kinds (`ids_vs_symbols`: their bands meet, are
    the same, the symbols' is narrower); the series dated and of them those whose deposit states a release."""
    out = {}
    for kind in ("ids", "symbols"):
        rs = [d for d in rows if d.get(f"{kind}_band")]
        out[kind] = dict(
            dated=len(rs), errors=collections.Counter((d.get(f"{kind}_error") or "")[:80] for d in rows
                                                      if d.get(f"{kind}_error")).most_common(),
            band_n=q([d[f"{kind}_band_n"] for d in rs]),
            band_n_counts=dict(sorted(collections.Counter(d[f"{kind}_band_n"] for d in rs).items())),
            share_not_found=q([d[f"{kind}_not_found"] / max(1, d[f"{kind}_n"]) for d in rs]))
    both = [d for d in rows if d.get("ids_band") and d.get("symbols_band")]
    out["ids_vs_symbols"] = dict(
        lists=len(both), bands_meet=sum(1 for d in both if B.meet(d["ids_band"], d["symbols_band"])),
        same_band=sum(1 for d in both if B.ends(d["ids_band"]) == B.ends(d["symbols_band"])),
        symbols_narrower=sum(1 for d in both if d["symbols_band_n"] < d["ids_band_n"]))
    dated_series = {d["series"] for d in rows}
    out["dated_series"] = len(dated_series)
    out["dated_and_stated"] = sum(1 for k in dated_series if (stated.get(k) or {}).get("stated"))
    return out


def dating_instrument(rows, series, stated, release_dates=None):
    """(measures, sealed rows): IDTrack's dating as the instrument over both halves: by kind the lists by the newest
    release of their band (`<kind>.newest`); the agreement within a series (`within_series`: the series and organism
    with more than one dated list, those whose lists hold the same content, those whose lists date to one release,
    and the others listed with their bands, a series held out that states a release apart, `halves.listed`); with
    Ensembl's release dates, the ages on the day of deposit (`age_months`) and the newest release of the ids' band by
    year of deposit (`newest_by_year`, one list per series)."""
    dat = {kind: dict(newest=dict(sorted(collections.Counter(d[f"{kind}_band_hi"] for d in rows
                                                             if d.get(f"{kind}_band")).items())))
           for kind in ("ids", "symbols")}
    # agreement within a series: its lists date to one release when their bands meet (`bands.intersection`)
    per = collections.defaultdict(list)  # the dated lists of one series and organism
    for d in rows:
        if d.get("ids_band") or d.get("symbols_band"):
            per[(d["series"], d["organism"])].append(d)
    multi = {k: v for k, v in per.items() if len(v) > 1}
    agree = dict(series=len(multi), same_content=0, one_release=0, disagreeing=[])
    for k, v in multi.items():
        if len({d["content"] for d in v}) == 1:
            agree["same_content"] += 1
        kind = "ids" if all(d.get("ids_band") for d in v) else "symbols"
        if B.intersection([d.get(f"{kind}_band") for d in v]):
            agree["one_release"] += 1
        else:
            agree["disagreeing"].append(dict(series=k[0], organism=k[1], kind=kind,
                                             lists=[(d["list"], d.get(f"{kind}_band_lo"), d.get(f"{kind}_band_hi"))
                                                    for d in v]))
    agree["disagreeing"], disagreeing_sealed = H.listed(agree["disagreeing"], stated)
    dat["within_series"] = agree
    # age on the day of deposit: from the band's newest release, and from its oldest beside it
    if release_dates:
        with open(release_dates) as fh:
            rd = {r["release"]: (r["year"], r["month"]) for r in json.load(fh)["releases"]}
        pdat = {s["accession"]: s["pdat"] for s in series}
        firsts = {}
        for d in rows:  # one list per series: the first in its order
            firsts.setdefault(d["series"], d)
        ages = {}
        for end, side in (("from_newest", "band_hi"), ("from_oldest", "band_lo")):
            ages[end] = {kind: q([B.age_months(d[f"{kind}_{side}"], pdat[d["series"]], rd) for d in rows
                                  if d.get(f"{kind}_{side}") in rd and d["series"] in pdat])
                         for kind in ("ids", "symbols")}
            ages[end]["ids_one_per_series"] = q([B.age_months(d[f"ids_{side}"], pdat[d["series"]], rd)
                                                 for d in firsts.values() if d.get(f"ids_{side}") in rd
                                                 and d["series"] in pdat])
        dat["age_months"] = ages
        # releases in use at once: the newest release of the ids' band per year of deposit (one list per series)
        yr = collections.defaultdict(collections.Counter)
        for d in firsts.values():
            if d.get("ids_band") and d["series"] in pdat:
                yr[pdat[d["series"]][:4]][d["ids_band_hi"]] += 1
        dat["newest_by_year"] = {y: dict(sorted(c.items())) for y, c in sorted(yr.items())}
    return dat, disagreeing_sealed


def validation(checks):
    """IDTrack's dating against the stated releases: the lists checked and held, by kind, and the disagreements."""
    return dict(checks=len(checks),
                held={k: sum(1 for c in checks if c["kind"] == k and c["held"]) for k in ("ids", "symbols")},
                of={k: sum(1 for c in checks if c["kind"] == k) for k in ("ids", "symbols")},
                disagreements=[c for c in checks if not c["held"]])


def table_orientation(heads):
    """The orientation of each dense table whose head was read (`pilot.table_head`): `genes_as_rows` when at least half
    of the first column's cells read are identifiers or symbols of the pilot's own lists (their union: a vocabulary
    from the data, not typed), `genes_as_columns` when half of the first row's are, else `neither` (probes, peaks,
    another assay or an organism none of the pilot's lists names); `unread` when the head was not fetched."""
    from idtrack_reproducibility.experiments.survey import pilot as P
    from idtrack_reproducibility.experiments.survey import reader as R
    vocab = set()
    for r in load("readings.jsonl"):
        vocab.update(r.get("ids") or [])
        vocab.update(r.get("symbols") or [])
    store = S.Store()
    names = {n.rsplit("/", 1)[1]: n for n in store.by_name if n.endswith(f".range-0-{P.TABLE_HEAD - 1}")}
    out = collections.Counter()
    rows_out = []
    for t in heads:
        name = names.get(f"{t['file']}.range-0-{P.TABLE_HEAD - 1}")
        if t.get("status") not in (200, 206) or not name:
            out["unread"] += 1
            continue
        import zlib
        data = store.read(name)
        if data[:2] == b"\x1f\x8b":
            try:
                data = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(data)
            except zlib.error:
                data = b""
        lines = data.decode("utf-8", "replace").splitlines()[:-1]
        rows, _ = R.rows_of("\n".join(lines)) if lines else ([], None)
        col = [r[0].split(".")[0] if r and R.ensembl_of(r[0]) else (r[0] if r else "") for r in rows[1:]]
        first = rows[0][1:] if rows else []
        in_col = sum(1 for c in col if c in vocab) / max(1, len(col))
        in_row = sum(1 for c in first if c in vocab) / max(1, len(first))
        kind = "genes_as_rows" if in_col >= 0.5 else "genes_as_columns" if in_row >= 0.5 else "neither"
        out[kind] += 1
        rows_out.append(dict(series=t["series"], file=t["file"], orientation=kind, first_column_in_vocabulary=round(in_col, 3),
                             first_row_in_vocabulary=round(in_row, 3)))
    return dict(counts=dict(out), tables=rows_out, vocabulary=len(vocab))


def request_kind(name):
    if name.startswith("_eutils/"):
        return "eutils"
    if "/_listing_" in name:
        return "listing"
    if name.endswith("/filelist.txt"):
        return "filelist"
    if "_family.soft.gz" in name:
        return "soft"
    if ".range-" in name:
        return "range_trial"
    return "list"


def projection(universe, series, asked, datings):
    """The full survey's cost from the pilot's means per series (weighted by stratum), for two designs: the pilot's
    (up to three lists per series) and a census of every sample's list."""
    per = collections.defaultdict(lambda: collections.Counter())
    for r in asked:
        k = request_kind(r["endpoint"])
        if k in ("eutils", "range_trial"):
            continue
        acc = (r.get("qids") or [None])[0]
        per[acc][f"{k}_requests"] += 1
        per[acc][f"{k}_bytes"] += r.get("bytes") or 0
        per[acc][f"{k}_seconds"] += r.get("seconds") or 0
        # the client starts a request one interval after the last one started, or when the last one ended
        per[acc][f"{k}_wall"] += max(S.HOSTS["ncbi_ftp"].interval, r.get("seconds") or 0)
    eut = [r for r in asked if request_kind(r["endpoint"]) == "eutils" and "universe_" in r["endpoint"]]
    wsum = sum(s["stratum_size"] / s["stratum_drawn"] for s in series)

    def wmean(f):
        return sum(f(s) * s["stratum_size"] / s["stratum_drawn"] for s in series) / wsum

    keys = ("listing", "filelist", "soft", "list")
    means = {f"{k}_{m}": round(wmean(lambda s, k=k, m=m: per[s["accession"]][f"{k}_{m}"]), 4)
             for k in keys for m in ("requests", "bytes", "seconds", "wall")}
    alone = [s for s in series if s["reach"] == "alone"]
    list_bytes = [b for s in alone for b in [per[s["accession"]]["list_bytes"] / max(1, per[s["accession"]]["list_requests"])]
                  if per[s["accession"]]["list_requests"]]
    mean_list_bytes = statistics.fmean(list_bytes) if list_bytes else 0
    mean_list_seconds = statistics.fmean([per[s["accession"]]["list_wall"] / per[s["accession"]]["list_requests"]
                                          for s in alone if per[s["accession"]]["list_requests"]] or [0])
    places = wmean(lambda s: s["n_list_places"] if s["reach"] == "alone" else 0)
    n = len(universe)
    out = dict(universe=n, weighted_means_per_series=means, mean_list_bytes=round(mean_list_bytes),
               mean_list_wall_seconds=round(mean_list_seconds, 3), weighted_list_places_per_series=round(places, 3),
               eutils=dict(requests=len(eut), bytes=sum(r.get("bytes") or 0 for r in eut),
                           seconds=round(sum(r.get("seconds") or 0 for r in eut), 1)))
    for design, lists_per in (("pilot_design", means["list_requests"]), ("census_of_samples", places)):
        req = n * (means["listing_requests"] + means["filelist_requests"] + means["soft_requests"] + lists_per)
        byt = n * (means["listing_bytes"] + means["filelist_bytes"] + means["soft_bytes"] + lists_per * mean_list_bytes)
        wall = n * (means["listing_wall"] + means["filelist_wall"] + means["soft_wall"] + lists_per * mean_list_seconds)
        hours = (wall + out["eutils"]["seconds"]) / 3600
        out[design] = dict(requests=round(req + len(eut)), gigabytes=round((byt + out["eutils"]["bytes"]) / 1e9, 2),
                           lists=round(n * lists_per), hours=round(hours, 1))
    secs = [d.get("ids_seconds", 0) + d.get("symbols_seconds", 0) for d in datings if not d.get("dated_as")]
    distinct_share = (sum(1 for d in datings if not d.get("dated_as")) / len(datings)) if datings else 0
    mean_secs = statistics.fmean(secs) if secs else 0
    for design in ("pilot_design", "census_of_samples"):
        lists = out[design]["lists"]
        dated = lists * (sum(1 for d in datings) / max(1, sum(1 for s in series for _ in s["lists_chosen"])))
        out[design]["dating_core_hours"] = round(dated * distinct_share * mean_secs / 3600, 1)
    out["dating"] = dict(mean_seconds_per_distinct_list=round(mean_secs, 2), distinct_share=round(distinct_share, 3))
    return out


def load_index():
    p = os.path.join(S.raw_root(), "index.jsonl")
    return F.read_jsonl(p) if os.path.exists(p) else []


if __name__ == "__main__":
    main()
