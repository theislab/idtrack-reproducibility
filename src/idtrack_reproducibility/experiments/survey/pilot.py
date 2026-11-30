"""The pilot of the survey: a seeded stratified sample of series, run end to end (docs/experiments/survey.md, "The
pilot").

Usage: python -m idtrack_reproducibility.experiments.survey.pilot <step> [--day <yyyy-mm-dd>] ...

Steps, each reading what the step before wrote (everything under `<experiments>/survey/`):

- `universe`: the universe of the day (`frame.enumerate_universe`) -> `records/universe_<day>.jsonl`;
- `sample`: the seeded sample (`SEED`), stratified by year of first public release (2015 to 2026) and organism
  (`organism_group`: human, mouse, other), `PER_STRATUM` series per stratum (all where fewer) ->
  `records/pilot_sample.jsonl` (with each stratum's size, for the weights);
- `fetch`: per series its listing (and `filelist.txt`), its SOFT file and up to `LISTS_PER_SERIES` gene lists (one per
  sample, the samples drawn by the seed; a series' own lists where it has them) -> the store, and
  `records/pilot_series.jsonl`, `records/pilot_fetches.jsonl` (`--ncbi-hours` waits for NCBI's hours);
- `read`: each fetched list read (`reader.read_list`) -> `records/readings.jsonl` (the ids and symbols to date) and
  `records/lists.jsonl` (the reading without them);
- `stated`: each series' statement (`stated.statement`) -> `records/stated.jsonl`;
- `summary`: the tables of the pilot from the records -> `records/summary.json`.

The dating runs between `read` and `summary` in the IDTrack tree's environment (`survey.dating`), writing
`records/datings.jsonl`.
"""
import argparse
import collections
import json
import os
import random
import sys
import time

from idtrack_reproducibility.experiments.survey import frame as F
from idtrack_reproducibility.experiments.survey import reader as R
from idtrack_reproducibility.experiments.survey import stated as ST
from idtrack_reproducibility.experiments.survey import store as S

SEED = 20261130
YEARS = range(2015, 2027)
PER_STRATUM = 8  # 12 years x 3 organism groups x 8 = 288 series (every stratum of 2015 to 2026 holds more)
LISTS_PER_SERIES = 3
# The SOFT file is read from its head: the series record comes first and every sample record follows the platforms; a
# series of arrays holds its platforms' and samples' tables in the file (one of the pilot's is 1.2 GB), a series of
# sequencing holds none. The head of this many bytes is the whole file of most series of sequencing.
SOFT_HEAD = 4 * 1024 * 1024


def soft_name(acc):
    return f"{acc}/{acc}_family.soft.gz.range-0-{SOFT_HEAD - 1}"


def rec(name):
    return os.path.join(S.records_root(), name)


def organism_group(organisms):
    if organisms == ["Homo sapiens"]:
        return "homo_sapiens"
    if organisms == ["Mus musculus"]:
        return "mus_musculus"
    return "other"


def draw(universe, per_stratum=PER_STRATUM, seed=SEED):
    """The sample: [(row, stratum, stratum size)], seeded, stratified by year and organism group."""
    strata = collections.defaultdict(list)
    for r in universe:
        if r["year"] in YEARS:
            strata[(r["year"], organism_group(r["organisms"]))].append(r)
    rng = random.Random(seed)
    out = []
    for key in sorted(strata):
        pool = sorted(strata[key], key=lambda r: r["accession"])
        take = pool if len(pool) <= per_stratum else rng.sample(pool, per_stratum)
        for r in sorted(take, key=lambda r: r["accession"]):
            out.append(dict(r, stratum=f"{key[0]}_{key[1]}", stratum_size=len(pool), stratum_drawn=len(take)))
    return out


def choose_lists(files, accession, k=LISTS_PER_SERIES, seed=SEED):
    groups = F.list_files(files)
    keys = sorted(groups)
    rng = random.Random(f"{seed}:{accession}")
    pick = keys if len(keys) <= k else sorted(rng.sample(keys, k))
    return [groups[w][0] for w in pick]


def step_fetch(fetcher, sample, log=print):
    series_rows, fetch_rows = [], []
    done = set()
    if os.path.exists(rec("pilot_series.jsonl")):
        series_rows = F.read_jsonl(rec("pilot_series.jsonl"))
        done = {r["accession"] for r in series_rows}
    if os.path.exists(rec("pilot_fetches.jsonl")):
        fetch_rows = F.read_jsonl(rec("pilot_fetches.jsonl"))
    for i, s in enumerate(sample):
        acc = s["accession"]
        if acc in done:
            continue
        t0 = time.monotonic()
        files, status = F.series_files(fetcher, acc)
        reach, kinds = F.holding(files)
        if fetcher.store.has(f"{acc}/{acc}_family.soft.gz"):  # the whole file, stored before: not asked again
            soft = fetcher.store.by_name[f"{acc}/{acc}_family.soft.gz"]
        else:
            soft = fetcher.get(F.series_url(acc, "soft/") + f"{acc}_family.soft.gz", soft_name(acc), acc,
                               byte_range=(0, SOFT_HEAD - 1), ext="gz")
        chosen = choose_lists(files, acc)
        for f in chosen:
            row = fetcher.get(f["url"], f"{f['where'] if f['where'] != 'series' else acc}/{f['name']}", acc, ext="gz")
            fetch_rows.append(dict(series=acc, where=f["where"], name=f["name"], url=f["url"],
                                   stored=row.get("endpoint"), status=row.get("http_status"), error=row.get("error"),
                                   bytes=row.get("bytes"), seconds=row.get("seconds"), listed_bytes=f["bytes"]))
        n_lists = sum(1 for f in files if f["kind"] == "list")
        n_where = len(F.list_files(files))
        series_rows.append(dict(
            accession=acc, stratum=s["stratum"], stratum_size=s["stratum_size"], stratum_drawn=s["stratum_drawn"],
            year=s["year"], pdat=s["pdat"], organisms=s["organisms"], suppfile=s["suppfile"],
            n_samples=s["n_samples"], listing=status, reach=reach, kinds=kinds, n_files=len(files),
            bytes_listed=sum(f["bytes"] or 0 for f in files), n_list_files=n_lists, n_list_places=n_where,
            list_bytes_listed=sum(f["bytes"] or 0 for f in files if f["kind"] == "list"),
            soft_status=soft.get("http_status"), soft_bytes=soft.get("bytes"),
            lists_chosen=[f"{f['where']}/{f['name']}" for f in chosen], seconds=round(time.monotonic() - t0, 1),
            files=[dict(name=f["name"], where=f["where"], bytes=f["bytes"], exact=f["exact"], kind=f["kind"])
                   for f in files]))
        F.write_jsonl(rec("pilot_series.jsonl"), series_rows)
        F.write_jsonl(rec("pilot_fetches.jsonl"), fetch_rows)
        log(f"{i + 1}/{len(sample)} {acc} {reach} lists={n_lists} chosen={len(chosen)} {status} "
            f"{time.monotonic() - t0:.1f}s asked={fetcher.client.asked}")


def step_read(store):
    series = {r["accession"]: r for r in F.read_jsonl(rec("pilot_series.jsonl"))}
    readings, lists = [], []
    for fr in F.read_jsonl(rec("pilot_fetches.jsonl")):
        base = dict(list=fr["stored"], series=fr["series"], where=fr["where"], name=fr["name"])
        if fr["status"] != 200 or fr["error"] or not store.has(fr["stored"]):
            lists.append(dict(base, problem=f"not fetched: HTTP {fr['status']} {fr['error'] or ''}".strip()))
            continue
        t0 = time.monotonic()
        rd = R.read_list(store.read(fr["stored"]), fr["name"])
        rd["read_seconds"] = round(time.monotonic() - t0, 3)
        orgs = series[fr["series"]]["organisms"]
        organism = rd.get("main_organism")
        if not organism and rd.get("form") == "symbols" and len(orgs) == 1:
            organism = R.organism_key(orgs[0])
        ids = rd.get("ids", {}).get(organism, []) if organism else []
        syms = rd.get("symbols", {}).get(organism if rd.get("form") == "ensembl" else "_unknown", []) if organism else []
        readings.append(dict(base, organism=organism, ids=ids, symbols=syms))
        lists.append(dict(base, organism=organism, **{k: v for k, v in rd.items() if k not in ("ids", "symbols", "name")},
                          n_ids_main=len(ids), n_symbols_main=len(syms)))
    F.write_jsonl(rec("readings.jsonl"), readings)
    F.write_jsonl(rec("lists.jsonl"), lists)
    return len(readings), len(lists)


def step_stated(store):
    out = []
    for s in F.read_jsonl(rec("pilot_series.jsonl")):
        acc = s["accession"]
        name = f"{acc}/{acc}_family.soft.gz"
        name = name if store.has(name) else soft_name(acc)
        orgs = [R.organism_key(o) for o in s["organisms"]]
        if not store.has(name):
            out.append(dict(accession=acc, stated=None, problem="no SOFT file"))
            continue
        st = ST.statement(store.read(name), orgs)
        out.append(dict(accession=acc, organisms=orgs, **st))
    F.write_jsonl(rec("stated.jsonl"), out)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(prog="survey.pilot", description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=["universe", "sample", "fetch", "read", "stated", "summary"])
    ap.add_argument("--day", default="2026-11-30", help="the day of the universe's snapshot")
    ap.add_argument("--ncbi-hours", action="store_true", help="fetch only in the hours NCBI asks large jobs to keep")
    ap.add_argument("--limit", type=int, default=None, help="fetch: only the first N series of the sample")
    a = ap.parse_args(argv)
    if a.step == "universe":
        f = S.Fetcher(log=print)
        rows, count = F.enumerate_universe(f, a.day)
        F.write_jsonl(rec(f"universe_{a.day}.jsonl"), rows)
        print(f"{len(rows)} series of {count}; requests {f.client.asked}")
    elif a.step == "sample":
        sample = draw(F.read_jsonl(rec(f"universe_{a.day}.jsonl")))
        F.write_jsonl(rec("pilot_sample.jsonl"), sample)
        print(f"{len(sample)} series in {len({s['stratum'] for s in sample})} strata")
    elif a.step == "fetch":
        sample = F.read_jsonl(rec("pilot_sample.jsonl"))
        if a.limit:
            sample = sample[:a.limit]
        step_fetch(S.Fetcher(keep_ncbi_hours=a.ncbi_hours, log=print), sample)
    elif a.step == "read":
        print(step_read(S.Store()))
    elif a.step == "stated":
        rows = step_stated(S.Store())
        print(sum(1 for r in rows if r.get("stated")), "of", len(rows), "series state a release by pattern")
    elif a.step == "summary":
        from idtrack_reproducibility.experiments.survey import summary as SU
        SU.main()
    return 0


if __name__ == "__main__":
    sys.exit(main())
