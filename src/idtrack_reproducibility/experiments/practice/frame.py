"""The frame and the sample (docs/experiments/practice.md, "The frame").

- **The frame** is the articles Europe PMC's search finds for `QUERY` (`frame_query`): open-access research articles
  in PubMed Central, first published 2019 to 2026, whose title or abstract names single-cell work and whose Methods
  name both a public source of data and a joint analysis. The query is fixed in this module before any article is
  read; its counts per year (`count`) and its pages (`enumerate_frame`, 1,000 articles a page by Europe PMC's cursor)
  are stored under the day they were asked, so the frame is a snapshot of a day.
- **The order of reading** (`order`): per year, the frame's PMCIDs sorted, then shuffled by a generator seeded with
  `SEED` and the year. The pilot reads each year's order from its start until `PILOT_PER_YEAR` articles meet the
  eligibility rule of the codebook; the full reading continues the same orders, so the pilot's articles are the first
  of the full sample. An article read and found not eligible is recorded with its reason and replaced by the next.
"""
import json
import os
import random
import sys

from idtrack_reproducibility.experiments.practice import store as S
from idtrack_reproducibility.experiments.survey import frame as SF

SEED = 20261130
YEARS = tuple(range(2019, 2027))
PILOT_PER_YEAR = 5  # 8 years x 5 = 40 articles
FULL_PER_YEAR = 38  # 8 x 38 = 304, the full reading
PAGE = 1000  # Europe PMC's largest page

SINGLE_CELL = ('"single-cell"', '"single cell"', '"scRNA-seq"', '"snRNA-seq"', '"single-nucleus"', '"single nucleus"')
PUBLIC = ('"publicly available"', '"public dataset"', '"public datasets"', '"public data"', '"previously published"',
          '"Gene Expression Omnibus"', '"ArrayExpress"', '"downloaded from"', '"CELLxGENE"', '"Human Cell Atlas"')
JOINT = ("integration", "integrated", "integrate", "merged", "combined", '"meta-analysis"', '"reference mapping"',
         '"label transfer"', "atlas")
FILTERS = 'OPEN_ACCESS:y AND IN_PMC:y AND PUB_TYPE:"research-article" AND NOT SRC:PPR'
# Version 2 (docs/experiments/practice.md, "The frame"): the abstract itself announces the use of others' data, since
# of the first articles read under version 1, the Methods' mention of a public source and of a joint analysis
# selected mostly articles of one dataset (precision measured in the pilot).
REUSE = ('"publicly available"', '"public datasets"', '"public dataset"', '"public data"', '"previously published"',
         '"published datasets"', '"existing datasets"', '"Gene Expression Omnibus"', "GEO", "ArrayExpress",
         "CELLxGENE", '"Human Cell Atlas"', "reanalysis", "re-analysis", "reanalyzed", "re-analyzed",
         '"multiple datasets"', '"integrated analysis"', '"integrative analysis"', '"data integration"')
VERSION = 2


def _any(field, terms):
    return "(" + " OR ".join(f"{field}:{t}" for t in terms) + ")"


def frame_query(years=None, version=VERSION):
    """The query of the frame (`version` 1 or 2): for one year (`years` an int), a range (a pair) or 2019 to 2026."""
    if years is None:
        years = (YEARS[0], YEARS[-1])
    yr = f"PUB_YEAR:{years}" if isinstance(years, int) else f"PUB_YEAR:[{years[0]} TO {years[1]}]"
    parts = [_any("TITLE_ABS", SINGLE_CELL)]
    if version >= 2:
        parts.append(_any("TITLE_ABS", REUSE))
    return " AND ".join(parts + [_any("METHODS", PUBLIC), _any("METHODS", JOINT), FILTERS, yr])


QUERY = frame_query()


def tag(version):
    """The part of stored names that tells the query's version (version 1 has none)."""
    return "" if version == 1 else f"v{version}_"


def count(fetcher, day, version=VERSION):
    """The frame's size per year and in all: {year or 'all': hitCount} (one stored answer each)."""
    out = {}
    for y in (None,) + YEARS:
        name = f"frame_{tag(version)}{day}_count_{y or 'all'}"
        r = fetcher.epmc_search(name, {"query": frame_query(y, version), "resultType": "idlist", "pageSize": 1})
        out[str(y or "all")] = json.loads(fetcher.store.read(r["endpoint"]))["hitCount"]
    return out


def enumerate_frame(fetcher, day, year, log=print, version=VERSION):
    """Every article of one year of the frame: [{pmcid, pmid, doi, year, title, journal, pub_type}], from stored pages
    (Europe PMC's cursor; the page after the last repeats the cursor and is empty)."""
    cursor, page, rows = "*", 0, []
    while True:
        name = f"frame_{tag(version)}{day}_{year}_page_{page:03d}"
        r = fetcher.epmc_search(name, {"query": frame_query(year, version), "resultType": "lite", "pageSize": PAGE,
                                       "cursorMark": cursor})
        if r.get("http_status") != 200 or r.get("error"):
            raise RuntimeError(f"{name}: HTTP {r.get('http_status')} {r.get('error')}")
        d = json.loads(fetcher.store.read(r["endpoint"]))
        res = d.get("resultList", {}).get("result", [])
        for x in res:
            rows.append(dict(pmcid=x.get("pmcid"), pmid=x.get("pmid"), doi=x.get("doi"), year=int(x["pubYear"]),
                             title=x.get("title"), journal=x.get("journalTitle"), pub_type=x.get("pubType"),
                             source=x.get("source"), page=page))
        nxt = d.get("nextCursorMark")
        log(f"{year} page {page}: {len(res)} articles (hitCount {d.get('hitCount')})")
        if not res or not nxt or nxt == cursor:
            return rows
        cursor, page = nxt, page + 1


def order(frame_rows, year, seed=SEED):
    """The order of reading of one year: the year's distinct PMCIDs sorted, then shuffled by the seeded generator."""
    ids = sorted({r["pmcid"] for r in frame_rows if r["year"] == year and r.get("pmcid")})
    random.Random(f"{seed}:{year}").shuffle(ids)
    return ids


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="the frame: count, enumerate, order")
    ap.add_argument("step", choices=("count", "enumerate"))
    ap.add_argument("--day", required=True, help="the day the frame is asked (yyyy-mm-dd), part of the stored names")
    ap.add_argument("--version", type=int, default=VERSION, choices=(1, 2))
    a = ap.parse_args(argv)
    t = tag(a.version)
    f = S.Fetcher(log=print)
    os.makedirs(S.records_root(), exist_ok=True)
    if a.step == "count":
        c = count(f, a.day, a.version)
        with open(os.path.join(S.records_root(), f"frame_{t}{a.day}_counts.json"), "w") as fh:
            json.dump(dict(query=frame_query(None, a.version), version=a.version, counts=c, day=a.day), fh, indent=1,
                      sort_keys=True)
        print(json.dumps(c))
        return 0
    rows = []
    for y in YEARS:
        rows += enumerate_frame(f, a.day, y, version=a.version)
    SF.write_jsonl(os.path.join(S.records_root(), f"frame_{t}{a.day}.jsonl"), rows)
    orders = {str(y): order(rows, y) for y in YEARS}
    with open(os.path.join(S.records_root(), f"order_{t}{a.day}.json"), "w") as fh:
        json.dump(dict(seed=SEED, version=a.version, orders=orders), fh)
    print(len(rows), {y: len(v) for y, v in orders.items()})
    return 0


if __name__ == "__main__":
    sys.exit(main())
