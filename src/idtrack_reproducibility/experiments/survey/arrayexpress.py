"""A second frame: ArrayExpress's single-cell studies, through BioStudies (docs/experiments/survey.md, "A second
frame"), reported apart from the census of GEO.

Usage: python -m idtrack_reproducibility.experiments.survey.arrayexpress fetch|read [--day <yyyy-mm-dd>]

- `fetch`: the studies of the type "RNA-seq of coding RNA from single cells" (`STUDY_TYPE`; BioStudies' search API,
  100 a page, stored as `_biostudies/ae_<day>_search_<page>.json`), the imports from GEO (`E-GEOD-`) left out since the
  census holds them; per study its `info` (where its files lie), the listing of its `Files/` folder, its IDF file (the
  protocols' text, read for the stated release) and up to three gene lists of its own (`frame.file_kind`). Rows to
  `records/arrayexpress/studies.jsonl` and `fetches.jsonl` (appended; a study there is done). A study's fetch rows
  are written before its row, all with one `attempt`, and read only by the attempt its row names, as the census's
  (`census.fetch_rows`): the rows of a run stopped between them stay where they are, are counted and not read.
- `read`: as the census's `read` (`census.put_content`), into `records/arrayexpress/readings.jsonl` and `lists.jsonl`,
  and each study's statement (`stated.statement` on its IDF text) into `stated.jsonl`; it resumes, and `--force`
  writes the three files again from the start, as the census's offline steps (`census.output`).
"""
import argparse
import html
import json
import os
import re
import secrets
import sys
import time

from idtrack_reproducibility.experiments.survey import census as CE
from idtrack_reproducibility.experiments.survey import frame as F
from idtrack_reproducibility.experiments.survey import reader as R
from idtrack_reproducibility.experiments.survey import stated as ST
from idtrack_reproducibility.experiments.survey import store as S

SEARCH = "https://www.ebi.ac.uk/biostudies/api/v1/arrayexpress/search"
INFO = "https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}/info"
STUDY_TYPE = "RNA-seq of coding RNA from single cells"
PAGE = 100
ROW = re.compile(r'<a href="([^"?/][^"]*)">[^<]*</a></td><td[^>]*>\s*(\d{4}-\d{2}-\d{2} \d{2}:\d{2})\s*</td><td[^>]*>\s*'
                 r'([\d.]+[KMGT]?|-)\s*<')


def rec(name):
    return os.path.join(S.records_root(), "arrayexpress", name)


def studies(fetcher, day, log=print):
    out, page, total = [], 1, None
    while total is None or (page - 1) * PAGE < total:
        r = fetcher.get(SEARCH, f"_biostudies/ae_{day}_search_{page}.json", "_biostudies",
                        params={"pageSize": PAGE, "page": page, "facet.study_type": STUDY_TYPE}, ext="json")
        d = json.loads(fetcher.store.read(r["endpoint"]))
        total = d.get("totalHits") or 0
        hits = d.get("hits") or []
        out.extend(hits)
        if not hits:
            break
        page += 1
    log(f"{total} studies of the type, {len(out)} listed")
    return out, total


def listing(text):
    return [(html.unescape(n), w, F.listing_size(s)) for n, w, s in ROW.findall(text)]


def fetch(fetcher, day, log=print):
    hits, total = studies(fetcher, day, log)
    done = {r["accession"] for r in CE.read_rows(rec("studies.jsonl"))}
    for h in hits:
        acc = h["accession"]
        if acc in done:
            continue
        row = dict(accession=acc, release_date=h.get("release_date"), title=h.get("title"), files_declared=h.get("files"),
                   geo_import=acc.startswith("E-GEOD-"))
        if row["geo_import"]:
            CE.append(rec("studies.jsonl"), dict(row, reach="geo_import"))
            continue
        info = fetcher.get(INFO.format(acc=acc), f"{acc}/_info.json", acc, ext="json")
        if info.get("http_status") != 200:
            CE.append(rec("studies.jsonl"), dict(row, reach="none", problem=f"info HTTP {info.get('http_status')}"))
            continue
        base = json.loads(fetcher.store.read(info["endpoint"])).get("httpLink")
        lst = fetcher.get(base + "/Files/", f"{acc}/_listing_Files.html", acc, ext="html") if base else {}
        files = []
        if lst.get("http_status") == 200:
            for name, _w, size in listing(fetcher.store.read(lst["endpoint"]).decode("utf-8", "replace")):
                files.append(dict(name=name, bytes=size, kind=F.file_kind(name, size)))
        idf = [f for f in files if f["name"].endswith(".idf.txt")]
        if idf:
            fetcher.get(f"{base}/Files/{idf[0]['name']}", f"{acc}/{idf[0]['name']}", acc, ext="txt")
        lists = sorted((f for f in files if f["kind"] == "list"), key=lambda f: f["name"])[:CE.LISTS_PER_SERIES]
        attempt = secrets.token_hex(8)  # its fetch rows and its row: read together or not at all (`census.fetch_rows`)
        for f in lists:
            r = fetcher.get(f"{base}/Files/{f['name']}", f"{acc}/{f['name']}", acc, ext="gz")
            ok = r.get("http_status") == 200 and not r.get("error")
            CE.append(rec("fetches.jsonl"), dict(series=acc, where=acc, name=f["name"], how="alone",
                                                 stored=r.get("endpoint") if ok else None, status=r.get("http_status"),
                                                 bytes=r.get("bytes"), seconds=r.get("seconds"), attempt=attempt))
        kinds = sorted({f["kind"] for f in files})
        reach = F.holding(files)[0]
        CE.append(rec("studies.jsonl"), dict(row, attempt=attempt, reach=reach, kinds=kinds, n_files=len(files),
                                             lists=len(lists),
                                             idf=idf[0]["name"] if idf else None, listing=lst.get("http_status")))
        log(f"{acc} {reach} files={len(files)} lists={len(lists)} asked={fetcher.client.asked}")


def read(store, force=False):
    readings, lists, stated = (CE.output(rec(n), force) for n in ("readings.jsonl", "lists.jsonl", "stated.jsonl"))
    done = {r["list"] for r in CE.read_rows(lists)}
    for fr in CE.fetch_rows(rec("fetches.jsonl"), rec("studies.jsonl")):
        name = fr.get("stored")
        if not name or name in done or not store.has(name):
            continue
        rd = R.read_list(store.read(name), fr["name"])
        org = rd.get("main_organism")
        ids = rd.get("ids", {}).get(org, []) if org else []
        syms = rd.get("symbols", {}).get(org, []) if org else []
        pairs = rd.get("pairs", {}).get(org, []) if org else []
        sha = CE.put_content(dict(organism=org, ids=ids, symbols=syms, pairs=pairs))
        base = dict(list=name, series=fr["series"], where=fr["where"], name=fr["name"], how="alone")
        CE.append(readings, dict(base, organism=org, content_file=sha, n_ids=len(ids), n_symbols=len(syms)))
        CE.append(lists, dict(base, organism=org, form=rd.get("form"), n_ids_main=len(ids), n_symbols_main=len(syms),
                              problem=rd.get("problem")))
        done.add(name)
    seen = {r["accession"] for r in CE.read_rows(stated)}
    orgs = {}
    for r in CE.read_rows(readings):
        if r.get("organism"):
            orgs.setdefault(r["series"], set()).add(r["organism"])
    for s in CE.read_rows(rec("studies.jsonl")):
        if s["accession"] in seen or not s.get("idf"):
            continue
        name = f"{s['accession']}/{s['idf']}"
        if not store.has(name):
            continue
        text = store.read(name).decode("utf-8", "replace")
        soft = "\n".join(f"!Sample_data_processing = {line}" for line in text.splitlines()).encode()
        CE.append(stated, dict(accession=s["accession"], **ST.statement(soft, sorted(orgs.get(s["accession"], [])))))
    for n in ("readings.jsonl", "lists.jsonl", "stated.jsonl"):
        CE.replaced(rec(n), force)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=["fetch", "read"])
    ap.add_argument("--day", default="2026-11-30")
    ap.add_argument("--force", action="store_true", help="read: write its outputs again from the start")
    a = ap.parse_args(argv)
    if a.force and a.step == "fetch":
        ap.error("fetch has no --force: a study that studies.jsonl holds is never asked for again")
    if a.step == "fetch":
        fetch(S.Fetcher(log=print), a.day, log=lambda *x: print(*x, flush=True))
    else:
        read(S.Store(), a.force)
    return 0


if __name__ == "__main__":
    sys.exit(main())
