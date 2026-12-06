"""A second stratum for generality: GEO series of bulk RNA sequencing with a gene-level count table, a probability
sample (docs/experiments/survey.md, "Bulk RNA sequencing"), reported apart from the census.

Usage: python -m idtrack_reproducibility.experiments.survey.bulk frame|fetch|read [--n <series>] [--ncbi-hours]

- `frame`: the series NCBI's query service finds for `TERM` (expression profiling by sequencing, with a text or table
  supplementary file, none of the census's single-cell words), counted and listed by esearch; a seeded sample of
  `SAMPLE` of them described by esummary (`sample_frame`) -> `records/bulk/universe_<day>.jsonl`.
- `fetch`: the first `--n` series of a seeded order (`SEED`), each: its listing and `filelist.txt`, the head of its
  SOFT file, and one count table: among its files of the kind `table` whose name says counts (`COUNT_RE`), the
  smallest; fetched whole when it is at most `WHOLE_MAX` bytes (the first column of a table of genes as rows needs the
  whole file), else its head (`HEAD` bytes), whose first column is a partial list (marked so) -> `records/bulk/`. A
  series' fetch row is written before its row, both with one `attempt`, and `read` takes only the rows of the attempt
  a series row names, as the census's (`census.fetch_rows`): the row of a run stopped between them stays, is counted
  and not read.
- `read`: the tables' first columns read by the census's reader, contents stored as the census's are; it resumes, and
  `--force` writes its outputs again from the start, as the census's offline steps (`census.output`).

Order: run the first 50 (`--n 50`), project the cost from them, then the rest.
"""
import argparse
import hashlib
import json
import os
import re
import secrets
import sys
import time

from idtrack_reproducibility.experiments.survey import census as CE
from idtrack_reproducibility.experiments.survey import frame as F
from idtrack_reproducibility.experiments.survey import pilot as P
from idtrack_reproducibility.experiments.survey import reader as R
from idtrack_reproducibility.experiments.survey import store as S

TERM = ('gse[ETYP] AND "expression profiling by high throughput sequencing"[GTYP] AND (TXT[SFIL] OR CSV[SFIL] OR '
        'TSV[SFIL]) NOT ("single cell" OR "single-cell" OR scRNA-seq OR snRNA-seq OR "single nucleus" OR '
        '"single-nucleus")')
SEED = 20261204
COUNT_RE = re.compile(r"count|raw|expression|readcount|featurecounts|htseq|gene[_.-]?level|matrix", re.I)
WHOLE_MAX = 30 * 1024 * 1024
HEAD = 1024 * 1024


def rec(name):
    return os.path.join(S.records_root(), "bulk", name)


def order(universe):
    return sorted(universe, key=lambda u: hashlib.sha256(f"{SEED}:{u['accession']}".encode()).hexdigest())


SAMPLE = 2000


def sample_frame(fetcher, day):
    """The term's series counted and listed by esearch; the first `SAMPLE` of the seeded order of their accessions
    described by esummary (so only the sample is summarized): ([esummary record] in the seeded order, count)."""
    ids, start, count = [], 0, None
    while count is None or start < count:
        r = fetcher.eutils("esearch.fcgi", f"universe_{day}_esearch_{start}",
                           dict(db="gds", term=TERM, retmax=F.PAGE_IDS, retstart=start, retmode="json"))
        res = json.loads(fetcher.store.read(r["endpoint"]))["esearchresult"]
        count = int(res["count"])
        ids.extend(res["idlist"])
        start += F.PAGE_IDS
    ids = list(dict.fromkeys(ids))
    acc = {uid: f"GSE{int(uid[1:])}" for uid in ids}
    drawn = sorted(ids, key=lambda uid: hashlib.sha256(f"{SEED}:{acc[uid]}".encode()).hexdigest())[:SAMPLE]
    out = []
    for i in range(0, len(drawn), F.PAGE_SUMMARIES):
        out.extend(F.summaries(fetcher, day, drawn[i:i + F.PAGE_SUMMARIES], f"sample_{i}"))
    return order(out), count


def fetch(fetcher, universe, n, log=print):
    done = {r["accession"] for r in CE.read_rows(rec("series.jsonl"))}
    for u in order(universe)[:n]:
        acc = u["accession"]
        if acc in done:
            continue
        t0, asked = time.monotonic(), fetcher.client.asked
        attempt = secrets.token_hex(8)  # its fetch row and its row: read together or not at all (`census.fetch_rows`)
        files, status = F.series_files(fetcher, acc)
        fetcher.get(F.series_url(acc, "soft/") + f"{acc}_family.soft.gz", P.soft_name(acc), acc,
                    byte_range=(0, P.SOFT_HEAD - 1), ext="gz")
        cands = sorted((f for f in files if f["kind"] == "table" and f["url"] and COUNT_RE.search(f["name"])
                        and f["bytes"]), key=lambda f: f["bytes"])
        got = None
        if cands:
            f = cands[0]
            owner = f["where"] if f["where"] != "series" else acc
            whole = f["bytes"] <= WHOLE_MAX
            name = f"{owner}/{f['name']}" if whole else f"{owner}/{f['name']}.range-0-{HEAD - 1}"
            row = fetcher.get(f["url"], name, acc, byte_range=None if whole else (0, HEAD - 1), ext="gz")
            got = dict(series=acc, where=f["where"], name=f["name"], how="whole" if whole else "head",
                       stored=row.get("endpoint") if row.get("http_status") in (200, 206) else None,
                       status=row.get("http_status"), bytes=row.get("bytes"), size=f["bytes"], attempt=attempt)
            CE.append(rec("fetches.jsonl"), got)
        CE.append(rec("series.jsonl"), dict(accession=acc, attempt=attempt, pdat=u.get("pdat"), year=u.get("year"),
                                            organisms=u.get("organisms"), listing=status, tables=len(cands),
                                            fetched=bool(got and got["stored"]), requests=fetcher.client.asked - asked,
                                            seconds=round(time.monotonic() - t0, 1),
                                            bytes=(got or {}).get("bytes"), how=(got or {}).get("how")))
        log(f"{acc} tables={len(cands)} {(got or {}).get('how')} asked={fetcher.client.asked}")


def read(store, universe, force=False):
    orgs = {u["accession"]: u.get("organisms") or [] for u in universe}
    readings, lists, stated = (CE.output(rec(n), force) for n in ("readings.jsonl", "lists.jsonl", "stated.jsonl"))
    done = {r["list"] for r in CE.read_rows(lists)}
    for fr in CE.fetch_rows(rec("fetches.jsonl"), rec("series.jsonl")):
        name = fr.get("stored")
        if not name or name in done or not store.has(name):
            continue
        data = store.read(name)
        if fr["how"] == "head":
            import zlib
            if data[:2] == b"\x1f\x8b":
                try:
                    data = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(data)
                except zlib.error:
                    data = b""
            data = data[:data.rfind(b"\n")] if b"\n" in data else data
        rd = R.read_list(data, fr["name"])
        so = orgs.get(fr["series"], [])
        org = rd.get("main_organism") or (R.organism_key(so[0]) if len(so) == 1 else None)
        ids = rd.get("ids", {}).get(org, []) if org else []
        syms = rd.get("symbols", {}).get(org if rd.get("form") == "ensembl" else "_unknown", []) if org else []
        sha = CE.put_content(dict(organism=org, ids=ids, symbols=syms, pairs=rd.get("pairs", {}).get(org, []) if org else []))
        base = dict(list=name, series=fr["series"], where=fr["where"], name=fr["name"], how=fr["how"])
        CE.append(readings, dict(base, organism=org, content_file=sha, n_ids=len(ids), n_symbols=len(syms)))
        CE.append(lists, dict(base, organism=org, form=rd.get("form"), n_ids_main=len(ids), n_symbols_main=len(syms),
                              problem=rd.get("problem"), rows=rd.get("rows")))
        done.add(name)
    # each series' statement and dates, from the head of its SOFT file (as the census reads them)
    from idtrack_reproducibility.experiments.survey import stated as ST
    seen = {r["accession"] for r in CE.read_rows(stated)}
    for u in universe:
        acc = u["accession"]
        name = P.soft_name(acc)
        if acc in seen or not store.has(name):
            continue
        data = store.read(name)
        orgs = [R.organism_key(o) for o in u.get("organisms") or []]
        CE.append(stated, dict(accession=acc, dates=ST.soft_dates(data), **ST.statement(data, orgs)))
    for n in ("readings.jsonl", "lists.jsonl", "stated.jsonl"):
        CE.replaced(rec(n), force)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=["frame", "fetch", "read"])
    ap.add_argument("--day", default="2026-12-01")
    ap.add_argument("--n", type=int, default=50)
    ap.add_argument("--ncbi-hours", action="store_true")
    ap.add_argument("--force", action="store_true", help="read: write its outputs again from the start")
    a = ap.parse_args(argv)
    if a.force and a.step != "read":
        ap.error("--force is for read alone")
    path = rec(f"universe_{a.day}.jsonl")
    if a.step == "frame":
        f = S.Fetcher(keep_ncbi_hours=a.ncbi_hours, log=print)
        rows, count = sample_frame(f, f"bulk_{a.day}")
        F.write_jsonl(path, rows)
        print(f"{len(rows)} series drawn of {count}")
    elif a.step == "fetch":
        fetch(S.Fetcher(log=print), F.read_jsonl(path), a.n, log=lambda *x: print(*x, flush=True))
    else:
        read(S.Store(), F.read_jsonl(path), a.force)
    return 0


if __name__ == "__main__":
    sys.exit(main())
