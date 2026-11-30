"""The inputs of the coded articles: their GEO series' gene lists, read and dated with the survey's machinery, and each
article's rule applied to them (docs/experiments/practice.md, "What the rule did").

    python -m idtrack_reproducibility.experiments.practice.inputs fetch --reader r1 [--survey-raw <survey's raw/>]
    python -m idtrack_reproducibility.experiments.practice.inputs read --reader r1
    (survey.dating on records/input_readings.jsonl, in the IDTrack tree's environment)
    python -m idtrack_reproducibility.experiments.practice.inputs join --reader r1

- `fetch`: for every GEO series (`GSE`) an eligible article joined, the series' holdings (`survey.frame.series_files`)
  and one gene list: the series' own list where it has one, else the list of its first sample by accession that has
  one (the survey's unit). The survey's store is read first (`--survey-raw`); what it lacks is fetched into this
  experiment's store under `raw/geo/`, laid out as the survey's. A series whose list lies only inside an HDF5 file is
  read by the survey's byte ranges (`survey.ranges.h5_genes`). Writes `records/inputs.jsonl` (one row per series).
- `read`: each list's rows as (id, symbol) pairs (`pairs_of`, with the columns `survey.reader.read_list` finds), and
  `records/input_readings.jsonl` in the form `survey.dating` reads (ids and symbols of the main organism).
- `join`: per article with two or more lists of one organism, `joins.join` by symbol and by gene id, with the truth of
  `joins.Places`, and the dated releases of each input (`records/input_datings.jsonl`). Writes `records/joins.jsonl`.
"""
import argparse
import collections
import json
import os
import sys

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.practice import codes as C
from idtrack_reproducibility.experiments.practice import joins as J
from idtrack_reproducibility.experiments.practice import store as S
from idtrack_reproducibility.experiments.survey import frame as SF
from idtrack_reproducibility.experiments.survey import reader as R
from idtrack_reproducibility.experiments.survey import store as SS

GSE = __import__("re").compile(r"^GSE\d+$")


def pairs_of(data, name=""):
    """The (unversioned id, symbol) rows of a list of Ensembl ids, in order, with the survey reader's columns; rows of
    another feature type than gene expression and spike-ins are left out. [] for a list without ids."""
    rd = R.read_list(data, name)
    if rd.get("form") != "ensembl":
        return [], rd
    rows, _ = R.rows_of(R.unpack(data).decode("utf-8", "replace"))
    if rd.get("header"):
        rows = rows[1:]
    ic, sc, tc = rd["id_column"], rd["symbol_column"], rd["type_column"]
    out = []
    for r in rows:
        if tc is not None and tc < len(r) and r[tc] != "Gene Expression":
            continue
        e = R.ensembl_of(r[ic] if ic < len(r) else "")
        if not e:
            continue
        pre, uid, _ver, code = e
        sym = r[sc] if sc is not None and sc < len(r) else None
        if pre and sym and sym.startswith(pre):
            sym = sym[len(pre):].lstrip("_")
        out.append(dict(id=uid, symbol=sym or None, species=R.species_of(code)))
    return out, rd


def series_of(readings):
    """{GSE: [pmcid]} of the eligible readings' datasets."""
    out = collections.defaultdict(list)
    for r in readings:
        if C.base(r["eligibility"]) not in C.ELIGIBLE:
            continue
        for d in r.get("datasets") or []:
            for acc in str(d.get("accession", "")).replace(",", " ").split():
                if GSE.match(acc) and r["pmcid"] not in out[acc]:
                    out[acc].append(r["pmcid"])
    return dict(out)


def choose(files):
    """The list of a series: its own, else the first sample's by accession; None when no list stands alone."""
    groups = SF.list_files(files)
    if not groups:
        return None
    if "series" in groups:
        return groups["series"][0]
    first = sorted(groups, key=lambda g: (len(g), g))[0]
    return groups[first][0]


class Reader:
    """Reads a stored file from the survey's store where it holds it, else from this experiment's."""

    def __init__(self, fetcher, survey_raw=None):
        self.fetcher = fetcher
        self.survey = SS.Store(survey_raw) if survey_raw and os.path.isdir(survey_raw) else None

    def has_survey(self, name):
        return self.survey is not None and self.survey.has(name)


def step_fetch(readings, survey_raw, log=print):
    geo = S.Store(os.path.join(S.raw_root(), "geo"))
    fetcher = S.Fetcher(store=geo, log=log)
    rd = Reader(fetcher, survey_raw)
    rows = []
    for acc, pmcids in sorted(series_of(readings).items()):
        row = dict(series=acc, pmcids=pmcids)
        if rd.has_survey(f"{acc}/_listing_suppl.html"):
            row["listing_from"] = "survey"
            src = SS.Fetcher(store=rd.survey, client=fetcher.client)
        else:
            row["listing_from"] = "practice"
            src = fetcher
        files, status = SF.series_files(src, acc)
        reach, kinds = SF.holding(files)
        row.update(listing=status, reach=reach, kinds=kinds)
        f = choose(files)
        if f is not None:
            name = f"{f['where'] if f['where'] != 'series' else acc}/{f['name']}"
            store_used = src
            if src is not fetcher and not rd.survey.has(name):
                store_used = fetcher  # the survey listed the series but did not fetch this list
            got = store_used.get(f["url"], name, acc, ext="gz")
            row.update(list=name, list_store="survey" if store_used is not fetcher else "practice",
                       status=got.get("http_status"), bytes=got.get("bytes"), error=got.get("error"))
        else:
            h5 = [x for x in files if x["kind"] == "h5" and x.get("url")]
            row.update(list=None, h5_candidates=[x["name"] for x in h5][:3])
            if h5:
                from idtrack_reproducibility.experiments.survey import ranges as RG
                x = sorted(h5, key=lambda x: (x["where"], x["name"]))[0]
                try:
                    genes = RG.h5_genes(fetcher, x["url"], f"{x['where']}/{x['name']}", acc, x["bytes"])
                except Exception as e:  # noqa: BLE001  (recorded: the list is not reached)
                    genes = None
                    row["h5_error"] = f"{type(e).__name__}: {e}"[:300]
                if genes:
                    row.update(list=f"h5:{x['where']}/{x['name']}", h5_genes=genes)
        rows.append(row)
        log(acc, row.get("reach"), row.get("list"), row.get("status"))
        SF.write_jsonl(os.path.join(S.records_root(), "inputs.jsonl"), rows)
    return rows


def step_read(survey_raw):
    geo = S.Store(os.path.join(S.raw_root(), "geo"))
    sv = SS.Store(survey_raw) if survey_raw and os.path.isdir(survey_raw) else None
    out, lists = [], []
    for row in SF.read_jsonl(os.path.join(S.records_root(), "inputs.jsonl")):
        name = row.get("list")
        if not name:
            continue
        if name.startswith("h5:"):
            g = row.get("h5_genes") or {}
            ids, syms = g.get("ids") or [], g.get("names") or []
            pairs = [dict(id=R.ensembl_of(i)[1] if R.ensembl_of(i) else None, symbol=s,
                          species=R.species_of(R.ensembl_of(i)[3]) if R.ensembl_of(i) else None)
                     for i, s in zip(ids, syms)]
            pairs = [p for p in pairs if p["id"]]
            form = "ensembl" if pairs else "unread"
        else:
            st = sv if row.get("list_store") == "survey" else geo
            pairs, rd = pairs_of(st.read(name), name)
            form = rd.get("form")
        sp = collections.Counter(p["species"] for p in pairs).most_common(1)
        main = sp[0][0] if sp else None
        org = R.organism_key(main) if main else None
        pairs = [p for p in pairs if p["species"] == main]
        lists.append(dict(series=row["series"], list=name, form=form, organism=org, n=len(pairs), pairs=pairs))
        out.append(dict(list=name, series=row["series"], where="input", organism=org,
                        ids=list(dict.fromkeys(p["id"] for p in pairs)),
                        symbols=list(dict.fromkeys(p["symbol"] for p in pairs if p["symbol"]))))
    SF.write_jsonl(os.path.join(S.records_root(), "input_readings.jsonl"), out)
    SF.write_jsonl(os.path.join(S.records_root(), "input_pairs.jsonl"), lists)
    return len(out)


def step_join(readings, index_dir):
    rec = S.records_root()
    lists = {r["series"]: r for r in SF.read_jsonl(os.path.join(rec, "input_pairs.jsonl"))}
    dp = os.path.join(rec, "input_datings.jsonl")
    datings = {r["series"]: r for r in SF.read_jsonl(dp)} if os.path.exists(dp) else {}
    places = {}
    out = []
    for r in readings:
        if C.base(r["eligibility"]) not in C.ELIGIBLE:
            continue
        accs = []
        for d in r.get("datasets") or []:
            accs += [a for a in str(d.get("accession", "")).replace(",", " ").split() if GSE.match(a)]
        accs = list(dict.fromkeys(accs))
        have = [a for a in accs if a in lists and lists[a]["n"]]
        by_org = collections.defaultdict(list)
        for a in have:
            by_org[lists[a]["organism"]].append(a)
        row = dict(pmcid=r["pmcid"], match=r.get("match"), n_datasets=r.get("n_datasets"), gse=accs,
                   with_list=have, dated={a: dict(ids_best=datings.get(a, {}).get("ids_best"),
                                                  ids_band=datings.get(a, {}).get("ids_band"),
                                                  symbols_best=datings.get(a, {}).get("symbols_best"))
                                          for a in have})
        org, group = max(by_org.items(), key=lambda kv: len(kv[1])) if by_org else (None, [])
        row.update(organism=org, joined_series=group)
        if len(group) >= 2:
            if org not in places:
                places[org] = J.Places(CFG.get().truth, index_dir, org)
            ls = [lists[a]["pairs"] for a in group]
            row["by_symbol"] = J.join(ls, "symbol", places[org].same_gene)
            row["by_id"] = J.join(ls, "id", places[org].same_gene)
            bests = [datings.get(a, {}).get("ids_best") for a in group]
            row["releases"] = bests
            row["distance"] = (max(b for b in bests if b) - min(b for b in bests if b)) if all(bests) else None
        out.append(row)
    SF.write_jsonl(os.path.join(rec, "joins.jsonl"), out)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=("fetch", "read", "join"))
    ap.add_argument("--reader", default="r1")
    ap.add_argument("--survey-raw", default=os.environ.get("SURVEY_RAW"))
    ap.add_argument("--index-dir", default=os.environ.get("IDTRACK_INDEX_DIR"),
                    help="the folder of Ensembl's release indices (ensembl_https_index_<organism>_assembly-<n>.json)")
    a = ap.parse_args(argv)
    readings = SF.read_jsonl(os.path.join(S.readings_root(), f"reader_{a.reader}.jsonl"))
    if a.step == "fetch":
        rows = step_fetch(readings, a.survey_raw)
        print(len(rows), "series")
    elif a.step == "read":
        print(step_read(a.survey_raw), "lists read")
    else:
        rows = step_join(readings, a.index_dir)
        print(sum(1 for r in rows if "by_symbol" in r), "articles joined of", len(rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
