"""The inputs of the coded articles: their GEO series' gene lists, read and dated with the survey's machinery, and each
article's rule applied to them (docs/experiments/practice.md, "What the rule did").

    python -m idtrack_reproducibility.experiments.practice.inputs fetch [--survey-raw <survey's raw/>]
    python -m idtrack_reproducibility.experiments.practice.inputs read
    (survey.dating on records/input_readings.jsonl, in the IDTrack tree's environment)
    python -m idtrack_reproducibility.experiments.practice.inputs join --label <label> --last-release <R>
        --datings <records/<label>/input_datings_<organism>.jsonl> ...

- `fetch`: for every GEO series (`GSE`) an eligible article joined, the series' holdings (`survey.frame.series_files`)
  and one gene list: the series' own list where it has one, else the list of its first sample by accession that has
  one (the survey's unit). The survey's store is read first (`--survey-raw`); what it lacks is fetched into this
  experiment's store under `raw/geo/`, laid out as the survey's. A series whose list lies only inside an HDF5 file is
  read by the survey's byte ranges (`survey.ranges.h5_genes`), and one whose list lies only inside a bundle by the
  bundle's byte ranges, the list taken out to `records/bundle_members/<GSE>.bin`. Writes `records/inputs.jsonl` (one
  row per series).
- `read`: each list's rows as (id, symbol) pairs (`pairs_of`, with the columns `survey.reader.read_list` finds), and
  `records/input_readings.jsonl` in the form `survey.dating` reads (ids and symbols of the main organism).
- `join`: per article with two or more lists of one organism, `joins.join` by symbol and by gene id, with the truth of
  `joins.Places`, and the dating of each input: its band (by its ids, else its symbols); a key "absent from a list's
  release" is absent from the newest release of that list's band (a release's gene table is one release); the
  article's distance is the largest distance between two of its lists' bands (`experiments/bands.py`). Writes
  `records/<label>/joins.jsonl`.
"""
import argparse
import collections
import re
import json
import os
import sys

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import bands as B
from idtrack_reproducibility.experiments.practice import codes as C
from idtrack_reproducibility.experiments.practice import joins as J
from idtrack_reproducibility.experiments.practice import store as S
from idtrack_reproducibility.experiments.survey import frame as SF
from idtrack_reproducibility.experiments.survey import reader as R
from idtrack_reproducibility.experiments.survey import store as SS

GSE = re.compile(r"^GSE\d+$")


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


CELL_NAME = re.compile(r"[ACGT]{8,}|cell|barcode|_lib\d|^[A-Z]\d+_[A-Z]\d+", re.I)


def first_columns(data, limit=None):
    """The genes of a dense table, streamed (gzip or bzip2 undone by their magic bytes), as the bytes of a small table
    the list reader reads. Genes as rows: the first column, and the second where it holds text (a symbol beside an
    id); genes as columns (the first column names cells): the header's cells. The cells' values are dropped."""
    import bz2
    import gzip
    import io
    raw = io.BytesIO(data)
    if data[:2] == b"\x1f\x8b":
        fh = gzip.GzipFile(fileobj=raw)
    elif data[:3] == b"BZh":
        fh = bz2.BZ2File(raw)
    else:
        fh = raw
    rows, delim, header = [], None, None
    for n, line in enumerate(io.TextIOWrapper(fh, encoding="utf-8", errors="replace")):
        if delim is None:
            delim = "\t" if "\t" in line else ("," if "," in line else None)
        cells = [c.strip().strip('"') for c in (line.rstrip("\r\n").split(delim) if delim else line.split())]
        if header is None:
            header = cells
            continue
        rows.append(cells[:2])
        if limit and n >= limit:
            break
    firsts = [r[0] for r in rows[:200] if r]
    if firsts and sum(1 for x in firsts if CELL_NAME.search(x)) > len(firsts) / 2:
        genes = [c for c in header[1:] if c]
        return ("gene\n" + "\n".join(genes) + "\n").encode()
    text2 = [r[1] for r in rows[:200] if len(r) > 1]
    two = bool(text2) and sum(1 for x in text2 if x and not x.replace(".", "").replace("-", "").isdigit()) > len(text2) / 2
    out = ["gene\tname" if two else "gene"] + ["\t".join(r[:2]) if two else r[0] for r in rows if r]
    return ("\n".join(out) + "\n").encode()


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


TABLE_MAX = 64 * 1024 * 1024  # a dense table is fetched whole only up to this size
NOT_EXPRESSION = re.compile(r"meta|annot|barcode|cell[_.-]?(?:type|info|label)|cluster|tsne|umap|coord|marker|"
                            r"de[_.-]?genes|differential|clinical|sample[_.-]?info|readme|summary|adt|hto|antibod|protein|intron", re.I)
EXPRESSION = re.compile(r"count|umi|expr|matrix|raw|data|tpm|cpm|fpkm|rpkm", re.I)


def pick_table(files):
    """The smallest dense table of a series that may hold the genes as rows: named like an expression table, not like
    metadata, and at most `TABLE_MAX` bytes (None when there is none)."""
    t = [f for f in files if f["kind"] == "table" and f.get("url") and f.get("bytes") and f["bytes"] <= TABLE_MAX
         and not NOT_EXPRESSION.search(f["name"])]
    t.sort(key=lambda f: (not EXPRESSION.search(f["name"]), f["where"] != "series", f["bytes"], f["name"]))
    return t[0] if t else None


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
        row.update(listing=status, reach=reach, kinds=kinds,
                   files=[dict(name=f["name"], where=f["where"], bytes=f["bytes"], kind=f["kind"]) for f in files][:400])
        f = choose(files)
        if f is not None:
            name = f"{f['where'] if f['where'] != 'series' else acc}/{f['name']}"
            store_used = src if (src is not fetcher and rd.survey.has(name)) else fetcher
            got = store_used.get(f["url"], name, acc, ext="gz")
            row.update(list=name, via="list", list_store="survey" if store_used is not fetcher else "practice",
                       status=got.get("http_status"), bytes=got.get("bytes"), error=got.get("error"))
        else:
            from idtrack_reproducibility.experiments.survey import ranges as RG
            h5 = sorted([x for x in files if x["kind"] == "h5" and x.get("url")], key=lambda x: (x["where"], x["name"]))
            bundles = sorted([x for x in files if x["kind"] == "bundle" and x.get("url") and x["name"].endswith(
                (".tar.gz", ".tgz"))], key=lambda x: (x["bytes"] or 0, x["name"]))
            table = pick_table(files)
            if h5:
                x = h5[0]
                ids, syms, cost = RG.h5_genes(fetcher, x["url"], f"{x['where']}/{x['name']}", acc, x["bytes"])
                row.update(via="h5", h5=x["name"], cost=cost)
                if ids or syms:
                    row.update(list=f"h5:{x['where']}/{x['name']}", h5_genes=dict(ids=ids or [], names=syms or []))
            elif bundles:
                x = bundles[0]
                size = RG.size_of(fetcher, x["url"], f"{x['where']}/{x['name']}", acc)
                data, cost = RG.bundle_member(fetcher, acc, x["url"], x["name"], size or x["bytes"],
                                              lambda m: bool(SF.LIST_RE.search(m)))
                row.update(via="bundle", bundle=x["name"], cost=cost)
                if data:
                    name = f"{acc}/{x['name']}::{cost['member']}"
                    row.update(list=name, bundle_bytes=data)
            elif table:
                name = f"{table['where'] if table['where'] != 'series' else acc}/{table['name']}"
                got = fetcher.get(table["url"], name, acc, ext="gz")
                row.update(list=name, via="table", list_store="practice", status=got.get("http_status"),
                           bytes=got.get("bytes"), error=got.get("error"))
            else:
                row.update(via="none")
        rows.append(row)
        log(acc, row.get("reach"), row.get("via"), row.get("list"), row.get("status"))
        SF.write_jsonl(os.path.join(S.records_root(), "inputs.jsonl"),
                       [{k: v for k, v in r.items() if k != "bundle_bytes"} for r in rows])
        if row.get("bundle_bytes"):
            p = member_path(acc)
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p + ".tmp", "wb") as fh:
                fh.write(row["bundle_bytes"])
            os.replace(p + ".tmp", p)
    return rows


def member_path(acc):
    """The list a series' bundle holds, taken from the bundle's stored byte ranges (`survey.ranges.bundle_member`): an
    output of `fetch`, made again from the store at each run, never under the name of a fetched file."""
    return os.path.join(S.records_root(), "bundle_members", f"{acc}.bin")


ORGANISM_KEYS = {"human": "homo_sapiens", "mouse": "mus_musculus"}


def series_organism(readings):
    """{GSE: organism key} where every article that joined the series names one organism (for lists of symbols)."""
    orgs = collections.defaultdict(set)
    for r in readings:
        for acc, pm in series_of([r]).items():
            os_ = {ORGANISM_KEYS.get(o, o) for o in r.get("organisms") or []}
            orgs[acc] |= os_ if len(os_) == 1 else {None}
    return {a: next(iter(o)) for a, o in orgs.items() if len(o) == 1 and None not in o}


def step_read(survey_raw, readings=()):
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
        elif row.get("via") == "bundle":
            with open(member_path(row["series"]), "rb") as fh:
                pairs, rd = pairs_of(fh.read(), name)
            form = rd.get("form")
        else:
            st = sv if row.get("list_store") == "survey" else geo
            data = st.read(name)
            if row.get("via") == "table":
                data = first_columns(data)
            pairs, rd = pairs_of(data, name)
            form = rd.get("form")
            if form == "symbols":  # a list or table of symbols only: the symbols, without ids
                pairs = [dict(id=None, symbol=x, species=None) for x in rd.get("symbols", {}).get("_unknown", [])]
        sp = collections.Counter(p["species"] for p in pairs).most_common(1)
        main = sp[0][0] if sp else None
        org = R.organism_key(main) if main else series_organism(readings).get(row["series"])
        if main:
            pairs = [p for p in pairs if p["species"] == main]
        lists.append(dict(series=row["series"], list=name, form=form, organism=org, n=len(pairs), pairs=pairs))
        out.append(dict(list=name, series=row["series"], where="input", organism=org,
                        ids=list(dict.fromkeys(p["id"] for p in pairs if p["id"])),
                        symbols=list(dict.fromkeys(p["symbol"] for p in pairs if p["symbol"]))))
    SF.write_jsonl(os.path.join(S.records_root(), "input_readings.jsonl"), out)
    SF.write_jsonl(os.path.join(S.records_root(), "input_pairs.jsonl"), lists)
    return len(out)


def band_of(dating):
    """A dated input's band: its ids' band, else its symbols' (None where neither is dated)."""
    return dating.get("ids_band") or dating.get("symbols_band") or None


def step_join(readings, datings_paths, out_dir, last_release):
    """`joins.jsonl` in `out_dir`: per eligible article, its inputs' dated releases and its lists joined by symbol and by
    gene id (module docstring), with the article's fold (`experiments.fold`, the unit an article's PMCID)."""
    from idtrack_reproducibility.experiments import fold as FO
    rec = S.records_root()
    lists = {r["series"]: r for r in SF.read_jsonl(os.path.join(rec, "input_pairs.jsonl"))}
    datings = {}
    for dp in datings_paths:
        if os.path.exists(dp):
            datings.update({r["series"]: r for r in SF.read_jsonl(dp)})
    places, rsets = {}, {}
    out = []
    truth = CFG.get().truth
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
            if lists[a]["organism"]:  # a list of symbols whose organism no article names cannot be placed
                by_org[lists[a]["organism"]].append(a)
        row = dict(pmcid=r["pmcid"], fold=FO.fold(r["pmcid"]), match=r.get("match"), n_datasets=r.get("n_datasets"),
                   gse=accs, with_list=have,
                   dated={a: {k: datings.get(a, {}).get(k) for k in ("ids_band_lo", "ids_band_hi", "symbols_band_lo",
                                                                      "symbols_band_hi")} for a in have})
        org, group = max(by_org.items(), key=lambda kv: len(kv[1])) if by_org else (None, [])
        row.update(organism=org, joined_series=group)
        if "recount" in [C.base(m) for m in r.get("match") or []]:
            row["not_joined"] = "recount: the article counted the reads again, so the deposits' lists are not its inputs"
        elif len(group) >= 2 and not all(band_of(datings.get(a, {})) for a in group):
            row["not_joined"] = "a list whose identifiers IDTrack dates at no release (not Ensembl's ids or names)"
        elif len(group) >= 2:
            if org not in places:
                places[org] = J.Places(truth, org, last_release)
                rsets[org] = J.ReleaseSets(truth, org, last_release)
                # every id of every list of this organism, read from the gene tables in one pass
                places[org].load({p["id"] for x in lists.values() if x["organism"] == org
                                  for p in x["pairs"] if p["id"]})
            ls = [lists[a]["pairs"] for a in group]
            bands = [band_of(datings[a]) for a in group]
            rel = [B.newest(b) for b in bands]  # a key present at a list's release: at its band's newest
            inrel = (lambda k, j, rel=rel, rs=rsets[org]: rs.has(k, rel[j]))
            # a key is joined only where every list writes it (a list of ids alone cannot be joined by symbol)
            if all(any(p["symbol"] for p in x) for x in ls):
                row["by_symbol"] = J.join(ls, "symbol", places[org].same_gene, inrel)
            if all(any(p["id"] for p in x) for x in ls):
                row["by_id"] = J.join(ls, "id", places[org].same_gene, inrel)
            row["lists_without_ids"] = sum(1 for x in ls if not any(p["id"] for p in x))
            row["lists_without_symbols"] = sum(1 for x in ls if not any(p["symbol"] for p in x))
            row["releases"] = [list(B.ends(b)) for b in bands]
            row["distance"] = B.spread(bands)
        out.append(row)
    os.makedirs(out_dir, exist_ok=True)
    SF.write_jsonl(os.path.join(out_dir, "joins.jsonl"), out)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=("fetch", "read", "join"))
    ap.add_argument("--readings", default=S.READINGS, help="the first reading (a table of this package)")
    ap.add_argument("--survey-raw", default=None, help="the survey's store, read first where it holds a file")
    ap.add_argument("--datings", action="append", default=[], help="survey.dating's output on input_readings.jsonl")
    ap.add_argument("--label", default=None, help="IDTrack's version label (join): records/<label>/joins.jsonl")
    ap.add_argument("--last-release", type=int, default=None, help="join: the last release read (held out after)")
    a = ap.parse_args(argv)
    readings = SF.read_jsonl(a.readings)
    if a.step == "fetch":
        rows = step_fetch(readings, a.survey_raw)
        print(len(rows), "series")
    elif a.step == "read":
        print(step_read(a.survey_raw, readings), "lists read")
    else:
        if not a.label or a.last_release is None:
            raise SystemExit("join needs --label and --last-release")
        rows = step_join(readings, a.datings, os.path.join(S.records_root(), a.label), a.last_release)
        print(sum(1 for r in rows if "by_symbol" in r), "articles joined of", len(rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
