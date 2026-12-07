"""Fetch the experiment's sources into its store, once (sources.py says what and why; store.py the rules).

    python -m idtrack_reproducibility.experiments.uc_models.fetch imports --from <tsv>
    python -m idtrack_reproducibility.experiments.uc_models.fetch imported
    python -m idtrack_reproducibility.experiments.uc_models.fetch models
    python -m idtrack_reproducibility.experiments.uc_models.fetch tenx
    python -m idtrack_reproducibility.experiments.uc_models.fetch usage
    python -m idtrack_reproducibility.experiments.uc_models.fetch gencode
    python -m idtrack_reproducibility.experiments.uc_models.fetch geo --universe <day>
    python -m idtrack_reproducibility.experiments.uc_models.fetch scgpt

`imports --from` reads a TSV (columns `url`, `file`: a local copy of an earlier fetch of that address) and imports each
address of `sources.IMPORTS` it names; an address the store holds is not imported again. `imported` fetches every
address of `sources.IMPORTS` the store does not hold (what a store without those earlier copies does).

`geo` applies the rule of `sources.GEO_RULE`: per year, the candidates in their order are listed (the series' folder;
the RAW archive's file list), and a candidate is accepted or set aside with its reason (`derived/geo/frame.tsv`);
the metadata tables of a candidate are fetched first and read for a label column, then its matrices. Both halves of the
fold are fetched; nothing reads the sealed half's files.

A failed request is read by its class (`store.py`). The files of `imported`, `models`, `tenx`, `usage`, `gencode` and
`scgpt` are needed (later steps read them): any that cannot be had ends the step with a non-zero exit, each named with
its status, after the rest were asked. A candidate of `geo` is set aside on a failed request only on the service's
answer that it holds no such record (absent: HTTP 404 or 410); a passing failure (a transport error or a time-out of
any kind, a 5xx, a 408 or a 429, a body cut short) or a refused one (any other status) is no decision of the frame: the
step ends non-zero, and the next submission asks again.

`scgpt` fetches what the fine-tuning arms need beside the stored screen: scGPT's README and package record and GEARS's
(`sources.SCGPT_INSTRUCTIONS`), the Google Drive folder of the pretrained model the tutorial loads, and the three files
that folder page lists (`sources.drive_files`: the model's weights, its settings and its vocabulary).
"""
import argparse
import csv
import gzip
import io
import os
import re

import pandas as pd

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.uc_models import layout as LY
from idtrack_reproducibility.experiments.uc_models import sources as S
from idtrack_reproducibility.experiments.uc_models import store as ST


def _store(L):
    return ST.Store(L.raw())


def needed(failed):
    """The step's files that could not be had (`FetchFailed` messages, each with its status): the step ends with a
    non-zero exit naming each, the attempts kept in the store."""
    if failed:
        raise SystemExit("uc_models: could not have " + "; ".join(failed) + "; the attempts are kept in the store under "
                         "their own names: submit the step again")


def undecided(e):
    """A failed request other than the service's answer that it holds no such record (a passing or a refused one) is
    no decision of the frame: the step ends, and the next submission asks again."""
    if isinstance(e, ST.FetchFailed) and e.kind != "absent":
        raise SystemExit(f"uc_models: {e}; a {e.kind} failure is no decision of the frame: submit the step again")


def imports(L, table):
    s = _store(L)
    with open(table) as fh:
        local = {r["url"]: r["file"] for r in csv.DictReader(fh, delimiter="\t")}
    for url, when in S.IMPORTS.items():
        if url not in local:
            print("not given:", url)
            continue
        p = s.add_local(local[url], S.path_of(url), url, f"imported from an earlier fetch of the same address ({when})")
        print("imported", p)


def imported(L):
    """Every address of `sources.IMPORTS` that the store does not hold, fetched (where no earlier copy was imported)."""
    s, failed = _store(L), []
    for url in S.IMPORTS:
        try:
            print(s.fetch(url, S.path_of(url)), flush=True)
        except ST.FetchFailed as e:
            failed.append(str(e))
    needed(failed)


def models(L):
    s, failed = _store(L), []
    for row in S.registry(L):
        url = row["url"]
        if S.held_by_vocab(L, url):
            print("held by the vocabularies store:", url)
            continue
        try:
            print(s.fetch(url, S.path_of(url)), flush=True)
        except ST.FetchFailed as e:
            failed.append(str(e))
    needed(failed)


def tenx(L):
    s, failed = _store(L), []
    for unit in S.TENX:
        url = S.tenx_url(unit)
        if S.held_by_vocab(L, url):
            print("held by the vocabularies store:", url)
            continue
        try:
            print(s.fetch(url, S.path_of(url)), flush=True)
        except ST.FetchFailed as e:
            failed.append(str(e))
    needed(failed)


def gencode(L):
    s, failed = _store(L), []
    for r in S.GENCODE_RELEASES:
        try:
            print(r, s.fetch(S.gencode_url(r), S.path_of(S.gencode_url(r))), flush=True)
        except ST.FetchFailed as e:
            failed.append(str(e))
    needed(failed)


def usage(L):
    s, failed = _store(L), []
    for what, url in S.USAGE:
        try:
            print(what, s.fetch(url, S.path_of(url), note=what), flush=True)
        except ST.FetchFailed as e:
            failed.append(f"{what}: {e}")
    needed(failed)


def scgpt(L):
    s = _store(L)
    for url in S.SCGPT_INSTRUCTIONS:
        print(s.fetch(url, S.path_of(url), note="scGPT's instructions and package records"), flush=True)
    page = s.fetch(S.SCGPT_HUMAN_FOLDER, S.path_of(S.SCGPT_HUMAN_FOLDER), note="the pretrained model's folder")
    files = S.drive_files(page)
    missing = [n for n in S.SCGPT_HUMAN_FILES if n not in files]
    if missing:
        raise SystemExit(f"the folder page lists no {', '.join(missing)}: {page}")
    for name in S.SCGPT_HUMAN_FILES:
        print(s.fetch(S.drive_url(files[name]), S.drive_path(files[name], name),
                      note=f"scGPT's pretrained whole-human model: {name}"), flush=True)


# ------------------------------------------------------------------------------------------------------------- GEO

FRAME_COLUMNS = ["year", "rank", "accession", "fold", "decision", "reason", "matrix_kind", "files", "bytes",
                 "label_file", "label_column", "n_labels"]


def series_files(s, accession):
    """[{name, where, bytes, kind, url}] of a series' folder and its RAW archive's members (survey.frame's reading)."""
    from idtrack_reproducibility.experiments.survey import frame as FR
    lst = s.fetch(FR.series_url(accession), S.path_of(FR.series_url(accession)))
    files, tar = [], False
    for name, _w, size in FR.parse_listing(open(lst, encoding="utf-8", errors="replace").read()):
        if name.endswith("/") or name == "filelist.txt":
            continue
        if re.match(rf"^{accession}_RAW\.tar$", name):
            tar = True
            continue
        files.append(dict(name=name, where="series", bytes=size or 0, kind=FR.file_kind(name, size),
                          url=FR.series_url(accession) + name))
    if tar:
        fl = s.fetch(FR.series_url(accession) + "filelist.txt", S.path_of(FR.series_url(accession) + "filelist.txt"))
        for name, _w, size, _t in FR.parse_filelist(open(fl, encoding="utf-8", errors="replace").read()):
            m = FR.GSM_RE.match(name)
            if m:
                files.append(dict(name=name, where=m.group(1), bytes=size or 0, kind=FR.file_kind(name, size),
                                  url=FR.sample_url(m.group(1), name)))
    return files


def choose(files):
    """(matrix kind, the matrix files, the metadata tables) of a series, or a reason it is set aside."""
    meta = [f for f in files if f["kind"] in ("table", "other") and S.META_NAME.search(f["name"])
            and not re.search(r"\.(rds|rda|rdata|h5ad|h5|loom|pdf|png|zip|tar)(\.gz)?$", f["name"], re.I)]
    if not meta:
        return None, "no table of cells named as metadata"
    trip = [f for f in files if f["kind"] in ("mtx", "list", "barcodes")]
    h5 = [f for f in files if f["kind"] == "h5"]
    h5ad = [f for f in files if f["kind"] == "h5ad"]
    dense = [f for f in files if f["kind"] == "table" and f not in meta and f["bytes"] > 1_000_000]
    for kind, mats in (("10x_triplets", trip), ("10x_h5", h5), ("h5ad", h5ad), ("dense", dense)):
        if kind == "10x_triplets" and not (any(f["kind"] == "mtx" for f in mats) and any(f["kind"] == "list" for f in mats)):
            continue
        if mats:
            total = sum(f["bytes"] for f in mats + meta)
            if total > S.GEO_MAX_BYTES:
                return None, f"{kind}: {total} bytes, more than {S.GEO_MAX_BYTES}"
            return (kind, mats, meta), ""
    return None, "no matrix the reader understands"


def read_table(path):
    """A metadata table as a data frame (csv, tsv or whitespace; gzip or plain; xlsx)."""
    if path.endswith((".xlsx", ".xls")):
        return pd.read_excel(path)
    raw = open(path, "rb").read()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    text = raw.decode("utf-8", "replace")
    head = text.split("\n", 1)[0]
    sep = "\t" if "\t" in head else ("," if "," in head else r"\s+")
    if sep == r"\s+":  # R's write.table: one space between fields, text in quotes, the header without the row names
        try:
            return pd.read_csv(io.StringIO(text), sep=" ", quotechar='"', low_memory=False)
        except pd.errors.ParserError:
            return pd.read_csv(io.StringIO(text), sep=sep, engine="python")
    return pd.read_csv(io.StringIO(text), sep=sep, low_memory=False)


def label_column(df):
    """The first column whose name reads as a cell label and holds 2 to 300 distinct values, or None."""
    for c in df.columns:
        if S.LABEL_COLUMN.search(str(c)) and not S.NOT_LABEL.search(str(c)):
            n = df[c].nunique(dropna=True)
            if 2 <= n <= 300 and not pd.api.types.is_numeric_dtype(df[c]):
                return c, n
    return None, 0


def geo(L, universe):
    s = _store(L)
    cands = S.geo_candidates(L.other("survey", "records", f"universe_{universe}.jsonl"))
    out = L.derived("geo", "frame.tsv")
    rows = []
    for year in S.GEO_YEARS:
        accepted = 0
        for rank, acc in enumerate(cands.get(year, [])[:S.GEO_MAX_LISTINGS_PER_YEAR]):
            if accepted >= S.GEO_PER_YEAR:
                break
            row = dict(year=year, rank=rank, accession=acc, fold=LY.fold_of(acc))
            try:
                files = series_files(s, acc)
            except ST.FetchFailed as e:
                undecided(e)
                rows.append(dict(row, decision="set_aside", reason=f"listing: {e}"))
                continue
            got, why = choose(files)
            if got is None:
                rows.append(dict(row, decision="set_aside", reason=why))
                continue
            kind, mats, meta = got
            lab = None
            for f in sorted(meta, key=lambda f: f["bytes"]):
                try:
                    p = s.fetch(f["url"], S.path_of(f["url"]))
                    c, n = label_column(read_table(p))
                except (ST.FetchFailed, Exception) as e:  # noqa: BLE001  (an unreadable table is a reason)
                    if rawfile.local_write_error(e):
                        raise  # a failure of this file system is no reason of the series: the step ends, no row
                    undecided(e)
                    why = f"metadata {f['name']}: {type(e).__name__}: {e}"[:300]
                    continue
                if c is not None:
                    lab = (f["name"], c, n)
                    break
                why = f"metadata {f['name']}: no label column"
            if lab is None:
                rows.append(dict(row, decision="set_aside", reason=why))
                continue
            failed = []
            for f in mats:
                try:
                    s.fetch(f["url"], S.path_of(f["url"]))
                except ST.FetchFailed as e:
                    failed.append(e)
            for e in failed:
                undecided(e)
            if failed:
                rows.append(dict(row, decision="set_aside", reason="matrix: " + "; ".join(map(str, failed))[:300]))
                continue
            accepted += 1
            rows.append(dict(row, decision="accepted", matrix_kind=kind, files=len(mats) + 1,
                             bytes=sum(f["bytes"] for f in mats + meta), label_file=lab[0], label_column=lab[1],
                             n_labels=lab[2]))
            print(year, acc, kind, lab, flush=True)
        with open(out, "w") as fh:
            w = csv.DictWriter(fh, FRAME_COLUMNS, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    print("accepted", sum(r["decision"] == "accepted" for r in rows), "of", len(rows))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=["imports", "imported", "models", "tenx", "usage", "geo", "gencode", "scgpt"])
    LY.add_arguments(ap)
    ap.add_argument("--from", dest="table")
    ap.add_argument("--universe", help="the day of the survey's universe of series (its records' file name)")
    a = ap.parse_args(argv)
    L = LY.from_args(a)
    if a.what == "imports":
        imports(L, a.table)
    else:
        if a.what == "geo":
            geo(L, a.universe)
        else:
            {"imported": imported, "models": models, "tenx": tenx, "usage": usage, "gencode": gencode,
             "scgpt": scgpt}[a.what](L)


if __name__ == "__main__":
    main()
