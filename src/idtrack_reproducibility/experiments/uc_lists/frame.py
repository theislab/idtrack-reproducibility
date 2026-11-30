"""The frame: the gene lists of the survey's store read again, row by row, to find the real symbol-only deposits of human
and mouse and the reference library of lists that pair an Ensembl gene id with a symbol (design.toml, [frame]).

    python -m idtrack_reproducibility.experiments.uc_lists.frame --survey <experiments>/survey --data <data root>
    python -m idtrack_reproducibility.experiments.uc_lists.frame --survey <experiments>/survey --data <data root> --reclassify

Reads only the survey's area (its fetch records up to the fixed line counts, its raw store and its range lists); writes
`<data>/experiments/uc_lists/derived/frame/`:

- `lists.tsv`: one row per fetched list of human or mouse that the reader reads: the survey's path, series, place,
  organism, form (`symbols`, `ensembl`, other), rows of gene expression, the file's sha256 and the sha256 of its rows
  (`content`, the list's key), whether it enters the frame (`symbol_only`, with `symbol_class`: why a list read as
  symbols does not, `symbol_only_class`) or the library (`reference`), the fold of its series;
- `rows/<content>.tsv.gz`: the rows of each distinct content, in order (`row`, `gene_id`, `symbol`): the deposit's
  tokens or the reference's pairs;
- `meta.json`: the fetch records' line counts and the sha256 of the lines read.
"""
import argparse
import collections
import gzip
import hashlib
import json
import os
import re

from idtrack_reproducibility.experiments.survey import reader as R
from idtrack_reproducibility.experiments.uc_lists import design as D

ORG_KEY = {"Homo sapiens": "homo_sapiens", "Mus musculus": "mus_musculus"}


def _lines(path, n):
    out, h = [], hashlib.sha256()
    with open(path, "rb") as fh:
        for i, raw in enumerate(fh):
            if i >= n:
                break
            h.update(raw)
            out.append(json.loads(raw))
    if len(out) < n:
        raise SystemExit(f"{path} holds {len(out)} lines, fewer than the design's {n}")
    return out, h.hexdigest()


def series_organisms(path):
    out = {}
    with open(path) as fh:
        for raw in fh:
            if raw.strip():
                r = json.loads(raw)
                out[r["accession"]] = r.get("organisms") or []
    return out


def ordered_rows(data, reading):
    """The rows of gene expression of a read list, in the file's order: [(gene_id or '', symbol or '')]."""
    text = R.unpack(data).decode("utf-8", "replace")
    rows, _ = R.rows_of(text)
    if reading.get("header"):
        rows = rows[1:]
    idc, symc, typc = reading.get("id_column"), reading.get("symbol_column"), reading.get("type_column")
    out = []
    for r in rows:
        typ = r[typc] if typc is not None and typc < len(r) else None
        if typ is not None and typ != "Gene Expression":
            continue
        sym = r[symc] if symc is not None and symc < len(r) else ""
        gid = ""
        if idc is not None:
            e = R.ensembl_of(r[idc] if idc < len(r) else "")
            if not e:
                continue
            gid = e[1]
            if e[0] and sym.startswith(e[0]):
                sym = sym[len(e[0]):].lstrip("_")
        elif sym and R.ERCC.match(sym):
            continue
        out.append((gid, sym))
    return out


INTERVAL = re.compile(r"^[\w.]+:\d+-\d+$")
ID_START = re.compile(r"^(?:[A-Za-z0-9]+_+)*ENS[A-Z]*G\d{11}")


def symbol_only_class(rows, min_rows):
    """`symbol_only`, or why a list the reader reads as symbols is not a list of gene symbols (design.toml, [frame]):
    `peaks` (at least 1 % of its tokens are genomic intervals `<sequence>:<start>-<end>`: a list of accessible regions,
    alone or beside genes), `ids` (at least half of its tokens begin with an Ensembl gene id: ids with a genome prefix
    or a suffix the reader does not take as an id), `small` (fewer than min_rows rows)."""
    toks = [s for _, s in rows]
    if len(toks) < min_rows:
        return "small"
    if sum(1 for t in toks if INTERVAL.match(t)) >= 0.01 * len(toks):
        return "peaks"
    if sum(1 for t in toks if ID_START.match(t)) >= 0.5 * len(toks):
        return "ids"
    return "symbol_only"


def reclassify(data):
    """Apply `symbol_only_class` to a frame already read (its stored rows), as `build` applies it."""
    d = D.design()["frame"]
    path = D.derived(data, "frame", "lists.tsv")
    rows = D.read_tsv(path)
    cache = {}
    for r in rows:
        if r["form"] == "symbols" and int(r["rows"]) >= d["min_rows"]:
            if r["content"] not in cache:
                toks = [(x["gene_id"], x["symbol"]) for x in D.read_tsv(D.derived(data, "frame", "rows", f"{r['content']}.tsv.gz"))]
                cache[r["content"]] = symbol_only_class(toks, d["min_rows"])
            r["symbol_class"] = cache[r["content"]]
            r["symbol_only"] = int(cache[r["content"]] == "symbol_only")
        else:
            r.setdefault("symbol_class", "")
    D.write_tsv(path, rows)
    return path


def content_key(rows):
    h = hashlib.sha256()
    for gid, sym in rows:
        h.update(f"{gid}\t{sym}\n".encode())
    return h.hexdigest()


def build(survey, data):
    d = D.design()["frame"]
    pilot, ph = _lines(os.path.join(survey, d["pilot_fetches"]), d["pilot_fetch_lines"])
    census, ch = _lines(os.path.join(survey, d["census_fetches"]), d["census_fetch_lines"])
    orgs = series_organisms(os.path.join(survey, d["pilot_series"]))
    orgs.update(series_organisms(os.path.join(survey, d["census_series"])))
    wanted = set(d["organisms"])
    out = D.derived(data, "frame")
    os.makedirs(os.path.join(out, "rows"), exist_ok=True)
    rows_out, seen, written = [], set(), set()
    todo = [("pilot", r, os.path.join(survey, "raw", r["stored"])) for r in pilot if r.get("stored") and not r.get("error")]
    for r in census:
        if not r.get("stored") or r.get("error"):
            continue
        base = os.path.join(survey, "raw") if r.get("how") == "alone" else os.path.join(survey, "records", "census")
        todo.append(("census", r, os.path.join(base, r["stored"])))
    counts = collections.Counter()
    for phase, r, path in todo:
        key = os.path.relpath(path, survey)
        if key in seen:
            continue
        seen.add(key)
        sorgs = [o for o in orgs.get(r["series"], []) if o in wanted]
        if not os.path.exists(path):
            counts["missing"] += 1
            continue
        with open(path, "rb") as fh:
            raw = fh.read()
        try:  # a damaged file (a truncated gzip) is counted, never read
            reading = R.read_list(raw, os.path.basename(path))
            if reading.get("problem"):
                raise ValueError(reading["problem"])
            ordered = ordered_rows(raw, reading)
        except Exception:  # noqa: BLE001
            counts["unreadable"] += 1
            continue
        form = reading.get("form")
        if form == "ensembl":
            org = reading.get("main_organism")
        else:
            org = ORG_KEY[sorgs[0]] if len(set(sorgs)) == 1 and len(set(orgs.get(r["series"], []))) == 1 else None
        if org not in D.ORGANISMS:
            counts["other_organism"] += 1
            continue
        if form == "ensembl" and reading.get("main_organism") == org:
            ordered = [(g, s) for g, s in ordered if g]
        ck = content_key(ordered)
        sclass = symbol_only_class(ordered, d["min_rows"]) if form == "symbols" else ""
        symbol_only = form == "symbols" and len(ordered) >= d["min_rows"]  # the rows of every candidate are kept
        reference = form == "ensembl" and reading.get("symbol_column") is not None and \
            sum(1 for g, s in ordered if s and s != g) >= 0.5 * len(ordered) and len(ordered) >= d["min_rows"]
        if (symbol_only or reference) and ck not in written:
            written.add(ck)
            D.write_tsv(os.path.join(out, "rows", f"{ck}.tsv.gz"),
                        ({"row": i, "gene_id": g, "symbol": s} for i, (g, s) in enumerate(ordered)),
                        ["row", "gene_id", "symbol"])
        rows_out.append(dict(path=key, phase=phase, series=r["series"], where=r.get("where", ""), organism=org,
                             form=form, rows=len(ordered), sha256=hashlib.sha256(raw).hexdigest(), content=ck,
                             symbol_only=int(sclass == "symbol_only"), symbol_class=sclass, reference=int(reference), fold=D.fold_of(r["series"]),
                             versioned=reading.get("versioned", 0)))
        counts[form] += 1
    D.write_tsv(os.path.join(out, "lists.tsv"), rows_out)
    with open(os.path.join(out, "meta.json"), "w") as fh:
        json.dump(dict(pilot_lines=len(pilot), pilot_sha256=ph, census_lines=len(census), census_sha256=ch,
                       counts=dict(counts), design_sha256=D.checksum(D.DESIGN)), fh, indent=1)
    print(dict(counts), flush=True)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--survey", required=True, help="the survey's area of the data root (read only)")
    ap.add_argument("--data", required=True)
    ap.add_argument("--reclassify", action="store_true", help="only apply the classes of lists to a frame already read")
    a = ap.parse_args(argv)
    print(reclassify(a.data) if a.reclassify else build(a.survey, a.data))


if __name__ == "__main__":
    main()
