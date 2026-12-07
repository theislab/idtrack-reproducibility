"""The fetch: the chosen series' matrices and cell labels from GEO, in the order of trial, each series accepted or
refused by the reading rules of design.toml (`[dataset]`; docs/experiments/integration.md, "The fetch").

Usage: python -m idtrack_reproducibility.experiments.integration.fetch [--limit <series to accept>]

Per series, from the census's stored listing (no request for it): an `.h5ad` of the series, smallest first, else its
cell tables and the matrix of the place (a sample, or the series) whose barcodes the tables label most often. Files
are fetched into `<experiments>/integration/raw/<accession>/<file name>` by the streaming store of the uc_models
experiment (`uc_models.store`: one connection, a pause between requests, a generic client name, an index `INDEX.tsv`
that is only appended to, a file never fetched twice or overwritten, a failed response kept under its own name). What
the survey's store holds already is not fetched again. A series is refused with its reason, and the next series of
the same release (else the next of the order) takes its slot. A failed request is read by its class (`uc_models.store`):
a file of the series (an `.h5ad`, a cell table, a matrix, its barcodes or features) that GEO answers it holds no such
file for (absent: HTTP 404 or 410) is recorded among those tried as unread (`unread`), and the series goes on to its
next file or is refused with that reason; a passing failure (a transport error or a time-out of any kind, a 5xx, a 408
or a 429, a body cut short) or a refused one (any other status) is no reason of a series: the step ends with a
non-zero exit naming the request, and the next submission asks again. Writes `derived/accept/<accession>.json` per series
tried and `derived/accept/trials.tsv`. A verdict written is read again by a rerun only where the same code gave it:
each holds the digest of the code that reads a series (`rule`: the spine's digest of this module's code, with the
modules it imports and the design and tables beside them); any other is given again from the stored files.
"""
import argparse
import collections
import csv
import json
import os

from idtrack_reproducibility.experiments.integration import deposits as DP
from idtrack_reproducibility.experiments.integration import layout as L
from idtrack_reproducibility.experiments.survey import census as CE
from idtrack_reproducibility.experiments.survey import frame as SF
from idtrack_reproducibility.experiments.survey import overlap as OV
from idtrack_reproducibility.experiments.survey import store as S
from idtrack_reproducibility.experiments.uc_models import store as US

GB = 1 << 30
TABLE_CAP = 600 << 20  # a cell table larger than this is not read (none of the frame's labelled series needs one)
MATRIX_KINDS = ("mtx", "h5")


def accept_path(acc):
    return L.derived("accept", f"{acc}.json")


def rule():
    """The digest of the code that gives a series' verdict: the spine's digest of this module's code."""
    from idtrack_reproducibility.experiments import spine as SP
    return SP.code_digest(f"{SP.PACKAGE}.experiments.integration.fetch")


def verdict(F, o, labels, made_by):
    """The verdict on a series of the order: the one written in its `accept/<accession>.json` where it was given by the
    code of the digest `made_by`, else given again (its files from the store: none is fetched twice) and written."""
    p = accept_path(o["series"])
    if os.path.exists(p):
        with open(p) as fh:
            r = json.load(fh)
        if r.get("rule") == made_by:
            return dict(r, release=int(o["release"]), rank=int(o["rank"]))
    r = F.try_series(o["series"], labels[o["series"]]["metadata_tables"])
    r.update(release=int(o["release"]), rank=int(o["rank"]), rule=made_by)
    with open(p + ".tmp", "w") as fh:
        json.dump(r, fh, indent=1, default=str)
    os.replace(p + ".tmp", p)
    return r


class Fetch:
    def __init__(self, design):
        self.design = design["dataset"]
        self.store = US.Store(L.raw())
        self.survey = S.Store()
        self.off = CE.Offline(self.survey)
        self.log = print
        self.whole = design["frame"]["whole"]
        self.organism = design["frame"]["organism"]
        self._tables = None

    def get(self, acc, f):
        """The local path of a file of the series (the survey's stored copy where it holds the whole file). Raises
        `FetchFailed` where GEO answers that it holds no such file (absent); any other failure ends the step
        (`undecided`)."""
        surv = f"{acc}/{f['name']}" if f["where"] == "series" else f"{f['where']}/{f['name']}"
        if self.survey.has(surv):
            return self.survey.path(self.survey.by_name[surv]["file"])
        try:
            return self.store.fetch(f["url"], path=f"{acc}/{f['name']}")
        except US.FetchFailed as e:
            undecided(acc, e)
            raise

    # ---------------------------------------------------------------------------------------- one series
    def try_h5ad(self, acc, files):
        cap = self.design["max_file_gb"] * GB
        h5ads = sorted((f for f in files if f["kind"] == "h5ad" and (f["bytes"] or 0) <= cap), key=lambda f: f["bytes"] or 0)
        tried = []
        for f in h5ads:
            try:
                path = self.get(acc, f)
            except US.FetchFailed as e:  # GEO's answer that it holds no such file: the next file is tried
                tried.append(dict(file=f["name"], path=None, problem=unread(e, None)))
                continue
            o = DP.h5ad_outline(path, self.design)
            tried.append(dict(file=f["name"], path=os.path.relpath(path, L.root()),
                              **{k: o.get(k) for k in ("problem", "label_column", "counts", "genes", "n_obs")}))
            if not o.get("problem"):
                share = self.coding_share(DP.h5ad_gene_ids(path, o["counts"]))
                if share < self.whole:
                    o["problem"] = f"not a whole list (it holds {share:.0%} of its release's protein-coding genes)"
                    tried[-1]["problem"] = o["problem"]
                    continue
                return dict(kind="h5ad", files=[os.path.relpath(path, L.root())], h5ad=f["name"], tried=tried, **o), None
        return None, tried

    def coding_share(self, ids):
        """The share of the protein-coding genes of the release with most of the ids by overlap (the earliest where
        tied, survey.overlap's `best`: the release a coding share is of)."""
        if self._tables is None:
            self._tables = OV.tables(self.organism)
        rels, ids_m, _, pc_ids, _ = self._tables
        unv = [g.split(".")[0] for g in ids if DP.ENSG.match(g)]
        d = OV.date(unv, ids_m, len(rels))
        return OV.coding_share(unv, pc_ids, d["best"]) if d else 0.0

    def try_tables(self, acc, files, label_names, h5ad_tried=()):
        tables = sorted((f for f in files if f["name"] in label_names and (f["bytes"] or 0) <= TABLE_CAP),
                        key=lambda f: f["bytes"] or 0)
        read = []
        for t in h5ad_tried:
            # an .h5ad that holds the authors' labels but not counts or gene ids serves as the series' cell table
            if t.get("label_column") and t.get("problem", "").startswith(("no counts", "no gene ids", "not a whole")):
                names, labels = DP.h5ad_cells(os.path.join(L.root(), t["path"]), t["label_column"])
                read.append(dict(file=t["file"], label_column=t["label_column"], name_column="index", rows=len(names),
                                 path=t["path"], names=names, labels=labels))
        for f in tables:
            path = None
            try:
                path = self.get(acc, f)
                df = DP.read_table(path)
            except Exception as e:  # a table the reader cannot parse is refused with its error's class and the file
                read.append(dict(file=f["name"], problem=unread(e, path)))
                continue
            lab = DP.label_column(list(df.columns), lambda c: set(DP.text(df[c].unique())), self.design)
            if lab is None:
                read.append(dict(file=f["name"], problem="no label column", columns=[str(c) for c in df.columns][:40]))
                continue
            names, name_col = DP.cell_names(df)
            read.append(dict(file=f["name"], label_column=str(lab), name_column=str(name_col), rows=len(df),
                             path=os.path.relpath(path, L.root()), names=names, labels=DP.text(df[lab])))
        good = [t for t in read if "label_column" in t]
        if not good:
            return None, [{k: v for k, v in t.items() if k not in ("names", "labels")} for t in read] or \
                [dict(problem="no cell table in the listing")]
        places = collections.defaultdict(list)
        for f in files:
            places[f["where"]].append(f)
        scored = []
        for where, fs in sorted(places.items()):
            mtx = [f for f in fs if f["kind"] == "mtx"]
            h5 = [f for f in fs if f["kind"] == "h5"]
            bc = [f for f in fs if f["kind"] == "barcodes"]
            feat = [f for f in fs if f["kind"] == "list"]
            for m in mtx:
                stem = m["name"].rsplit("matrix", 1)[0]
                b = [f for f in bc if f["name"].startswith(stem) and "raw" not in f["name"][len(stem):]] or \
                    [f for f in bc if f["name"].startswith(stem)]
                ft = [f for f in feat if f["name"].startswith(stem)]
                if "raw" in m["name"].lower() and any("filtered" in x["name"].lower() for x in mtx):
                    continue  # a place's raw matrix beside its filtered one: the filtered one is the dataset
                if b and ft:
                    scored.append(dict(where=where, kind="mtx", matrix=m, barcodes=b[0], features=ft[0]))
            for h in h5:
                if "raw" in h["name"].lower() and any("filtered" in x["name"].lower() for x in h5):
                    continue
                scored.append(dict(where=where, kind="h5", matrix=h))
        best = None
        for p in scored:
            try:
                got = self.get(acc, p["barcodes"] if p["kind"] == "mtx" else p["matrix"])
            except US.FetchFailed as e:  # GEO's answer that it holds no such file: the place is not read
                p["problem"] = unread(e, None)
                continue
            if p["kind"] == "mtx":
                bcs = DP.read_barcodes(got)
            else:
                _, _, bcs = DP.read_10x_h5(got)
            for t in good:
                hit, how, n = DP.join_cells(t["names"], t["labels"], bcs)
                p.setdefault("joins", []).append(dict(table=t["file"], matched=n, how=how, barcodes=len(bcs)))
                if best is None or n > best[0]:
                    best = (n, p, t, how, len(bcs))
        trials = [dict(where=p["where"], matrix=p["matrix"]["name"], joins=p.get("joins"),
                       **({"problem": p["problem"]} if "problem" in p else {})) for p in scored]
        tabs = [{k: v for k, v in t.items() if k not in ("names", "labels")} for t in read]
        if best is None or best[0] < self.design["min_cells"]:
            return None, dict(problem=f"no matrix whose barcodes the tables label at least {self.design['min_cells']} times",
                              tables=tabs, places=trials)
        n, p, t, how, nb = best
        try:
            paths = [self.get(acc, p["matrix"])] + ([self.get(acc, p["barcodes"]), self.get(acc, p["features"])]
                                                    if p["kind"] == "mtx" else [])
        except US.FetchFailed as e:  # GEO's answer that it holds no such file: the series is refused with it
            return None, dict(problem=f"matrix of {p['where']}: {unread(e, None)}", tables=tabs, places=trials)
        return dict(kind=p["kind"], where=p["where"], table=t["file"], table_path=t["path"], label_column=t["label_column"],
                    name_column=t["name_column"], join=how, matched=n, barcodes=nb,
                    files=[os.path.relpath(x, L.root()) for x in paths], tables=tabs, places=trials), None

    def try_series(self, acc, label_names):
        files, status = SF.series_files(self.off, acc)
        if status != "ok":
            return dict(series=acc, verdict="refused", reason=f"listing: {status}")
        got, tried = self.try_h5ad(acc, files)
        if got:
            return dict(series=acc, verdict="accepted", **got)
        got2, why = self.try_tables(acc, files, set(label_names), tried or ())
        if got2:
            return dict(series=acc, verdict="accepted", h5ad_tried=tried, **got2)
        reason = (why.get("problem") if isinstance(why, dict) else "; ".join(sorted({t.get("problem", "") for t in why})))
        return dict(series=acc, verdict="refused", reason=reason or "no h5ad and no cell table read",
                    h5ad_tried=tried, detail=why)


def undecided(acc, error):
    """A failed request other than GEO's answer that it holds no such file (a passing or a refused one) is no reason
    of a series: the step ends with a non-zero exit naming the request, and the next submission asks again."""
    if error.kind != "absent":
        raise SystemExit(f"integration: {acc}: {error}; a {error.kind} failure is no reason of a series: submit the "
                         "step again") from error


def unread(error, path):
    """The reason a table is refused: the error's class and the file's path relative to the experiment's folder, never
    the error's text (which may carry a path of the machine or a message of the day)."""
    where = os.path.relpath(path, L.root()) if path else "not fetched"
    return f"unread: {type(error).__name__} ({where})"


def slots(order, n):
    """The order of trial as slots: the first `n` series' releases; a refused series hands its slot to the next of
    the same release, else to the next of the order (design.toml, `[choice]`)."""
    return [o["release"] for o in order[:n]]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--limit", type=int, default=None, help="accept at most this many series (the pilot: 2)")
    a = ap.parse_args(argv)
    design = L.design()
    with open(L.frame("order.tsv")) as fh:
        order = list(csv.DictReader(fh, delimiter="\t"))
    labels = {r["accession"]: r for r in CE.read_rows(CE.rec("labels.jsonl"))}
    n = design["choice"]["n_series"]
    want = min(n, a.limit) if a.limit else n
    F = Fetch(design)
    os.makedirs(L.derived("accept"), exist_ok=True)
    untried = [o for o in order]
    accepted, trials = [], []
    made_by = rule()

    def run(o):
        r = verdict(F, o, labels, made_by)
        trials.append(dict(series=r["series"], release=r["release"], rank=r["rank"], verdict=r["verdict"],
                           reason=r.get("reason", ""), kind=r.get("kind", ""), cells=r.get("matched") or r.get("n_obs") or ""))
        print(r["series"], r["release"], r["verdict"], r.get("reason", ""), flush=True)
        return r["verdict"] == "accepted"

    for rel in slots(order, n):
        if len(accepted) >= want:
            break
        same = [o for o in untried if o["release"] == rel]
        pick = None
        for o in same + [o for o in untried if o["release"] != rel]:
            untried.remove(o)
            if run(o):
                pick = o
                break
        if pick:
            accepted.append(pick["series"])
    path = L.derived("accept", "trials.tsv")
    with open(path + ".tmp", "w") as fh:
        cols = ["series", "release", "rank", "verdict", "reason", "kind", "cells"]
        fh.write("\t".join(cols) + "\n")
        for t in trials:
            fh.write("\t".join(str(t[c]) for c in cols) + "\n")
    os.replace(path + ".tmp", path)
    print(json.dumps(dict(accepted=accepted, tried=len(trials)), indent=1))


if __name__ == "__main__":
    main()
