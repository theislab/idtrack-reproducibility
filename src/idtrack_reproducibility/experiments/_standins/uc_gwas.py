"""The stand-in of the experiment `uc_gwas` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

OWN = {"idtrack_none": ("committee", "undated"), "idtrack_date": ("composite", "dated"),
       "idtrack_date_recorded": ("release_aware", "dated"), "idtrack_self": ("composite", "self")}
"""IDTrack's route: (the experiment's own route that stands in for it, the release it is read at)."""
CONTROL = {"idtrack_id": "id_then_committee", "idtrack_symbol": "symbol_committee"}
"""The control's IDTrack route: the control's own route that stands in for it (`control/rows.tsv.gz`)."""


def _status(genes):
    return "converted" if len(genes) == 1 else "tie" if genes else "unresolved"


def _gz(path):
    """A gzip text file without the time of writing in its header: the same rows give the same bytes."""
    import gzip
    import io
    return io.TextIOWrapper(gzip.GzipFile(path, "wb", mtime=0), newline="")


def askers(papers, self_read):
    """{(IDTrack's route, string, release): the papers that ask it} as `uc_gwas/answers.py` asks: without a release,
    every paper that reports the string; given the release, the papers whose release at their date it is; dated by
    itself, the papers whose own dating reads that release (`self_read`: {PubMed id: the release read, as written}).
    A paper is the fold's unit (`score.halves`: `fold.halves` by paper)."""
    import collections

    out = collections.defaultdict(set)
    for p in papers:
        for s in p["strings"]:
            out[("idtrack_none", s, "")].add(p["pmid"])
            out[("idtrack_date", s, p["release_at_date"])].add(p["pmid"])
            out[("idtrack_date_recorded", s, p["release_at_date"])].add(p["pmid"])
            out[("idtrack_self", s, self_read.get(p["pmid"], ""))].add(p["pmid"])
    return out


def read_papers(ctx):
    """The papers of `tables/papers.tsv.gz`, each with its list of reported strings."""
    import csv
    import gzip

    with gzip.open(ctx.path("tables", "papers.tsv.gz"), "rt", newline="") as fh:
        return [dict(p, strings=p["strings"].split("|")) for p in csv.DictReader(fh, delimiter="\t")]


def rewrite_tsv(src, dst, change, quoted):
    """Copy the tab-separated table `src` (gzipped where its name ends in .gz) to `dst` (compressed likewise, with no
    time in its header): the header and every row as they are, but the rows for which `change(row)` gives new values
    ({column: value}), written with them in the same manner. `quoted`: the table was written by Python's csv module
    (a field quoted where it needs it), else by joining the fields with tabs. Returns the number of rows changed."""
    import contextlib
    import csv
    import gzip
    import io

    gz = src.endswith(".gz")
    n = 0
    with contextlib.ExitStack() as st:
        fi = st.enter_context(gzip.open(src, "rt", encoding="utf-8", newline="") if gz
                              else open(src, encoding="utf-8", newline=""))
        raw = st.enter_context(open(dst, "wb"))
        fo = st.enter_context(io.TextIOWrapper(gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) if gz
                                               else raw, encoding="utf-8", newline=""))
        head = fi.readline()
        fo.write(head)
        end = "\r\n" if head.endswith("\r\n") else "\n"
        cols = head.rstrip("\r\n").split("\t")
        w = csv.writer(fo, delimiter="\t", lineterminator=end)
        for item in csv.reader(fi, delimiter="\t") if quoted else fi:
            fields = item if quoted else item.rstrip("\r\n").split("\t")
            new = change(dict(zip(cols, fields)))
            if new:
                n += 1
                fields = [str(new.get(c, f)) for c, f in zip(cols, fields)] + fields[len(cols):]
            if quoted:
                w.writerow(fields)
            else:
                fo.write("\t".join(fields) + end if new else item)
    return n


def rewrite_json(src, dst, change, **dump):
    """Copy the JSON file `src` to `dst` with `change(content)` applied (it changes the content in place), written as
    the answer step writes it (`json.dump` with `dump`, the same indent)."""
    import json

    with open(src) as fh:
        obj = json.load(fh)
    change(obj)
    with open(dst, "w") as fh:
        json.dump(obj, fh, **dump)


@SI.register("uc_gwas")
def uc_gwas(ctx):
    """IDTrack's answers of `uc_gwas/answers.py` are the routes of `routes/answers.tsv.gz` (`OWN`): undated, the
    committee's checker; given the release at the paper's date, the careful composite (recorded links only: the
    release-aware walk of Ensembl's record); dated by itself, the composite at the release at the paper's date,
    which is also the self-dating's band and release read. The control's (`control.py answers`) are the two-line
    recipe for the id and the committee's checker for the symbol. The fold's unit of a unit is its paper (`units.py`:
    `fold.fold(<PubMed id>)`); a question (a string at a release) is shared by every paper that asks it, so its answer
    is left empty only where every such paper is sealed. A control row's unit is its gene id (`control.py`).
    `manifest.json` carries the keys `report.py` reads, with no times."""
    import collections
    import csv
    import gzip

    import pandas as pd

    from idtrack_reproducibility.experiments.uc_gwas import answers as A

    papers = read_papers(ctx)
    own_routes = {r for r, _ in OWN.values()}
    own = {}
    with gzip.open(ctx.path("routes", "answers.tsv.gz"), "rt", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["route"] in own_routes:
                own[(r["route"], r["string"], r["release"])] = tuple(x for x in r["answer"].split("|") if x)
    empty_paper = {p["pmid"]: ctx.empty(p["pmid"]) for p in papers}
    asked = askers(papers, {p["pmid"]: p["release_at_date"] for p in papers})  # the stand-in dates at the date

    def answer(route, s, rel):
        source, kind = OWN[route]
        genes = () if all(empty_paper[x] for x in asked[(route, s, rel)]) else own.get((source, s, rel), ())
        best = "|".join(sorted(set(genes)))
        return (route, s, rel, _status(set(genes)), best, best, 0 if genes else "", "", "", "", source, 0, "", 0)

    qs = sorted({(s, int(p["release_at_date"])) for p in papers for s in p["strings"]})
    rows = [answer("idtrack_none", s, "") for s in sorted({s for s, _ in qs})]
    by_rel = collections.defaultdict(list)
    for s, rel in qs:
        by_rel[rel].append(s)
    for route in ("idtrack_date", "idtrack_date_recorded"):
        rows += [answer(route, s, str(rel)) for rel, syms in sorted(by_rel.items()) for s in syms]
    rows += [answer("idtrack_self", s, str(rel)) for rel, syms in sorted(by_rel.items()) for s in syms]
    base = ("answers", EX.LABEL)
    with _gz(ctx.dst(*base, "answers.tsv.gz")) as fh:
        fh.write("\t".join(A.COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with _gz(ctx.dst(*base, "self_dating.tsv.gz")) as fh:
        fh.write("pmid\trelease_at_date\tband\tmargin\trelease_read\n")
        for p in papers:
            read = "" if empty_paper[p["pmid"]] else p["release_at_date"]
            fh.write(f"{p['pmid']}\t{p['release_at_date']}\t{read}\t\t{read}\n")
    SI.write_json(ctx.dst(*base, "manifest.json"), graph="", graph_bytes=0, version=EX.LABEL, commit="",
                  load_seconds=0, seconds=0, route_seconds={r: 0 for r in A.ROUTES}, questions=len(qs),
                  strings=len({s for s, _ in qs}), papers=len(papers),
                  route={r: f"{src} ({kind})" for r, (src, kind) in OWN.items()})
    d = pd.read_csv(ctx.path("control", "rows.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
    gone = [ctx.empty(g) for g in d["gene_id"]]
    out = {}
    for route, src in CONTROL.items():
        out[route] = ["" if e else a for e, a in zip(gone, d[src])]
        out[f"{route}_status"] = [_status([x for x in a.split("|") if x]) for a in out[route]]
    with _gz(ctx.dst(*base, "control.tsv.gz")) as fh:
        pd.DataFrame(dict(gene_id=d["gene_id"], gene=d["gene"], **out)).to_csv(fh, sep="\t", index=False)


EMPTY = dict(status="unresolved", best="", all="", bridges="", match="", graph_id="", from_databases="", decided_by="",
             fallback=0, notes="", other_readings=0)
"""An answer of `answers.tsv.gz` left empty: no gene, the status of an identifier that leads to no gene."""


@SI.register_emptier("uc_gwas")
def uc_gwas_emptier(ctx):
    """Empties IDTrack's answers that `score.py`, `report.py` and `control.py score` read, under the run's label:
    `answers.tsv.gz` (a question, a string at a release, is asked by the papers `askers` gives, the paper being the
    fold's unit; its answer is left empty, `EMPTY`, only where every such paper lies outside the published half),
    `self_dating.tsv.gz` (each paper's own dating: band, margin and release read empty, as for a list that no release
    counts) and `control.tsv.gz` (a row's unit is its gene id: both genes empty, the status `unresolved`). The
    questions dated by IDTrack itself are found by the papers' datings as the run wrote them. `manifest.json` holds no
    answer and stays."""
    import csv
    import gzip
    import os

    from idtrack_reproducibility.experiments import spine as S

    base = ("answers", S.label())
    papers = read_papers(ctx)
    with gzip.open(ctx.path(*base, "self_dating.tsv.gz"), "rt", newline="") as fh:
        read = {r["pmid"]: r["release_read"] for r in csv.DictReader(fh, delimiter="\t")}
    asked = askers(papers, read)
    empty = {p["pmid"]: ctx.empty(p["pmid"]) for p in papers}

    def answer(r):
        ps = asked.get((r["route"], r["string"], r["release"]))
        return EMPTY if ps and all(empty[x] for x in ps) else None

    def dating(r):
        return dict(band="", margin="", release_read="") if ctx.empty(r["pmid"]) else None

    def control(r):
        return dict(idtrack_id="", idtrack_id_status="unresolved", idtrack_symbol="",
                    idtrack_symbol_status="unresolved") if ctx.empty(r["gene_id"]) else None

    for name, change, quoted in (("answers.tsv.gz", answer, False), ("self_dating.tsv.gz", dating, False),
                                 ("control.tsv.gz", control, True)):
        p = ctx.path(*base, name)
        if os.path.exists(p):
            rewrite_tsv(p, ctx.out(p), change, quoted)
