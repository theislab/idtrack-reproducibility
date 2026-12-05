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

    with gzip.open(ctx.path("tables", "papers.tsv.gz"), "rt", newline="") as fh:
        papers = [dict(p, strings=p["strings"].split("|")) for p in csv.DictReader(fh, delimiter="\t")]
    own_routes = {r for r, _ in OWN.values()}
    own = {}
    with gzip.open(ctx.path("routes", "answers.tsv.gz"), "rt", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["route"] in own_routes:
                own[(r["route"], r["string"], r["release"])] = tuple(x for x in r["answer"].split("|") if x)
    empty_paper = {p["pmid"]: ctx.empty(p["pmid"]) for p in papers}
    asked = collections.defaultdict(set)  # (undated or dated, string, release) -> the papers that ask it
    for p in papers:
        for s in p["strings"]:
            asked[("undated", s, "")].add(p["pmid"])
            asked[("dated", s, p["release_at_date"])].add(p["pmid"])

    def answer(route, s, rel):
        source, kind = OWN[route]
        key = ("undated" if kind == "undated" else "dated", s, rel)
        genes = () if all(empty_paper[x] for x in asked[key]) else own.get((source, s, rel), ())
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
