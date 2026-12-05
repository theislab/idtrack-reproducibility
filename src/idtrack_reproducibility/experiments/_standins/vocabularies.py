"""The stand-in of the experiment `vocabularies` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

ROUTES = ("idtrack_recorded", "idtrack_inferred")
DATING = ["list_id", "kind", "n", "band", "margin", "found", "not_found", "top"]


def _gz(path):
    """A gzip text file without the time of writing in its header: the same rows give the same bytes."""
    import gzip
    import io
    return io.TextIOWrapper(gzip.GzipFile(path, "wb", mtime=0), newline="")


@SI.register("vocabularies")
def vocabularies(ctx):
    """IDTrack's answers of `vocabularies/answers.py idtrack` are the experiment's own walk of Ensembl's record
    (`answers.py walk`, the same schema), for both IDTrack routes: the fates of the vocabularies' gene-id tokens
    (`fate_walk.tsv.gz`) and the coverage of each release's identifiers (`coverage_walk_<R>.tsv.gz`). The fates'
    questions are those of `answers.fate_queries`; the walk answers no symbol token, so those get no answer.
    IDTrack's dating of every list is the null rule: a row per list and kind as `answers.py` asks them, its band
    empty. The fold's unit is the identifier string (the files' `fold`: `fold.fold(<query>)`, which `score.py` splits
    by); every answer to a string sealed as drawn is left empty."""
    import csv
    import gzip

    from idtrack_reproducibility import config as CFG
    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments.vocabularies import answers as A
    from idtrack_reproducibility.experiments.vocabularies import roster
    from idtrack_reproducibility.experiments.vocabularies.date import read_tokens
    from idtrack_reproducibility.experiments.vocabularies.profiles import Presence
    from idtrack_reproducibility.target import TARGET

    data = CFG.get().root  # the steps' `{data}`: the modules read `<data>/experiments/vocabularies/`
    ans = ("derived", "answers")

    def line(r, route):
        empty = ctx.empty(r["query"])
        r = dict(r, route=route, detail="walk", **({"answer": "", "status": "none"} if empty else {}))
        return "\t".join(str(r.get(c, "")) for c in A.COLUMNS) + "\n"

    walk = {}
    with gzip.open(ctx.path(*ans, "fate_walk.tsv.gz"), "rt", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            walk[(r["list_id"], r["query"])] = r
    by = {}
    for lid, tok, r, kind in A.fate_queries(data, Presence(data, "homo_sapiens")):
        by.setdefault((lid, r), []).append((tok, kind))
    with _gz(ctx.dst(*ans, f"fate_idtrack_{EX.LABEL}.tsv.gz")) as fh:
        fh.write("\t".join(A.COLUMNS) + "\n")
        for (lid, r), toks in by.items():
            for route in ROUTES:
                for tok, kind in toks:
                    row = walk[(lid, tok)] if kind == "gene_id" else dict(
                        piece="fate", list_id=lid, query=tok, from_release=r, to_release=TARGET, status="none",
                        fold=FO.fold(tok))
                    fh.write(line(row, route))
    for R in roster.design()["coverage"]["releases"]:
        with _gz(ctx.dst(*ans, f"coverage_{R}_idtrack_{EX.LABEL}.tsv.gz")) as fh:
            fh.write("\t".join(A.COLUMNS) + "\n")
            for route in ROUTES:
                with gzip.open(ctx.path(*ans, f"coverage_walk_{R}.tsv.gz"), "rt", newline="") as fi:
                    for r in csv.DictReader(fi, delimiter="\t"):
                        fh.write(line(r, route))
    rows = []
    for row in roster.read():
        try:
            toks = read_tokens(data, row["list_id"])
        except FileNotFoundError:
            continue
        for kind in ("gene_id", "symbol"):
            items = [t["token"] for t in toks if t["kind"] == kind and t["organism"] == "homo_sapiens"]
            if items and row["organism"].startswith("homo_sapiens"):
                rows.append(dict(list_id=row["list_id"], kind=kind, n=len(items), band="", margin="", found="",
                                 not_found="", top=""))
    with open(ctx.dst(*ans, f"dating_idtrack_{EX.LABEL}.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, DATING, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

