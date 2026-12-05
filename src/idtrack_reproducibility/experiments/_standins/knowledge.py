"""The stand-in of the experiment `knowledge` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import _standins as SI

STATUS = {"one": "converted", "several": "tie", "none": "unresolved", "not_a_name": "not_found"}
"""The release-aware baseline's status as IDTrack's."""


def _units(e, places, hg):
    """{(symbol, release or None): the fold's units of the entries that ask it}: an entry of the lists by
    `score.unit_of`, an entry of the places by `fold.place_unit`, as `places.score` gives it; a question without a
    release is asked for every entry of its symbol."""
    import collections

    from idtrack_reproducibility.experiments.knowledge import score as S

    out = collections.defaultdict(set)
    for s, r, u in zip(e["symbol"], e["release_at_date"], S.unit_of(e)):
        out[(s, int(r))].add(u)
        out[(s, None)].add(u)
    for s, r in zip(places["symbol"], places["release_at_date"]):
        u = FO.place_unit(s, hg.authority(s)[0])
        out[(s, int(r))].add(u)
        out[(s, None)].add(u)
    return out


def question_units():
    """{(symbol, release or None): the fold's units of the entries that ask it} (`_units`) of the two entries tables,
    read as the summaries read them."""
    import os

    import pandas as pd

    from idtrack_reproducibility.experiments.knowledge import names as N
    from idtrack_reproducibility.experiments.knowledge import paths as P

    read = lambda p: pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)  # noqa: E731
    e = read(P.tables("entries.tsv.gz"))
    places = read(P.tables("places_entries.tsv.gz")) if os.path.exists(P.tables("places_entries.tsv.gz")) \
        else pd.DataFrame(columns=["symbol", "release_at_date"])
    return _units(e, places, N.Hgnc())


def all_empty(units, empty):
    """Whether the answer to a question asked for `units` is left empty: it has a unit and every one is."""
    return bool(units) and all(empty(u) for u in units)


@SI.register("knowledge")
def knowledge(ctx):
    """IDTrack's answers of `knowledge/answers.py`, every (symbol, release at the entry's date) of the two entries
    tables, are the experiment's release-aware baseline (`updaters/release_aware.tsv.gz`: the symbol in Ensembl's
    gene table of that release, walked to the target) for both dated readings (`idtrack_date`,
    `idtrack_date_recorded`), and, for the reading without a release (`idtrack_none`), the genes of the target's
    gene table whose name is the symbol (as written, else without letter case: the baseline's own reading at the
    target). The unit of an entry is its truth's committee identifier, else its second identifier (`score.unit_of`);
    of a place's entry, the committee's one gene of the symbol, else the symbol (`fold.place_unit`). A question is asked
    for every entry with its symbol and release: its answer is empty only where every unit that asks it is sealed."""
    import collections
    import gzip
    import io
    import os

    import pandas as pd

    from idtrack_reproducibility.experiments.knowledge import answers as A
    from idtrack_reproducibility.experiments.knowledge import paths as P
    from idtrack_reproducibility.harness import harness_lib as H
    from idtrack_reproducibility.target import TARGET

    if os.path.lexists(ctx.path("answers", EX.LABEL, "answers.tsv.gz")):
        return  # one unit, written by an earlier run of the stand-in
    units = question_units()
    base = pd.read_csv(P.updaters("release_aware.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
    walked = {(s, int(r)): (st, b) for s, r, st, b in zip(base["symbol"], base["from_release"], base["status"],
                                                           base["best"])}
    exact, lower = collections.defaultdict(set), collections.defaultdict(set)
    for gid, row in (H.gtf_genes("homo_sapiens", TARGET, "primary") or {}).items():
        if row["gene_name"]:
            exact[row["gene_name"]].add(gid)
            lower[row["gene_name"].lower()].add(gid)

    def row(route, s, rel, status, genes):
        if all_empty(units[(s, rel)], ctx.empty):
            genes = ()
        genes = sorted(genes)
        if not genes and status in ("converted", "tie"):
            status = "unresolved"
        return dict(route=route, symbol=s, from_release="" if rel is None else rel, status=status,
                    best="|".join(genes), all="|".join(genes), bridges=0 if genes else "", match="", fallback=0,
                    notes="")

    qs = A.questions()
    out = []
    for s in sorted({s for s, _ in qs}):
        genes = exact.get(s) or lower.get(s.lower()) or set()
        out.append(row("idtrack_none", s, None, "converted" if len(genes) == 1 else "tie" if genes else "not_found",
                       genes))
    by_rel = collections.defaultdict(list)
    for s, rel in qs:
        by_rel[rel].append(s)
    for rel, syms in sorted(by_rel.items()):
        for route in ("idtrack_date", "idtrack_date_recorded"):
            for s in syms:
                st, best = walked[(s, rel)]
                out.append(row(route, s, rel, STATUS[st], [x for x in best.split("|") if x]))
    path = ctx.dst("answers", EX.LABEL, "answers.tsv.gz")
    with io.TextIOWrapper(gzip.GzipFile(path, "wb", mtime=0), encoding="utf-8") as fh:
        fh.write("\t".join(A.COLUMNS) + "\n")
        for r in out:
            fh.write("\t".join(str(r[c]) for c in A.COLUMNS) + "\n")
    SI.write_json(ctx.dst("answers", EX.LABEL, "manifest.json"), questions=len(qs), answers=len(out),
                  route="the release-aware baseline; without a release, the target's gene names")


EMPTY = dict(status="unresolved", best="", all="", bridges="", match="", fallback="0", notes="")
"""The fields of an emptied answer: no gene, the status the stand-in writes for an answer it leaves empty."""


@SI.register_emptier("knowledge")
def knowledge_emptier(ctx):
    """IDTrack's answers (`answers/<label>/answers.tsv.gz`, read by `score` and `places_score`) with the answer to
    every (symbol, release) whose entries' units all lie outside the half the code publishes left empty (`EMPTY`:
    status `unresolved`, no gene, bridge, match, fallback or note), every other row as it is. The units of a question
    are those of every entry that asks it (`question_units`: an entry of the lists by `score.unit_of`, of the places
    by `fold.place_unit`; a reading without a release is asked for every entry of its symbol). The manifest beside
    holds no answer and stays."""
    import gzip
    import os

    from idtrack_reproducibility.experiments import spine as S
    from idtrack_reproducibility.experiments.knowledge import answers as A

    path = ctx.path("answers", S.label(), "answers.tsv.gz")
    if not os.path.exists(path):
        return
    units = question_units()
    with gzip.open(path, "rt", newline="") as fh:
        lines = fh.read().split("\n")
    head = lines[0].split("\t")
    assert tuple(head) == A.COLUMNS, head
    at = {c: head.index(c) for c in head}
    for i, line in enumerate(lines[1:], 1):
        f = line.split("\t")
        rel = f[at["from_release"]] if line else ""
        if line and all_empty(units.get((f[at["symbol"]], int(rel) if rel else None), ()), ctx.empty):
            for c, v in EMPTY.items():
                f[at[c]] = v
            lines[i] = "\t".join(f)
    with gzip.GzipFile(ctx.out(path), "wb", mtime=0) as fh:
        fh.write("\n".join(lines).encode())
