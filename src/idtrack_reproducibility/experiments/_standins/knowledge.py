"""The stand-in of the experiment `knowledge` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

STATUS = {"one": "converted", "several": "tie", "none": "unresolved", "not_a_name": "not_found"}
"""The release-aware baseline's status as IDTrack's."""


def _units(e, places, hg):
    """{(symbol, release or None): the fold's units of the entries that ask it}: an entry of the lists by
    `score.unit_of`, an entry of the places by the unit `places.score` gives it (the committee's gene where the
    committee reads the symbol as one gene, else the symbol); a question without a release is asked for every entry
    of its symbol."""
    import collections

    from idtrack_reproducibility.experiments.knowledge import score as S

    out = collections.defaultdict(set)
    for s, r, u in zip(e["symbol"], e["release_at_date"], S.unit_of(e)):
        out[(s, int(r))].add(u)
        out[(s, None)].add(u)
    for s, r in zip(places["symbol"], places["release_at_date"]):
        ch, _ = hg.authority(s)
        u = sorted(ch)[0] if len(ch) == 1 else s  # as `places.score` computes a unit
        out[(s, int(r))].add(u)
        out[(s, None)].add(u)
    return out


@SI.register("knowledge")
def knowledge(ctx):
    """IDTrack's answers of `knowledge/answers.py`, every (symbol, release at the entry's date) of the two entries
    tables, are the experiment's release-aware baseline (`updaters/release_aware.tsv.gz`: the symbol in Ensembl's
    gene table of that release, walked to the target) for both dated readings (`idtrack_date`,
    `idtrack_date_recorded`), and, for the reading without a release (`idtrack_none`), the genes of the target's
    gene table whose name is the symbol (as written, else without letter case: the baseline's own reading at the
    target). The unit of an entry is its truth's committee identifier, else its second identifier (`score.unit_of`);
    of a place's entry, the committee's one gene of the symbol, else the symbol (`places.score`). A question is asked
    for every entry with its symbol and release: its answer is empty only where every unit that asks it is sealed."""
    import collections
    import gzip
    import io
    import os

    import pandas as pd

    from idtrack_reproducibility.experiments.knowledge import answers as A
    from idtrack_reproducibility.experiments.knowledge import names as N
    from idtrack_reproducibility.experiments.knowledge import paths as P
    from idtrack_reproducibility.harness import harness_lib as H
    from idtrack_reproducibility.target import TARGET

    if os.path.lexists(ctx.path("answers", EX.LABEL, "answers.tsv.gz")):
        return  # one unit, written by an earlier run of the stand-in
    read = lambda p: pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)  # noqa: E731
    e = read(P.tables("entries.tsv.gz"))
    places = read(P.tables("places_entries.tsv.gz")) if os.path.exists(P.tables("places_entries.tsv.gz")) \
        else pd.DataFrame(columns=["symbol", "release_at_date"])
    units = _units(e, places, N.Hgnc())
    base = read(P.updaters("release_aware.tsv.gz"))
    walked = {(s, int(r)): (st, b) for s, r, st, b in zip(base["symbol"], base["from_release"], base["status"],
                                                           base["best"])}
    exact, lower = collections.defaultdict(set), collections.defaultdict(set)
    for gid, row in (H.gtf_genes("homo_sapiens", TARGET, "primary") or {}).items():
        if row["gene_name"]:
            exact[row["gene_name"]].add(gid)
            lower[row["gene_name"].lower()].add(gid)

    def row(route, s, rel, status, genes):
        if units[(s, rel)] and all(ctx.empty(u) for u in units[(s, rel)]):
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
