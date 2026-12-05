"""The stand-in of the experiment `sequence` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

DECIDED = {"gene_record": "record", "transcript_record": "content", "inferred": "place"}
"""The kind that decides by each route of the stand-in (IDTrack's words: `results.ROUTES`, `results.DECIDED_BY`)."""


def answer(gene, release, bridges, genes, route):
    """One line of `sequence/answers.py`'s file: an answer of the genes `genes` (empty: none) resting on `route`, in
    its keys and order."""
    best = sorted(genes)
    return dict(gene_id=gene, release=release, bridges_allowed=bridges,
                status="converted" if len(best) == 1 else "tie" if best else "unresolved", reasons=[],
                tie=len(best) > 1, decided_by=DECIDED[route] if best else None, graph_id=gene, from_release=release,
                fallback=False,
                candidates=[dict(gene=g, target=g, best=True, bridges=0, bridge_gap=None, history_steps=None,
                                 route=route, final_confidence=None, display_name=None, display_rank=None, kinds=[],
                                 history=[]) for g in best],
                bridges_taken=[], seconds=0.0)


def harness(ctx, org):
    """The harness's answers (`sequence:harness`, the runner's schema): every line of the harness's sets, in each of
    its views, answered with nothing (the null rule: no route of the experiment's own answers the families' lines)."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    from idtrack_reproducibility.families import common as C
    from idtrack_reproducibility.families import lines as L
    from idtrack_reproducibility.families import runner as R

    lines, _, _ = L.load("harness", org)
    flags = C.dumps(dict(no_conversion=True, no_corresponding=False, no_target=False))
    rows = [dict(qid=q["qid"], h=C.crc(q["qid"]), view=v, outcome="answer", got=[], apart=[], status="unresolved",
                 tie=False, fallback=False, flags=flags, seconds=0.0, calls=1)
            for q in sorted(lines, key=lambda q: q["qid"]) for v in L.views(q)]
    path = ctx.dst("harness", EX.LABEL, org, "answers", "shard_0_of_1.0.parquet")
    pq.write_table(pa.Table.from_pylist(rows, schema=R.answer_schema()), path, compression="zstd")


@SI.register("sequence")
def sequence(ctx):
    """IDTrack's answers of `sequence/answers.py`, every retired id of the units (`queries.tsv.gz`) asked from its last
    release to the target with inferred links and with Ensembl's history alone, are routes of the experiment's own
    that `score` also reads: the gene-level record walked to the target (`walk`, `Truth.walk_fwd`), where it ends the
    record's second tier walked on (`tier2`, `units.SecondTier`), both as `score.answers` computes them; with inferred
    links, where both end, the gene at the old gene's place (`place_rule`, the place table's `place_named`), as an
    inferred route. The harness's answers are null (`harness`). The unit of an id is its lineage, the units' `lineage`
    (carried into `sequence.tsv.gz`, which `score` halves by)."""
    import gzip
    import io
    import json

    from idtrack_reproducibility.experiments.sequence import pipeline as P
    from idtrack_reproducibility.experiments.sequence import steps as ST
    from idtrack_reproducibility.experiments.sequence import units as U
    from idtrack_reproducibility.harness import harness_lib as H

    T = P.TARGET
    for org in ctx.organisms:
        q = [r for r in H.read_tsv(ctx.path("products", "full", org, "queries.tsv.gz"))
             if "retired" in r["roles"].split(";")]
        place = {(r["gene_id"], int(r["release"])): sorted(set(r["place_named"].split(";")) - {""})
                 for r in H.read_tsv(ctx.path("products", "full", org, "place.tsv.gz")) if int(r["target"]) == T}
        units = U.Units(org, T)
        tier2 = U.SecondTier(org, units.T)
        path = ctx.dst("products", "full", org, f"answers_{EX.LABEL}.jsonl.gz")
        with io.TextIOWrapper(gzip.GzipFile(path, "wb", mtime=0)) as fo:
            for r in q:
                g, L = r["gene_id"], int(r["release"])
                walk = set(units.T.walk_fwd(g, L, T, strict=False))
                nxt, t2 = tier2.successors(g, L)
                t2_at = set().union(*(units.T.walk_fwd(y, nxt, T, strict=False) for y in t2)) if t2 else set()
                for bridges in (True, False):
                    genes, route = ((walk, "gene_record") if walk else (t2_at, "transcript_record") if t2_at
                                    else (set(place.get((g, L), ())) if bridges else set(), "inferred"))
                    if ctx.empty(r["lineage"]):
                        genes = set()
                    fo.write(json.dumps(answer(g, L, bridges, genes, route)) + "\n")
        SI.write_json(ctx.dst("products", "full", org, f"answers_{EX.LABEL}.json"), organism=org, calls=2 * len(q),
                      route="the record walked (gene level, then the second tier); with inferred links the place")
        if org in ST.HARNESS_ORGANISMS:
            harness(ctx, org)
