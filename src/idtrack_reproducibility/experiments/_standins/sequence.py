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


def null_row(qid, view):
    """A row of the harness's answers (`runner.answer_schema`; a column not named here is empty) that answers
    nothing."""
    from idtrack_reproducibility.families import common as C

    return dict(qid=qid, h=C.crc(qid), view=view, outcome="answer", got=[], apart=[], status="unresolved", tie=False,
                fallback=False, flags=C.dumps(dict(no_conversion=True, no_corresponding=False, no_target=False)),
                seconds=0.0, calls=1)


def retired(path):
    """The rows of the retired ids of the units (`queries.tsv.gz`), which `answers.py` asks."""
    from idtrack_reproducibility.harness import harness_lib as H

    return [r for r in H.read_tsv(path) if "retired" in r["roles"].split(";")]


def lineage_of(row):
    """The unit of a retired id: its lineage, the units' `lineage` (carried into `sequence.tsv.gz`, which `score`
    halves by)."""
    return row["lineage"]


def harness(ctx, org):
    """The harness's answers (`sequence:harness`, the runner's schema): every line of the harness's sets, in each of
    its views, answered with nothing (the null rule: no route of the experiment's own answers the families' lines)."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    from idtrack_reproducibility.families import lines as L
    from idtrack_reproducibility.families import runner as R

    lines, _, _ = L.load("harness", org)
    rows = [null_row(q["qid"], v) for q in sorted(lines, key=lambda q: q["qid"]) for v in L.views(q)]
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
        q = retired(ctx.path("products", "full", org, "queries.tsv.gz"))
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
                    if ctx.empty(lineage_of(r)):
                        genes = set()
                    fo.write(json.dumps(answer(g, L, bridges, genes, route)) + "\n")
        SI.write_json(ctx.dst("products", "full", org, f"answers_{EX.LABEL}.json"), organism=org, calls=2 * len(q),
                      route="the record walked (gene level, then the second tier); with inferred links the place")
        if org in ST.HARNESS_ORGANISMS:
            harness(ctx, org)


def target_lineages(path):
    """{retired id: its lineage} of the retired ids judged at the target in `sequence.tsv.gz` (`path`), the release
    read being the last one `score.Products` holds for the id, as `score.undetermined` reads a harness line's unit."""
    from idtrack_reproducibility.experiments.sequence import pipeline as P
    from idtrack_reproducibility.harness import harness_lib as H

    seq = {(r["gene_id"], int(r["release"]), int(r["target"])): r for r in H.read_tsv(path)}
    out = {}
    for (g, _, t), r in seq.items():
        if t == P.TARGET and "retired" in r["roles"].split(";"):
            out[g] = lineage_of(r)
    return out


@SI.register_emptier("sequence")
def empty(ctx):
    """IDTrack's answers that `score`, `score_no_harness` and `score_ensembl` read,
    `products/full/<organism>/answers_<label>.jsonl.gz` (the record beside them, `answers_<label>.json`, holds no
    answer and is left as it is), and the harness's answers that `harness_score` reads,
    `harness/<label>/<organism>/answers/*.parquet`. An answer of a retired id whose lineage (`lineage_of`, the units'
    `lineage`) lies outside the published half is the answer of no gene (`answer` of nothing: status `unresolved`, no
    candidate, nothing decided); a harness line whose id (without version) is a retired id judged at the target and
    which is asked to the target, the lines `score.undetermined` reads, is answered with nothing (`null_row`) where
    that id's lineage (`target_lineages`) lies outside the published half. Every other line and row is copied as it
    was."""
    import gzip
    import json
    import os

    import pyarrow.parquet as pq

    from idtrack_reproducibility.experiments import spine as S
    from idtrack_reproducibility.experiments._standins import tools as TL
    from idtrack_reproducibility.experiments.sequence import pipeline as P
    from idtrack_reproducibility.experiments.sequence import steps as ST
    from idtrack_reproducibility.families import common as C
    from idtrack_reproducibility.families import lines as L

    label = S.label()
    for org in ctx.organisms or P.ORGANISMS:
        base = ("products", "full", org)
        path = ctx.path(*base, f"answers_{label}.jsonl.gz")
        if os.path.exists(path):
            unit = {(r["gene_id"], int(r["release"])): lineage_of(r)
                    for r in retired(ctx.path(*base, "queries.tsv.gz"))}
            with gzip.open(path, "rt", newline="") as fh, SI.gzip_text(ctx.out(path)) as fo:
                for line in fh:
                    r = json.loads(line) if line.strip() else None
                    u = unit.get((r["gene_id"], int(r["release"]))) if r else None
                    if r and u and ctx.empty(u):
                        line = json.dumps(answer(r["gene_id"], r["release"], r["bridges_allowed"], (),
                                                 "inferred")) + "\n"
                    fo.write(line)
        files = C.answer_files(ctx.path("harness", label, org)) if org in ST.HARNESS_ORGANISMS else []
        if not files:
            continue
        lineage = target_lineages(ctx.path(*base, "sequence.tsv.gz"))
        unit = {}
        for q in L.load("harness", org)[0]:
            g = str(q.get("id") or "").split(".")[0]
            if q.get("to_release") == P.TARGET and g in lineage:
                unit[q["qid"]] = lineage[g]
        for path in files:
            t = pq.read_table(path)
            changes = {}
            for k, (q, v) in enumerate(zip(t.column("qid").to_pylist(), t.column("view").to_pylist())):
                if q in unit and ctx.empty(unit[q]):
                    row = null_row(q, v)
                    changes[k] = {c: row.get(c) for c in t.schema.names}
            TL.write_like(path, ctx.out(path), TL.replace_rows(t, changes))
