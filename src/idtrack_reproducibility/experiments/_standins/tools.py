"""The stand-in of the experiment `tools` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI


def answer_rows(lines, answers, empty):
    """The runner's rows (`runner.answer_schema`) of `lines`, each view of a line answered with its genes in `answers`
    ({qid: genes}); a line for which `empty(line)` holds is answered with nothing."""
    from idtrack_reproducibility.families import common as C
    from idtrack_reproducibility.families import lines as L

    rows = []
    for q in lines:
        got = [] if empty(q) else sorted(answers[q["qid"]])
        status = "converted" if len(got) == 1 else "tie" if got else "unresolved"
        flags = C.dumps(dict(no_conversion=not got, no_corresponding=False, no_target=False))
        fr = q.get("from_release")
        for v in L.views(q):
            rows.append(dict(qid=q["qid"], h=C.crc(q["qid"]), view=v, outcome="answer", got=got, apart=[],
                             status=status, tie=len(got) > 1, from_release=None if fr is None else int(fr),
                             fallback=False, flags=flags, seconds=0.0, calls=1))
    return rows


G_SOURCE = ("families", "g", "runs", "ensembl_rest", "stated")
"""Family G's scored folder that stands in for IDTrack's: Ensembl REST as stated, a subject whose answers rest on no
answer of IDTrack, scored by G's own scorer on G's web tier, in the layout of every scored folder of G."""
G_TARGET = ("families", "g", "runs", "idtrack", "stated")
"""Family G's scored folder of IDTrack, which `score` (`idtrack_g`) and `blocks` (`report.scored`, `report.frame`)
read."""


def emptied(outcomes, answers, sealed, score):
    """Family G's rows with every row of a sealed line answered with nothing: an outcome row (`scorer.OUT_COLS`) for
    which `sealed(row)` holds gets the verdict `score(row)` gives the empty answer ((outcome, reason)) and no genes;
    an answer row (`runner.answer_schema`) of such a (qid, view) is an answer of nothing. The rest stay as they are."""
    hit = set()
    outs = []
    for r in outcomes:
        if sealed(r):
            hit.add((r["qid"], r["view"]))
            o, why = score(r)
            r = dict(r, outcome=o, reason=why, n_got=0, got="", status="unresolved", match=None, error_type=None)
        outs.append(r)
    ans = [dict(a, outcome="answer", got=[], apart=[], status="unresolved", match=None, tie=False, error_type=None,
                error_mro=None, error=None, traceback=None) if (a["qid"], a["view"]) in hit else a for a in answers]
    return outs, ans


def family_g(ctx, org, id_lines, units):
    """Family G's scored folder of IDTrack (`G_TARGET`), written from Ensembl REST's (`G_SOURCE`) in its layout:
    `run.json` (REST's record with the label as the commit), `outcomes/*.parquet` and `answers/*.parquet`, each read
    and written again in its own schema. With the sealed units empty, every row of a line whose unit is sealed is
    scored by family G's scorer as the empty answer (`emptied`): the unit is the line's lineage as `blocks` reads it
    (`record.lineage_units` of the gene events, applied to `lines.unit_of`) or, for the id lines `score` reads, as
    `score.line_info` reads it (the Truth's lineage of the id without version); a line sealed by either is emptied.
    REST answers G's web tier only: what `blocks` leaves unrun is the exercise's `not_reached` (`exercise.py`)."""
    import glob
    import json
    import os

    import pyarrow as pa
    import pyarrow.parquet as pq

    from idtrack_reproducibility.experiments.tools import common as E
    from idtrack_reproducibility.experiments.tools import record as RC
    from idtrack_reproducibility.families import common as C

    if os.path.realpath(C.family_dir("g")) != os.path.realpath(ctx.data_path("families", "g")):
        raise SystemExit(f"family G's folder {C.family_dir('g')} is not the data root's: the summaries would not read "
                         "the stand-in")
    src = ctx.data_path(*G_SOURCE, org)
    if not os.path.exists(os.path.join(src, "run.json")):
        raise SystemExit(f"{src} (family G's scored folder of Ensembl REST) is the stand-in's source: it is missing")
    sealed = score = None
    if ctx.sealed_empty:  # G's lines and the gene events are read only to find the rows of the sealed half
        from idtrack_reproducibility.families import lines as L
        from idtrack_reproducibility.families import scorer as S
        from idtrack_reproducibility.families.g import fetch as F
        from idtrack_reproducibility.harness import harness_lib as H
        from idtrack_reproducibility.harness import score as HS

        lines = {q["qid"]: q for q in F.g_lines(org, "local")}
        lineage = RC.lineage_units(gene_events=RC.events(org, E.TARGET, "gene"),
                                   sessions=H.core_tables(org, E.TARGET)[2])
        own = {q["qid"]: units.get(C.base_id(q["id"]), C.base_id(q["id"])) for q in id_lines}
        places = HS.Places(org)

        def sealed(r):
            q = r["qid"]
            u = L.unit_of(lines[q]) if q in lines else r["unit"]
            return ctx.empty(lineage.get(u, u)) or (q in own and ctx.empty(own[q]))

        def score(r):
            if r["qid"] not in lines:
                raise SystemExit(f"{r['qid']} of {src} is no line of family G's sets: it cannot be scored")
            return S.score_line(lines[r["qid"]], r["view"], dict(outcome="answer", got=[], flags=None), places)

    with open(os.path.join(src, "run.json")) as fh:
        run = json.load(fh)
    run.update(commit=EX.LABEL, label=EX.LABEL, run="/".join(G_TARGET + (org,)),
               standin_of="/".join(G_SOURCE + (org,)))
    with open(ctx.data_dst(*G_TARGET, org, "run.json"), "w") as fh:
        json.dump(run, fh, indent=1, sort_keys=True)
    outs = {p: pq.read_table(p) for p in sorted(glob.glob(os.path.join(src, "outcomes", "*.parquet")))}
    answers = {p: pq.read_table(p) for p in C.answer_files(src)}
    o_rows = {p: t.to_pylist() for p, t in outs.items()}
    a_rows = {p: t.to_pylist() for p, t in answers.items()}
    if ctx.sealed_empty:
        flat, a_flat = emptied([r for p in o_rows for r in o_rows[p]], [a for p in a_rows for a in a_rows[p]],
                               sealed, score)
        for rows, new in ((o_rows, iter(flat)), (a_rows, iter(a_flat))):
            for p in rows:
                rows[p] = [next(new) for _ in rows[p]]
    for folder, tables, rows in (("outcomes", outs, o_rows), ("answers", answers, a_rows)):
        for p, t in tables.items():
            path = ctx.data_dst(*G_TARGET, org, folder, os.path.basename(p))
            pq.write_table(pa.Table.from_pylist(rows[p], schema=t.schema), path, compression="zstd")


@SI.register("tools")
def tools(ctx):
    """IDTrack's two routes of `tools/idtrack_routes.py` on G's id lines of the web tier (`lines.id_lines`) are routes
    of the experiment's own (`routes.py`, as `score` computes them): recorded links only is the walk of Ensembl's
    record (`walk`, strict); inferred links the walk where it answers, else the two-line recipe (`recipe`: the id where
    the target lists it, else its name read at the target). The unit of a line is its id's lineage
    (`record.lineage_units` of the id without version, as `score.line_info` reads it). Family G's scored folder of
    IDTrack, which `score` and `blocks` also read, is Ensembl REST's in its place (`family_g`)."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    from idtrack_reproducibility.experiments.tools import common as E
    from idtrack_reproducibility.experiments.tools import lines as LN
    from idtrack_reproducibility.experiments.tools import record as RC
    from idtrack_reproducibility.experiments.tools import routes as RT
    from idtrack_reproducibility.families import common as C
    from idtrack_reproducibility.families import runner as R
    from idtrack_reproducibility.harness.make_queries import Truth

    for org in ctx.organisms:
        if org not in E.ORGANISMS:
            continue
        lines = LN.id_lines(org)
        truth = Truth(org, E.TARGET)
        units = RC.lineage_units(truth)
        walk = {k: a["got"] for k, a in RT.walk(lines, truth).items()}
        recipe = {k: a["got"] for k, a in RT.recipe(lines, truth).items()}

        def empty(q):
            x = C.base_id(q["id"])
            return ctx.empty(units.get(x, x))

        for route, answers in (("inferred", {k: walk[k] or recipe[k] for k in walk}), ("recorded", walk)):
            path = ctx.dst("runs", f"idtrack_{EX.LABEL}_{route}", org, "answers", "shard_0_of_1.0.parquet")
            pq.write_table(pa.Table.from_pylist(answer_rows(lines, answers, empty), schema=R.answer_schema()), path,
                           compression="zstd")
        family_g(ctx, org, lines, units)
