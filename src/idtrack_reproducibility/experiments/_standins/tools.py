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


@SI.register("tools")
def tools(ctx):
    """IDTrack's two routes of `tools/idtrack_routes.py` on G's id lines of the web tier (`lines.id_lines`) are routes
    of the experiment's own (`routes.py`, as `score` computes them): recorded links only is the walk of Ensembl's
    record (`walk`, strict); inferred links the walk where it answers, else the two-line recipe (`recipe`: the id where
    the target lists it, else its name read at the target). The unit of a line is its id's lineage
    (`record.lineage_units` of the id without version, as `score.line_info` reads it). Family G's scored folder of
    IDTrack (`families/g/runs/idtrack/stated/<organism>/`), which `score` and `blocks` also read, lies outside the
    experiment's folder and is no stand-in of this module."""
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
