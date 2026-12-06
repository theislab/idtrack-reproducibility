"""The stand-in of the experiment `tools` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI


def answer_row(q, view, got):
    """The runner's row (`runner.answer_schema`; a column not named here is empty) of the view `view` of the line `q`
    answered with the genes `got` (none: an answer of nothing)."""
    from idtrack_reproducibility.families import common as C

    fr = q.get("from_release")
    return dict(qid=q["qid"], h=C.crc(q["qid"]), view=view, outcome="answer", got=got, apart=[],
                status="converted" if len(got) == 1 else "tie" if got else "unresolved", tie=len(got) > 1,
                from_release=None if fr is None else int(fr), fallback=False,
                flags=C.dumps(dict(no_conversion=not got, no_corresponding=False, no_target=False)), seconds=0.0,
                calls=1)


def answer_rows(lines, answers, empty):
    """The runner's rows (`runner.answer_schema`) of `lines`, each view of a line answered with its genes in `answers`
    ({qid: genes}); a line for which `empty(line)` holds is answered with nothing."""
    from idtrack_reproducibility.families import lines as L

    rows = []
    for q in lines:
        got = [] if empty(q) else sorted(answers[q["qid"]])
        rows += [answer_row(q, v, got) for v in L.views(q)]
    return rows


def id_line_units(org, lines, truth):
    """{qid: unit} of G's id lines `lines` as `score.line_info` reads them: the lineage of the line's id without
    version (`record.lineage_units` of the target's `Truth`, `truth`)."""
    from idtrack_reproducibility.experiments.tools import record as RC
    from idtrack_reproducibility.families import common as C

    units = RC.lineage_units(org, truth)
    return {q["qid"]: units.get(C.base_id(q["id"]), C.base_id(q["id"])) for q in lines}


def g_units(org, own):
    """(G's lines {qid: line}, a function of an outcome row of family G's scored folder of IDTrack giving the units of
    its line in each summary that reads it): `blocks`' unit, the lineage (`record.lineage_units` of the target's gene
    events) of the line's unit (`lines.unit_of`; the row's own `unit` for a line of no set), and, for an id line,
    `score`'s (`own`: `id_line_units`)."""
    from idtrack_reproducibility.experiments.tools import common as E
    from idtrack_reproducibility.experiments.tools import record as RC
    from idtrack_reproducibility.families import lines as L
    from idtrack_reproducibility.families.g import fetch as F
    from idtrack_reproducibility.harness import harness_lib as H

    lines = {q["qid"]: q for q in F.g_lines(org, "local")}
    lineage = RC.lineage_units(org, gene_events=RC.events(org, E.TARGET, "gene"),
                               sessions=H.core_tables(org, E.TARGET)[2])

    def units_of(r):
        q = r["qid"]
        u = L.unit_of(lines[q]) if q in lines else r["unit"]
        return [lineage.get(u, u)] + ([own[q]] if q in own else [])
    return lines, units_of


def replace_rows(table, changes):
    """The pyarrow table `table` with the rows `changes` ({row index: {column: value}}; a column the table lacks is
    none of its) changed, every other value as it was, in its schema."""
    import pyarrow as pa

    for c in dict.fromkeys(c for ch in changes.values() for c in ch if c in table.schema.names):
        i = table.schema.get_field_index(c)
        values = table.column(i).to_pylist()
        for k, ch in changes.items():
            if c in ch:
                values[k] = ch[c]
        table = table.set_column(i, table.schema.field(i), pa.array(values, type=table.schema.field(i).type))
    return table


def write_like(path, out, table):
    """Write the pyarrow table `table` to `out` as the parquet file `path` is written: in its compression (that of its
    first column; `zstd`, the runner's, for a file of no rows)."""
    import pyarrow.parquet as pq

    meta = pq.ParquetFile(path).metadata
    codec = meta.row_group(0).column(0).compression.lower() if meta.num_row_groups else "zstd"
    pq.write_table(table, out, compression="none" if codec == "uncompressed" else codec)


G_SOURCE = ("families", "g", "runs", "ensembl_rest", "stated")
"""Family G's scored folder that stands in for IDTrack's: Ensembl REST as stated, a subject whose answers rest on no
answer of IDTrack, scored by G's own scorer on G's web tier, in the layout of every scored folder of G."""
G_TARGET = ("families", "g", "runs", "idtrack", "stated")
"""Family G's scored folder of IDTrack, which `score` (`idtrack_g`) and `blocks` (`report.scored`, `report.frame`)
read."""


EMPTY_OUTCOME = dict(n_got=0, got="", status="unresolved", match=None, error_type=None)
"""The columns of an outcome row (`scorer.OUT_COLS`) of an answer of nothing, beside the verdict G's scorer gives
it."""
EMPTY_ANSWER = dict(outcome="answer", got=[], apart=[], status="unresolved", match=None, tie=False,
                    final_database=None, error_type=None, error_mro=None, error=None, traceback=None, path=None)
"""The columns of an answer row (`runner.answer_schema`) of an answer of nothing; the others stay as they are."""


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
            r = dict(r, outcome=o, reason=why, **EMPTY_OUTCOME)
        outs.append(r)
    ans = [dict(a, **EMPTY_ANSWER) if (a["qid"], a["view"]) in hit else a for a in answers]
    return outs, ans


def empty_score(org, lines, where):
    """The verdict ((outcome, reason)) family G's scorer gives the empty answer on an outcome row's line, `lines`
    being G's lines; a row of no line of G's sets (in the folder `where`) cannot be scored."""
    from idtrack_reproducibility.families import scorer as S
    from idtrack_reproducibility.harness import score as HS

    places = []

    def score(r):
        if r["qid"] not in lines:
            raise SystemExit(f"{r['qid']} of {where} is no line of family G's sets: it cannot be scored")
        if not places:
            places.append(HS.Places(org))
        return S.score_line(lines[r["qid"]], r["view"], dict(outcome="answer", got=[], flags=None), places[0])
    return score


def g_in_root(ctx, why):
    """Refuse unless family G's folder, where the summaries read it (`families` of the configuration), is the data
    root's own: a stand-in or an emptier writes only there, and a folder elsewhere would be read whole."""
    import os

    from idtrack_reproducibility.families import common as C

    if os.path.realpath(C.family_dir("g")) != os.path.realpath(ctx.data_path("families", "g")):
        raise SystemExit(f"family G's folder {C.family_dir('g')} is not the data root's: {why}")


def family_g(ctx, org, own):
    """Family G's scored folder of IDTrack (`G_TARGET`), written from Ensembl REST's (`G_SOURCE`) in its layout:
    `run.json` (REST's record with the label as the commit), `outcomes/*.parquet` and `answers/*.parquet`, each read
    and written again in its own schema. With the sealed units empty, every row of a line whose unit is sealed is
    scored by family G's scorer as the empty answer (`emptied`): the unit is the line's lineage as `blocks` reads it
    or, for the id lines `score` reads, as `score.line_info` reads it (`g_units`, `own`); a line is emptied where every
    one of its units is sealed, so that no summary's open half moves with it.
    REST answers G's web tier only: what `blocks` leaves unrun is the exercise's `not_reached` (`exercise.py`)."""
    import glob
    import json
    import os

    import pyarrow as pa
    import pyarrow.parquet as pq

    from idtrack_reproducibility.families import common as C

    g_in_root(ctx, "the summaries would not read the stand-in")
    src = ctx.data_path(*G_SOURCE, org)
    if not os.path.exists(os.path.join(src, "run.json")):
        raise SystemExit(f"{src} (family G's scored folder of Ensembl REST) is the stand-in's source: it is missing")
    sealed = score = None
    if ctx.sealed_empty:  # G's lines and the gene events are read only to find the rows of the sealed half
        lines, units_of = g_units(org, own)
        score = empty_score(org, lines, src)

        def sealed(r):
            return all(ctx.empty(u) for u in units_of(r))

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
    from idtrack_reproducibility.experiments.tools import routes as RT
    from idtrack_reproducibility.families import runner as R
    from idtrack_reproducibility.harness.make_queries import Truth

    for org in ctx.organisms:
        if org not in E.ORGANISMS:
            continue
        lines = LN.id_lines(org)
        truth = Truth(org, E.TARGET)
        own = id_line_units(org, lines, truth)
        walk = {k: a["got"] for k, a in RT.walk(lines, truth).items()}
        recipe = {k: a["got"] for k, a in RT.recipe(lines, truth).items()}

        def empty(q):
            return ctx.empty(own[q["qid"]])

        for route, answers in (("inferred", {k: walk[k] or recipe[k] for k in walk}), ("recorded", walk)):
            path = ctx.dst("runs", f"idtrack_{EX.LABEL}_{route}", org, "answers", "shard_0_of_1.0.parquet")
            pq.write_table(pa.Table.from_pylist(answer_rows(lines, answers, empty), schema=R.answer_schema()), path,
                           compression="zstd")
        family_g(ctx, org, own)


@SI.register_emptier("tools")
def empty(ctx):
    """IDTrack's answers that `score` and `blocks` read: the two routes of `tools/idtrack_routes.py`,
    `runs/idtrack_<label>_<route>/<organism>/answers/shard_0_of_1.0.parquet` (the adapter's record beside them,
    `load_0_of_1.json`, and the graph's folder `runs/idtrack_<label>_graph` hold no answer and are left as they are),
    and family G's scored folder of IDTrack (`G_TARGET`: `outcomes/*.parquet` and the answer files; its record and
    G's own reports, which no summary reads, are left as they are). A route's row of an id line whose unit, the
    lineage of its id as `score.line_info` reads it (`id_line_units`), lies outside the published half answers
    nothing (`answer_row` of no gene). In G's folder, an outcome row whose line's units in every summary that reads it
    (`g_units`: `blocks`' lineage of the line's unit, and `score`'s for an id line) all lie outside the published half
    gets the verdict G's scorer gives the empty answer and no genes, and its (line, view)'s answer rows answer nothing
    (`emptied`'s columns, `EMPTY_OUTCOME`, `EMPTY_ANSWER`). Every other row stays as it was, in each file's schema and
    compression."""
    import glob
    import os

    import pyarrow.parquet as pq

    from idtrack_reproducibility.experiments import spine as S
    from idtrack_reproducibility.experiments.tools import common as E
    from idtrack_reproducibility.experiments.tools import lines as LN
    from idtrack_reproducibility.families import common as C
    from idtrack_reproducibility.harness.make_queries import Truth

    g_in_root(ctx, "the summaries would read IDTrack's answers in it whole")
    for org in ctx.organisms or E.ORGANISMS:
        if org not in E.ORGANISMS:
            continue
        lines = LN.id_lines(org)
        by_qid = {q["qid"]: q for q in lines}
        own = id_line_units(org, lines, Truth(org, E.TARGET))
        for route in ("inferred", "recorded"):
            path = ctx.path("runs", f"idtrack_{S.label()}_{route}", org, "answers", "shard_0_of_1.0.parquet")
            if not os.path.exists(path):
                continue
            t = pq.read_table(path)
            changes = {}
            for k, (q, v) in enumerate(zip(t.column("qid").to_pylist(), t.column("view").to_pylist())):
                if q in own and ctx.empty(own[q]):
                    row = answer_row(by_qid[q], v, [])
                    changes[k] = {c: row.get(c) for c in t.schema.names}
            write_like(path, ctx.out(path), replace_rows(t, changes))
        folder = ctx.data_path(*G_TARGET, org)
        if not os.path.exists(os.path.join(folder, "run.json")):
            continue
        g_lines, units_of = g_units(org, own)
        score = empty_score(org, g_lines, folder)
        hit = set()
        for path in sorted(glob.glob(os.path.join(folder, "outcomes", "*.parquet"))):
            t = pq.read_table(path)
            changes = {}
            for k, r in enumerate(t.select(["qid", "view", "unit"]).to_pylist()):
                if all(ctx.empty(u) for u in units_of(r)):
                    hit.add((r["qid"], r["view"]))
                    outcome, reason = score(r)
                    changes[k] = dict(EMPTY_OUTCOME, outcome=outcome, reason=reason)
            write_like(path, ctx.out(path), replace_rows(t, changes))
        for path in C.answer_files(folder):
            t = pq.read_table(path)
            changes = {k: EMPTY_ANSWER for k, r in enumerate(t.select(["qid", "view"]).to_pylist())
                       if (r["qid"], r["view"]) in hit}
            write_like(path, ctx.out(path), replace_rows(t, changes))
