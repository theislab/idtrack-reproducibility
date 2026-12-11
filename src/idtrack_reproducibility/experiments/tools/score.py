"""Every route on the same lines, scored by the common scorer; the experiment's tables (no network).

Usage: python -m idtrack_reproducibility.experiments.tools.score --idtrack-version <label> [--organisms <o,...>]
                                                                [--bootstrap 1000]

The lines: G's id lines of the web tier that Ensembl REST can pose (`routes.posed`), asked to G's release
(`families/g/likeforlike.TARGET`). Every route answers at one release, REST's (`common.REST_RELEASE`, which is the
shared target `target.TARGET`): a line asked to G's release whose truth differs between the two (G's `likeforlike` table
at REST's release) is left out for every route and counted (`equal_truth`), so every route is scored on exactly the same
lines. The routes: those of `routes` (from the stores and the stored tables), IDTrack's answers to G's lines
(`idtrack_g`: the IDTrack the run installs, the answers G's tables publish, read from G's scored folder, whose commit
the spine checks before the step starts), and IDTrack of the version asked by `idtrack_routes` with inferred links
(`idtrack_<v>_inferred`) and recorded links only (`idtrack_<v>_recorded`).

Every subject is judged on the set its documented call returns, by one test (`families/scorer.score_line` under the
view `all`): the answer is right when it is exactly the truth's genes. For every route of `routes` that is the one set
it returns; for IDTrack it is its answer, `result.targets("best")` (`ANSWER`: the families store it as the view `best`
of every line; a tie gives every gene of the tie). Beside each IDTrack route, the route `<route>_listing` (`LISTING`)
judges IDTrack's listing of every gene a statement names, `result.targets("all")`, by the same test. Every route's row
also carries its answer judged by the lenient test (`lenient`: the view `best`, a non-empty part of the truth's genes,
or nothing where the truth is nothing), counted beside the exact test in every summary (`right_lenient`,
`rate_lenient`, `rate_lenient_und_wrong`). A wrong answer is classed by what it holds (`wrong_kind`): nothing, a part
of the truth's genes (`wrong_incomplete`), every gene of the truth and others (`wrong_more`, more genes than the
truth), or another gene (`wrong_other`).

Every line carries its lineage's unit (the cluster of every bootstrap) and its fold (`experiments/fold.py`): every
route is summarised for the open half, the sealed half and both (`fold.halves` per cell; column `half`), each row with
its judged units (`judged_units`, the lineages) and the lineages left out of the sealed half as seen (`seen_left_out`).
Each table's rows of IDTrack's routes (`idtrack_g`, the version asked and their listings; no route here is composed,
`routes.ROUTE_SOURCES`) on the sealed half and both, with those of
every route compared with them, lie in its sealed twin `<table>_sealed.tsv` (`experiments/sealed_twin.py`); the
published table holds the rest.
Every line of task a also carries the tier of Ensembl's record that gives it a successor (`record`: gene,
transcript or translation, none) and the region of the id at its release (primary assembly, patch or haplotype, not
in the release's GTF).

Outcomes per line and route: `<experiments>/tools/runs/<route>/<organism>/outcomes.parquet`. Tables in
`<experiments>/tools/tables/`: `followed.tsv` (organism x route x subset x block: lines, right, wrong split into
nothing answered / an incomplete answer / more genes than the truth / another gene, undetermined, error, the rate on
decided lines and with undetermined counted wrong, Wilson intervals and a bootstrap over the lines' units, ids, and the
same answers under the lenient test), `followed_by_distance.tsv`,
`followed_by_successor.tsv`, `requests.tsv` (requests per id of the followed service), `adds.tsv` (what inferred
links change).

The lines hold old ids (task a) and current ids (task b) together, and every line's outcome carries its block
(`block`, `classes.block`: `history`, the old ids; `no_history`, the current ids; `at_earlier_release`).
`followed.tsv`, `followed_by_distance.tsv`, `followed_by_successor.tsv`, `followed_by_region.tsv` and `paired.tsv`
carry the column `block` (`by_block`): `all` (every line: the cells over the lines as a whole) and, beside them, one
row per block of the lines, each cell with its own halves, judged units, lineages left out as seen and bootstrap over
the lineages, and in the sealed twin by the same rule; `readings.tsv` (both halves, no answer of IDTrack) carries it
too, so that its counts are read on the lines a panel of the followed table draws. `followed_by_tier.tsv` (task a
alone), `adds.tsv` and `requests.tsv` (every line together) have no such column.
"""
import argparse
import collections
import json
import os
import types

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as ST
from idtrack_reproducibility.experiments.tools import classes as K
from idtrack_reproducibility.experiments.tools import common as E
from idtrack_reproducibility.experiments.tools import lines as LN
from idtrack_reproducibility.experiments.tools import record as RC
from idtrack_reproducibility.experiments.tools import routes as RT

SUBSETS = ("all", "a1+astar")
COUNTED = ("right", "wrong", "error")  # the outcomes of a decided line
EXPERIMENT = "tools"
ALL = "all"  # the block of every line (`by_block`)
ANSWER = "best"  # IDTrack's answer, `result.targets("best")`: the view the families store it under
LISTING = "all"  # IDTrack's listing of every gene a statement names, `result.targets("all")`
LISTED = "_listing"  # the suffix of the route that judges IDTrack's listing
LENIENT = "best"  # the view whose test is lenient (`harness/score.py`: a part of the truth's genes)
WRONG = ("wrong_nothing", "wrong_incomplete", "wrong_more", "wrong_other")
DIST_BINS = ((0, 0), (1, 5), (6, 15), (16, 30), (31, 10_000))
ROUTES = {
    "rest_one": lambda c: RT.rest_one(c.lines, c.organism),
    "rest_followed": lambda c: RT.rest_followed(c.lines, c.organism),
    "rest_followed_target": lambda c: RT.rest_followed(c.lines, c.organism, c.at_target),
    "converter_rows": lambda c: RT.converter_rows(c.lines, c.truth),
    "converter_all": lambda c: RT.converter_all(c.lines, c.truth),
    "converter_best": lambda c: RT.converter_best(c.lines, c.truth, c.scores),
    "walk": lambda c: RT.walk(c.lines, c.truth),
    "recipe": lambda c: RT.recipe(c.lines, c.truth),
    "hca_rule": lambda c: RT.hca_rule(c.lines, c.truth, c.gene_events),
    "nothing": lambda c: RT.nothing(c.lines),
    "geneslator": lambda c: RT.geneslator(c.lines, c.organism, c.geneslator) if c.geneslator else None,
}
"""Every route scored beside IDTrack's (`idtrack_g` and the version asked, which are IDTrack's by name): its name and
what answers the lines from the readings of `score_organism` (`c`: the lines, the organism, the truth, the ids of the
target's GTF, the gene events and their scored steps, and Geneslator's folder where the organism has a database; None
where the route has no answer for the organism). `score_organism` scores these routes and no other, and each name is
declared with its sources in `routes.ROUTE_SOURCES` (tests/test_experiment_tools.py): a table classes the route of
every row when it is written (`routes.sealed`), so a route without its sources would end the step at its first
table."""


def dist_bin(d):
    if d is None:
        return "none"
    for lo, hi in DIST_BINS:
        if lo <= d <= hi:
            return f"{lo}-{hi}" if hi < 10_000 else f"{lo}+"
    return "?"


def view_of(line):
    from idtrack_reproducibility.families import lines as L
    vs = L.views(line)
    return "all" if "all" in vs else vs[0]


def subset_of(line):
    return "a1+astar"


def idtrack_g(organism, qids):
    """({(qid, view): answer row} of IDTrack's answers to G's lines `qids`, as G's scored folder stores them, both
    views; the commit of the IDTrack that answered)."""
    from idtrack_reproducibility.families import common as C
    from idtrack_reproducibility.families.g import report as GR
    run = os.path.join(C.family_dir("g"), "runs", "idtrack", "stated", organism)
    return GR.answers_of(run, qids), json.load(open(os.path.join(run, "run.json"))).get("commit")


def g_rest_stored(organism):
    """{qid: outcome} of Ensembl REST as G scored it (form `best`, view `all`): the instrument's check."""
    from idtrack_reproducibility.families import common as C
    from idtrack_reproducibility.families import report as R
    run = os.path.join(C.family_dir("g"), "runs", "ensembl_rest", "best", organism)
    o = R.read_outcomes(run, columns=["qid", "view", "outcome"])
    o = o[o["view"] == "all"]
    return dict(zip(o["qid"], o["outcome"]))


def idtrack_answers(version, route, organism):
    import pyarrow.parquet as pq
    p = os.path.join(E.run_dir(f"idtrack_{version}_{route}", organism), "answers", "shard_0_of_1.0.parquet")
    if not os.path.exists(p):
        return None
    t = pq.read_table(p).to_pylist()
    return {(r["qid"], r["view"]): r for r in t}


def wrong_kind(line, got):
    """The class of a wrong answer by what it holds against the truth's genes: nothing, a part of them, every one of
    them and others (more genes than the truth), or another gene."""
    exp = set(line.get("expect") or [])
    g = set(got or [])
    if not g:
        return "wrong_nothing"
    if g < exp:
        return "wrong_incomplete"
    if exp and exp < g:
        return "wrong_more"
    return "wrong_other"


def judged(q, a, places):
    """(outcome, reason, lenient outcome) of the answer row `a` of line `q`: by the exact test (the line's view,
    `view_of`) and by the lenient test (`LENIENT`)."""
    from idtrack_reproducibility.families import scorer as S
    o, why = S.score_line(q, view_of(q), a, places)
    return o, why, S.score_line(q, LENIENT, a, places)[0]


def idtrack_routes_rows(route, answers, lines, places, row):
    """The rows of one IDTrack route and of its listing (`<route>_listing`): IDTrack's answer (`ANSWER`) and its listing
    (`LISTING`) of every line, each judged by the exact and the lenient test (`judged`); `row(route, q, outcome, why,
    lenient, answer)` makes a row."""
    out = []
    for name, view in ((route, ANSWER), (route + LISTED, LISTING)):
        for q in lines:
            a = answers.get((q["qid"], view))
            o, why, lenient = judged(q, a, places) if a is not None else ("missing", "not asked", "missing")
            out.append(row(name, q, o, why, lenient, a))
    return out


def equal_truth(lines, organism):
    """({qid: kept}, {qid: why left out}): the rule of equal truth, once per line for every route. A line asked to the
    release G's lines are asked to (`families/g/likeforlike.TARGET`), where every route answers at another release
    (REST's, `common.REST_RELEASE`), is kept when G's like-for-like table at REST's release holds its truth equal at
    the two, and left out with the table's reason otherwise (`no table` where the table has no row of it); every
    other line is kept."""
    from idtrack_reproducibility.families.g import likeforlike as GL
    from idtrack_reproducibility.families.g import report as GR
    lf = GR.likeforlike(organism).get(RT.REST_RELEASE, {})
    ruled = {q["qid"] for q in lines if q.get("to_release") == GL.TARGET != RT.REST_RELEASE}
    keep = {q["qid"]: bool(lf.get(q["qid"], (False, ""))[0]) if q["qid"] in ruled else True for q in lines}
    left = {q: lf.get(q, (False, "no table"))[1].split(":")[0] for q, k in keep.items() if not k}
    return keep, left


def score_organism(organism, version, log=print):
    import pandas as pd
    from idtrack_reproducibility.families.g import report as GR
    from idtrack_reproducibility.harness import score as HS
    from idtrack_reproducibility.harness.make_queries import Truth
    lines = RT.posed(LN.id_lines(organism), organism)
    keep, left = equal_truth(lines, organism)
    log(organism, len(lines), "lines;", len(left), f"left out by the rule of equal truth at {RT.REST_RELEASE}")
    truth = Truth(organism, E.TARGET)
    at_target = set(truth.genes[E.TARGET])
    units = RC.lineage_units(organism, truth)
    gene_events = RC.events(organism, E.TARGET, "gene")
    scores = RT.scored_steps(truth, gene_events)
    gfolder = os.path.join(E.root(), "raw", "geneslator", "2026.11")
    has_database = os.path.isdir(gfolder) and organism in ("homo_sapiens", "mus_musculus", "sus_scrofa")
    readings = types.SimpleNamespace(lines=lines, organism=organism, truth=truth, at_target=at_target,
                                     gene_events=gene_events, scores=scores,
                                     geneslator=gfolder if has_database else None)
    answers = {}
    for route, answer in ROUTES.items():
        made = answer(readings)
        if made is not None:
            answers[route] = made
    if "geneslator" in answers:
        log(json.dumps(RT.geneslator_release(organism, gfolder, truth)))
    info = line_info(lines, truth, units, answers["walk"], log)
    places = HS.Places(organism)
    rows = []
    for route, ans in answers.items():
        for q in lines:
            a = ans.get(q["qid"])
            o, why, lenient = judged(q, a, places) if a is not None else ("not_answered", "no stored response",
                                                                          "not_answered")
            rows.append(_row(organism, route, q, o, why, (a or {}).get("got") or [], (a or {}).get("status"),
                             (a or {}).get("extra") or {}, keep, left, info, lenient))

    def idtrack_row(route, q, o, why, lenient, a):
        got = [x.split(".")[0] for x in GR.genes_of((a or {}).get("got"))]
        return _row(organism, route, q, o, why, got, (a or {}).get("status"), dict(seconds=(a or {}).get("seconds")),
                    keep, left, info, lenient)

    idt, commit = idtrack_g(organism, {q["qid"] for q in lines})
    rows += idtrack_routes_rows("idtrack_g", idt, lines, places, idtrack_row)
    for route in ("inferred", "recorded"):
        ia = idtrack_answers(version, route, organism)
        if ia is None:
            log(organism, f"no answers of IDTrack {version} {route}")
            continue
        rows += idtrack_routes_rows(f"idtrack_{version}_{route}", ia, lines, places, idtrack_row)
    df = pd.DataFrame(rows)
    for route, sub in df.groupby("route"):
        d = E.run_dir(route, organism)
        os.makedirs(d, exist_ok=True)
        sub.to_parquet(os.path.join(d, "outcomes.parquet"), index=False)
    stored = g_rest_stored(organism)
    mine = df[df.route == "rest_one"]
    agree = sum(1 for q, o in zip(mine.qid, mine.outcome) if stored.get(q) == o)
    check = dict(organism=organism, rest_one_lines=len(mine), equal_to_g=agree,
                 differ=[(q, o, stored.get(q)) for q, o in zip(mine.qid, mine.outcome) if stored.get(q) != o][:20],
                 idtrack_g_commit=commit)
    log(json.dumps(check))
    return df, check


def line_info(lines, truth, units, walked, log=print):
    """Per line: the lineage's unit and fold, the region of the id at its release, and the tier of Ensembl's record
    that gives it a successor at the target release (tier 2 walked only where tier 1 gives none), with tier 2's
    genes."""
    from idtrack_reproducibility.families import common as C
    t2 = RC.Tier2(truth)
    out = {}
    for q in sorted(lines, key=lambda q: (q.get("from_release") or 0, q["qid"])):
        x = C.base_id(q["id"])
        a = q.get("from_release")
        a = int(a) if a is not None else max(truth.present.get(x) or {truth.T})
        unit = units.get(x, x)
        g = truth.genes.get(a, {}).get(x)
        region = (g.get("region") or "primary") if g else "not in the release's GTF"
        tier, t2g = "", ""
        if q.get("task") == "a":
            if walked[q["qid"]]["got"]:
                tier = "gene"
            else:
                gt, gp = t2.successors(x, a)
                tier = "transcript" if gt else ("translation" if gp else "none")
                t2g = ",".join(sorted(gt | gp))
        out[q["qid"]] = dict(lineage=unit, fold=FO.fold(unit), region=region, tier=tier, tier2_genes=t2g)
    log(truth.org, "tiers:", dict(collections.Counter(v["tier"] for v in out.values())))
    return out


def _row(organism, route, q, outcome, why, got, status, extra, keep, left, info, lenient):
    from idtrack_reproducibility.families import lines as L
    exp = q.get("expect") or []
    return dict(organism=organism, route=route, qid=q["qid"], unit=info[q["qid"]]["lineage"], fold=info[q["qid"]]["fold"],
                region=info[q["qid"]]["region"], tier=info[q["qid"]]["tier"], tier2_genes=info[q["qid"]]["tier2_genes"],
                line_unit=L.unit_of(q), stratum=q.get("stratum"),
                task=q.get("task"), subset=subset_of(q), distance=LN.distance(q), dist_bin=dist_bin(LN.distance(q)),
                successor="has a successor" if exp else "no successor", block=K.block(q), kept=keep[q["qid"]],
                left_out=left.get(q["qid"], ""), outcome=outcome,
                kind=wrong_kind(q, got) if outcome == "wrong" else outcome, lenient=lenient, reason=(why or "")[:300],
                got=",".join(sorted(got)), status=status, levels=extra.get("levels"), requests=extra.get("requests"),
                seconds=extra.get("seconds"))


def wilson(k, n, z=1.959964):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * ((p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5)
    return ((c - h) / d, (c + h) / d)


def boot(units, right, decided, total, reps, seed=20261130):
    """95 % percentile intervals of right/decided and right/total, resampling the units (ids) with replacement."""
    import numpy as np
    if reps <= 0 or len(units) == 0:
        return (float("nan"),) * 4
    df = collections.defaultdict(lambda: [0, 0, 0])
    for u, r, d, t in zip(units, right, decided, total):
        x = df[u]
        x[0] += r
        x[1] += d
        x[2] += t
    m = np.array(list(df.values()), dtype=float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(m), size=(reps, len(m)))
    s = m[idx].sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        a, b = s[:, 0] / s[:, 1], s[:, 0] / s[:, 2]
    return (float(np.nanpercentile(a, 2.5)), float(np.nanpercentile(a, 97.5)), float(np.nanpercentile(b, 2.5)),
            float(np.nanpercentile(b, 97.5)))


def by_block(df):
    """The rows of every line twice: once in the block `all` and once in the line's own block (`classes.block`:
    `history`, `no_history`, `at_earlier_release`), so that a table grouped by `block` holds the cells over all lines
    as they are and beside them each block's cells, every cell summarised by itself (its halves, judged units and
    lineages left out as seen, its bootstrap from the same seed)."""
    import pandas as pd
    return pd.concat([df.assign(block=ALL), df], ignore_index=True)


def left_out_as_seen(df, keys):
    """{(cell of `keys`..., half): the lineages left out as seen among the cell's lines} (`fold.halves` over each
    cell's lines, by their lineage). One rule for every table of the step: a row's `seen_left_out` counts the seen
    lineages among the lines of its own organism, and of its own block where the table has the column, whatever the
    lines of another organism or block leave out. `summarise` takes its halves per cell; the tables that take them
    over a frame of several organisms (`paired`, `adds`, `tiers`) read the count of the row's cell here. The halves
    count lineages, so each cell's lineages are read once, whatever number of lines and routes a lineage has."""
    out = {}
    lineages = df[list(keys) + ["unit", "fold"]].drop_duplicates()
    for key, cell in lineages.groupby(list(keys)):
        key = key if isinstance(key, tuple) else (key,)
        for half, _, left in ST.frame_halves(cell, EXPERIMENT, "unit", "fold"):
            out[key + (half,)] = left
    return out


def summarise(df, keys, reps):
    """Per cell of `keys` and half (`fold.halves` over the cell's kept lines, by their lineage; column `half`): the
    lines, the outcomes, the rates with Wilson intervals and a bootstrap over the lineages, the judged units and the
    lineages left out as seen."""
    out = []
    k = df[df.kept]
    for key, cell in k.groupby(keys, dropna=False):
        key = key if isinstance(key, tuple) else (key,)
        for half, g, left in ST.frame_halves(cell, EXPERIMENT, "unit", "fold"):
            out.append(dict(zip(keys, key), half=half, judged_units=ST.judged(g, "unit"), seen_left_out=left,
                            **_counts(g, reps)))
    import pandas as pd
    return pd.DataFrame(out)


def _counts(g, reps):
    """The counts and rates of one cell's lines."""
    c = g.kind.value_counts().to_dict()
    n = len(g)
    right = c.get("right", 0)
    wrong = sum(c.get(x, 0) for x in WRONG)
    und, err = c.get("undetermined", 0), c.get("error", 0)
    decided = right + wrong + err
    r = dict(lines=n, ids=g.unit.nunique(), right=right, **{x: c.get(x, 0) for x in WRONG}, undetermined=und,
             error=err, other=n - right - wrong - und - err,
             rate=right / decided if decided else float("nan"), rate_und_wrong=right / n if n else float("nan"),
             rate_und_right=(right + und) / n if n else float("nan"))
    cl = g.lenient.value_counts().to_dict()
    rl, dl = cl.get("right", 0), sum(cl.get(x, 0) for x in COUNTED)
    r.update(right_lenient=rl, undetermined_lenient=cl.get("undetermined", 0),
             rate_lenient=rl / dl if dl else float("nan"), rate_lenient_und_wrong=rl / n if n else float("nan"))
    r["wilson_low"], r["wilson_high"] = wilson(right, decided)
    r["wilson_low_und_wrong"], r["wilson_high_und_wrong"] = wilson(right, n)
    is_right = (g.kind == "right").astype(int).tolist()
    is_dec = g.kind.isin(("right", "error") + WRONG).astype(int).tolist()
    r["boot_low"], r["boot_high"], r["boot_low_und_wrong"], r["boot_high_und_wrong"] = boot(
        g.unit.tolist(), is_right, is_dec, [1] * n, reps)
    return r


def adds(df, version):
    """Lines where IDTrack's inferred links change the answer of recorded links only, by the outcome pair, and the
    judge's reason for the inferred answer; per half (`fold.halves` over the lines, by their lineage), each row with
    the lineages its organism's lines leave out as seen (`left_out_as_seen`)."""
    import pandas as pd
    a = df[(df.route == f"idtrack_{version}_inferred") & df.kept].set_index(["organism", "qid"])
    b = df[(df.route == f"idtrack_{version}_recorded") & df.kept].set_index(["organism", "qid"])
    joined = a.join(b[["outcome", "got"]].add_suffix("_recorded"), how="inner").reset_index()
    rows = []
    left = left_out_as_seen(joined, ["organism"])
    for half, j, _ in ST.frame_halves(joined, EXPERIMENT, "unit", "fold"):
        ch = j[j.got != j.got_recorded]
        for (org, sub, oi, orr), g in ch.groupby(["organism", "subset", "outcome", "outcome_recorded"]):
            top = g.reason.str.split(";").str[0].value_counts().head(3).to_dict()
            rows.append(dict(organism=org, subset=sub, half=half, inferred=oi, recorded=orr, lines=len(g),
                             ids=g.unit.nunique(), seen_left_out=left[(org, half)], reasons=json.dumps(top)))
        for org, g in j.groupby("organism"):
            rows.append(dict(organism=org, subset="all", half=half, inferred="(all lines)", recorded="(all lines)",
                             lines=len(g), ids=g.unit.nunique(), seen_left_out=left[(org, half)],
                             reasons=json.dumps(dict(changed=int((g.got != g.got_recorded).sum())))))
    return pd.DataFrame(rows)


def requests_table(df):
    import pandas as pd
    f = df[(df.route == "rest_followed") & df.kept]
    rows = []
    for (org, sub), g in f.groupby(["organism", "subset"]):
        lv = g.levels.fillna(0).astype(int)
        rows.append(dict(organism=org, subset=sub, lines=len(g), ids=g.unit.nunique(),
                         **{f"levels_{k}": int((lv == k).sum()) for k in range(1, 6)},
                         levels_6plus=int((lv >= 6).sum()), max_levels=int(lv.max()), mean_levels=float(lv.mean())))
    return pd.DataFrame(rows)


def sealed_row(table):
    """Per row of a table, whether it rests on a sealed route (`routes.sealed`): its route, or the reference it is
    paired with; a table without a route is IDTrack's whole."""
    import pandas as pd
    names = [c for c in ("route", "reference") if c in table.columns]
    if not names:
        return True
    return pd.Series([any(RT.sealed(r) for r in t if isinstance(r, str) and r)
                      for t in table[names].itertuples(index=False)], index=table.index, dtype=bool)


def write_halves(table, path):
    """A table's published file and its sealed twin (`experiments/sealed_twin.py`): a row is sealed on a held-out half
    where it rests on a sealed route (`sealed_row`)."""
    uses = sealed_row(table)
    return ST.write_pair(table, path, uses, lambda d, p: d.to_csv(p, sep="\t", index=False), half="half",
                         organism="organism")


PAIRED_READS = ("organism", "route", "subset", "block", "qid", "unit", "fold", "kind")


def paired(df, reference, reps, seed=20261130):
    """Each route against the reference route on the same kept lines of each half (`fold.halves` over the lines, by
    their lineage) and block (`by_block`): the difference in the share right (with undetermined counted not right)
    and in the share of another gene, with a bootstrap over lineages, and the lineages left out as seen among the
    lines of the row's organism and block (`left_out_as_seen`). Only the columns the comparison reads are taken into
    the halves (`PAIRED_READS`): the lines stand once per block and once more in `all`, and the halves of every
    column of them would not fit the memory the step asks for."""
    import numpy as np
    import pandas as pd
    rows = []
    kept = df.loc[df.kept, list(PAIRED_READS)]
    left = left_out_as_seen(kept, ["organism", "block"])
    for half, k, _ in ST.frame_halves(kept, EXPERIMENT, "unit", "fold"):
        rows += _paired_half(k, reference, reps, seed, half, left)
    return pd.DataFrame(rows)


def _paired_half(k, reference, reps, seed, half, left):
    import numpy as np
    ref = k[k.route == reference]
    rows = []
    for (org, route, sub, blk), g in k[k.route != reference].groupby(["organism", "route", "subset", "block"]):
        rs = ref[(ref.subset == sub) & (ref.block == blk)].set_index(["organism", "qid"])[["kind"]].rename(
            columns={"kind": "kind_ref"})
        j = g.set_index(["organism", "qid"]).join(rs, how="inner")
        units = j.unit.to_numpy()
        a = (j.kind == "right").to_numpy(int) - (j.kind_ref == "right").to_numpy(int)
        h = (j.kind == "wrong_other").to_numpy(int) - (j.kind_ref == "wrong_other").to_numpy(int)
        u, inv = np.unique(units, return_inverse=True)
        sa, sh, sn = np.bincount(inv, a), np.bincount(inv, h), np.bincount(inv)
        rng = np.random.default_rng(seed)
        idx = rng.integers(0, len(u), size=(reps, len(u))) if reps else None
        r = dict(organism=org, route=route, reference=reference, subset=sub, block=blk, half=half, lines=len(j),
                 lineages=len(u), seen_left_out=left[(org, blk, half)],
                 right_minus_ref=a.mean() if len(a) else float("nan"),
                 other_gene_minus_ref=h.mean() if len(h) else float("nan"),
                 lines_route_right_ref_not=int(((j.kind == "right") & (j.kind_ref != "right")).sum()),
                 lines_ref_right_route_not=int(((j.kind != "right") & (j.kind_ref == "right")).sum()))
        if reps and len(u):
            da = sa[idx].sum(1) / sn[idx].sum(1)
            dh = sh[idx].sum(1) / sn[idx].sum(1)
            r.update(right_low=float(np.percentile(da, 2.5)), right_high=float(np.percentile(da, 97.5)),
                     other_low=float(np.percentile(dh, 2.5)), other_high=float(np.percentile(dh, 97.5)))
        rows.append(r)
    return rows


def readings(df):
    """The three readings of the gene-level record (the followed service at the target, the converter's tree, the plain
    walk): on how many kept lines their answers are the same gene sets (both halves: no answer of IDTrack), per
    organism, subset and block (`df` as `by_block` gives it: `all`, and each block of the lines)."""
    import pandas as pd
    k = df[df.kept & df.route.isin(["rest_followed_target", "converter_all", "converter_best", "walk"])]
    w = k.pivot_table(index=["organism", "subset", "block", "qid"], columns="route", values="got",
                      aggfunc="first").reset_index()
    rows = []
    for (org, sub, blk), g in w.groupby(["organism", "subset", "block"]):
        rows.append(dict(organism=org, subset=sub, block=blk, lines=len(g),
                         followed_eq_walk=int((g.rest_followed_target == g.walk).sum()),
                         converter_all_eq_walk=int((g.converter_all == g.walk).sum()),
                         converter_best_eq_walk=int((g.converter_best == g.walk).sum()),
                         all_three_equal=int(((g.rest_followed_target == g.walk)
                                              & (g.converter_all == g.walk)).sum())))
    return pd.DataFrame(rows)


def tiers(df, version):
    """Lines of task a by the tier of the record that gives a successor (both halves: no answer of IDTrack), and, for
    each half (`fold.halves` by lineage), what IDTrack's inferred and recorded routes and the followed service answer
    where the gene-level record gives none, each row with the lineages its organism's lines leave out as seen
    (`left_out_as_seen`)."""
    import pandas as pd
    base = [h for h in ST.frame_halves(df[(df.route == "walk") & df.kept & (df.task == "a")], EXPERIMENT, "unit",
                                       "fold") if h[0] == "both"][0][1]
    rows = [dict(organism=o, subset=s, tier=t, region=r, half="both", lines=len(g), lineages=g.unit.nunique())
            for (o, s, t, r), g in base.groupby(["organism", "subset", "tier", "region"])]
    routes = (f"idtrack_{version}_inferred", f"idtrack_{version}_recorded", "rest_followed")
    sel = df[df.route.isin(routes) & df.kept & (df.task == "a") & (df.tier != "gene")]
    left = left_out_as_seen(sel, ["organism"])
    for half, part, _ in ST.frame_halves(sel, EXPERIMENT, "unit", "fold"):
        for (route, o, s, t), g in part.groupby(["route", "organism", "subset", "tier"]):
            rel = []
            for got, t2 in zip(g.got, g.tier2_genes):
                a, b = set(filter(None, got.split(","))), set(filter(None, t2.split(",")))
                rel.append("nothing" if not a else ("= tier 2" if a == b else ("within tier 2" if a <= b else (
                    "overlaps tier 2" if a & b else ("another gene, tier 2 has one" if b else "a gene, tier 2 none")))))
            for cls, n in pd.Series(rel, dtype=object).value_counts().items():
                rows.append(dict(organism=o, subset=s, tier=t, region="all", half=half, route=route, answer=cls,
                                 lines=int(n), seen_left_out=left[(o, half)]))
    return pd.DataFrame(rows)


def main(argv=None):
    import pandas as pd
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.tools.score",
                                 description=__doc__.split("\n\n")[0])
    ap.add_argument("--organisms", default=",".join(E.ORGANISMS))
    ap.add_argument("--idtrack-version", required=True,
                    help="the version label of IDTrack whose answers `idtrack_routes` wrote (the step's `{label}`)")
    ap.add_argument("--bootstrap", type=int, default=1000)
    a = ap.parse_args(argv)
    frames, checks = [], []
    for o in a.organisms.split(","):
        df, ck = score_organism(o, a.idtrack_version, log=lambda *x: print(*x, flush=True))
        frames.append(df)
        checks.append(ck)
    df = pd.concat(frames)
    t = E.tables_dir()
    both = pd.concat([df, df.assign(subset="all")])
    blocked = by_block(both)
    write_halves(summarise(blocked, ["organism", "route", "subset", "block"], a.bootstrap),
                 os.path.join(t, "followed.tsv"))
    for name, key in (("followed_by_distance", "dist_bin"), ("followed_by_successor", "successor"),
                      ("followed_by_region", "region")):
        write_halves(summarise(blocked, ["organism", "route", "subset", "block", key], 0),
                     os.path.join(t, f"{name}.tsv"))
    write_halves(summarise(both[both.task == "a"], ["organism", "route", "subset", "tier"], 0),
                 os.path.join(t, "followed_by_tier.tsv"))
    requests_table(both).to_csv(os.path.join(t, "requests.tsv"), sep="\t", index=False)
    readings(blocked).to_csv(os.path.join(t, "readings.tsv"), sep="\t", index=False)
    if (df.route == f"idtrack_{a.idtrack_version}_inferred").any():
        write_halves(pd.concat([paired(blocked, f"idtrack_{a.idtrack_version}_{r}", a.bootstrap)
                                for r in ("inferred", "recorded")]), os.path.join(t, "paired.tsv"))
        write_halves(adds(df, a.idtrack_version), os.path.join(t, "adds.tsv"))
        write_halves(tiers(both, a.idtrack_version), os.path.join(t, "tiers.tsv"))
    left = df[(df.route == "rest_one") & ~df.kept].groupby(["organism", "left_out"]).size().rename("lines").reset_index()
    left.to_csv(os.path.join(t, "left_out.tsv"), sep="\t", index=False)
    json.dump(checks, open(os.path.join(t, "checks.json"), "w"), indent=1, default=str)
    from idtrack_reproducibility.families.g import sets_read as SR
    SR.write(os.path.join(t, "score.sets.json"), a.organisms.split(","), SR.WRITERS["tools score"][2]())
    print("tables in", t)


if __name__ == "__main__":
    main()
