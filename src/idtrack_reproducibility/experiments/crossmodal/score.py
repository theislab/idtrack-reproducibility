"""Every route's verdict per unit and the experiment's tables, for one version of IDTrack.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.score <label> <task>

Reads, per task, `tables/<task>/units.tsv.gz`, `routes/<task>.tsv.gz` and IDTrack's answers
(`answers/<label>/<task>__<organism>.tsv.gz`). **One cut for every route**: each task states its own set of target
genes once (`<task>.routes.target_genes`, per organism: the genes an answer of the task can name; `TARGETS`), its routes
cut their answers to it, and here every line's answer, IDTrack's readings' included, is cut to it before any verdict
(`common.cut`); the cut answer is the line's answer that every later table reads (the lines, the expectation, the rows
only one route answers, the withdrawn identifiers, the denominator, the cases, the panel and the task's own tables). A
row that asked IDTrack several strings (the members of a protein group) takes the first member in order whose cut
answer names a gene, as every route that reads a group's members takes the first member it answers. A task whose truth
is judged by data (`JUDGES`: `legacy`) has its classes from its judge, every other task from the one rule of
`common.verdict`. **The fold**: every route, IDTrack's readings included, is scored on every unit, and every
summary is written for the open half, the sealed half and both (`fold.halves`, `fold.HALVES`; column `half`): the
sealed half leaves out the units of the list of what was seen (`fold.seen`), and every row carries its units judged
(`judged_units`) and the units it left out as seen (`left_out_seen`). A row without a unit is of no half. The rows of
IDTrack's readings and of the composed routes (`common.ROUTE_SOURCES`: the coalesced routes and `current_version`),
and of a comparison with them, on the sealed half and on both (and on every half of an organism nothing was developed
on: `fold.held_out`) lie in each summary's sealed twin `<name>_sealed.tsv` beside it, in the same columns, declared in
`steps.SEALED` and unpublished until the fold is opened; the rows of the routes that read one source are published on
every half. Writes into `scores/<label>/<task>/` (`report` gathers every task's tables into
`scores/<label>/`):

- `lines.tsv.gz` (sealed: it holds IDTrack's answers on both halves): one row per unit and route: the answer, its
  class (`common.CLASSES`), `near` (1: an answer on another gene lies at the truth's place), the source that answered
  a coalesced route, and for IDTrack the release the identifier was read at, the status and what decided it;
- `rates.tsv`: per task, table (`all`: every table of the task), route and half: units judged, each class's count,
  right and another with 95 % intervals, the share undecided; per distinct unit as well (`per`: `row` or `unit`; a
  distinct unit takes its rows' most frequent class). On rows a unit may hold several rows, so the intervals are the
  bootstrap over the units (`unit_bootstrap`: 1,000 draws, seed 20261130, every row of a unit drawn with it); on
  distinct units, one row each, they are Wilson's;
- `paired.tsv`: per half, IDTrack's readings against the coalesced routes and the usual route, on the units the truth
  decides: right, another and none of each, their differences with bootstrap intervals over the task's clusters and
  over units (1,000 draws, seed 20261130, the same seed on each half), restored (IDTrack right where the other is not)
  and harm (IDTrack on another gene where the other was right or answered nothing);
- `graph_only.tsv` (the rows IDTrack answers and no source of the coalesced route does, each with its class, the
  release it was read at, the decision, the bridges and the identifier's record status), `coalesced_only.tsv` (the
  reverse): the open half's rows, the others in their sealed twins; and `graph_only_summary.tsv` (their counts with
  the bootstrap interval over the units, as on rows in `rates.tsv`, per task, table and half, on every table of the
  task's units);
- `withdrawn.tsv`: per task, database and half, the units whose identifier its database replaced, withdrew or
  deleted: how many IDTrack and the coalesced route answer, and how many of those are right, on another gene or
  answered where the truth names no gene;
- `denominator.tsv`: per task, table and column, the distinct identifier strings by kind (`common.kind`) and whether
  the package reads the kind, on both halves; per half, the rows IDTrack answers by kind (`column` = `id_answered`);
- `cases.tsv`: the named cases by the rules of the document (of the open half: a case is never a rate);
- `panel.tsv`: per table and half, the share of units the target release's own table does not attach (countable
  before any join; every unit) beside the share the usual route does not read right and the default call reads right
  (`panel`).

**One rule for an answer of several genes** (`expectation`), for every route alike: the expected outcome of taking one
of its genes at random (a tie of k genes holding m truth genes counts m/k right and (k - m)/k on another gene). The
counts by class are printed beside it; the rates and paired differences carry both (`right` and `right_expected`).
"""
import os
import sys

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import unit_bootstrap as UB
from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.antibodies import routes as antibodies_routes
from idtrack_reproducibility.experiments.crossmodal.arrays import routes as arrays_routes
from idtrack_reproducibility.experiments.crossmodal.chromatin import routes as chromatin_routes
from idtrack_reproducibility.experiments.crossmodal.guides import routes as guides_routes
from idtrack_reproducibility.experiments.crossmodal.legacy import judge as legacy_judge
from idtrack_reproducibility.experiments.crossmodal.legacy import routes as legacy_routes
from idtrack_reproducibility.experiments.crossmodal.mutations import routes as mutations_routes
from idtrack_reproducibility.experiments.crossmodal.network import routes as network_routes
from idtrack_reproducibility.experiments.crossmodal.pqtl import routes as pqtl_routes
from idtrack_reproducibility.experiments.crossmodal.proteomes import routes as proteomes_routes

SEED = 20261130
DRAWS = 1000
IDT_ROLES = C.IDT_ROLES
HALVES = FO.HALVES
COMPARE = ("coalesced", "coalesced_other", "usual", "usual_fair", "own_key")
TARGETS = {"legacy": legacy_routes.target_genes, "mutations": mutations_routes.target_genes,
           "arrays": arrays_routes.target_genes, "guides": guides_routes.target_genes,
           "chromatin": chromatin_routes.target_genes, "proteomes": proteomes_routes.target_genes,
           "network": network_routes.target_genes, "pqtl": pqtl_routes.target_genes,
           "antibodies": antibodies_routes.target_genes}
"""Each task's own set of target genes of an organism (`<task>.routes.target_genes`): what every route's answer is cut
to before it is judged."""
JUDGES = {"legacy": legacy_judge}
"""The tasks whose truth is judged by data, with their judges (`verdicts(units, lines)`); every other task is judged by
`common.verdict`."""


def targets_of(task, organisms):
    """{organism: the task's target genes} (`TARGETS`)."""
    return {o: frozenset(TARGETS[task](o)) for o in organisms}


def load_answers(label, task, organisms, targets):
    """IDTrack's answers of a task, `best` cut to the task's target genes of each organism (`targets`), one row per
    table, row and reading."""
    frames = []
    for org in organisms:
        p = C.answers(label, f"{task}__{org}.tsv.gz")
        if os.path.exists(p):
            a = C.read_tsv(p)
            a = a[a["task"] == task].copy()
            a["best"] = [C.cut(b, targets[org]) for b in a["best"]]
            frames.append(a)
    if not frames:
        return pd.DataFrame(columns=["table", "row", "reading", "best"])
    a = pd.concat(frames, ignore_index=True)
    a["member_i"] = pd.to_numeric(a["member"], errors="coerce").fillna(0).astype(int)
    a["has"] = a["best"] != ""
    # the first member in order whose cut answer names a gene, else the first member
    a = a.sort_values(["table", "row", "reading", "has", "member_i"], ascending=[True, True, True, False, True])
    return a.drop_duplicates(["table", "row", "reading"], keep="first")


def lines_of(task, label):
    """(units, lines) of one task: one line per unit and route, every answer cut to the task's target genes."""
    units = C.read_tsv(C.tables(task, "units.tsv.gz"))
    roles = C.roles(task)
    organisms = sorted(set(units["organism"]))
    targets = targets_of(task, organisms)
    routes = C.read_tsv(C.routes_file(task))
    routes = routes[routes["route"].isin(roles)].copy()
    org_of = dict(zip(zip(units["table"], units["row"]), units["organism"]))
    routes["answer"] = [C.cut(a, targets.get(org_of.get(k), frozenset())) for a, k in
                        zip(routes["answer"], zip(routes["table"], routes["row"]))]
    ans = load_answers(label, task, organisms, targets)
    idt = ans.rename(columns={"reading": "route", "best": "answer"})
    idt = idt[idt["route"].isin(roles)]
    idt = idt.assign(via="")[["table", "row", "route", "answer", "via", "read_release", "status", "decided_by",
                              "bridges", "from_databases", "string"]]
    lines = pd.concat([routes.drop(columns=["task"]), idt], ignore_index=True)
    lines = lines.merge(units[["table", "row", "unit", "fold", "cluster", "organism", "truth", "truth_status",
                               "near"]], on=["table", "row"], how="inner")
    lines["role"] = lines["route"].map(roles)
    for c in ("read_release", "status", "decided_by", "bridges", "from_databases", "string"):
        lines[c] = lines[c].fillna("")
    verdicts(task, units, lines)
    lines["right_x"], lines["another_x"] = expectation(lines)
    return units, lines


def verdicts(task, units, lines):
    """Each line's class (`class`) and whether an answer on another gene lies at the truth's place (`near_flag`), on
    the answers as cut: by the task's judge (`JUDGES`), else by the one rule (`common.verdict`)."""
    judge = JUDGES.get(task)
    if judge is not None:
        lines["class"], lines["near_flag"] = judge.verdicts(units, lines), 0
        return lines
    cls, near = [], []
    for a, t, s, n in zip(lines["answer"], lines["truth"], lines["truth_status"], lines["near"]):
        a, t = C.split(a), C.split(t)
        v = C.verdict(a, t, s)
        cls.append(v or "undecided")
        near.append(int(v == "another" and bool(a) and a <= (C.split(n) | t)))
    lines["class"], lines["near_flag"] = cls, near
    return lines


def expectation(lines):
    """The one rule for an answer of several genes, for every route alike: the expected outcome of taking one of the
    answered genes at random. A tie of k genes of which m are truth genes counts m/k right and (k - m)/k on another
    gene; a single right answer 1 and 0; an answer on another gene (or where the truth names no gene) 0 and 1;
    anything else 0 and 0."""
    rx, ax = [], []
    for c, a, t in zip(lines["class"], lines["answer"], lines["truth"]):
        if c == "right":
            rx.append(1.0), ax.append(0.0)
        elif c in ("another", "answered_none"):
            rx.append(0.0), ax.append(1.0)
        elif c == "tie":
            a = C.split(a)
            m = len(a & C.split(t)) or 1
            k = max(len(a), m)
            rx.append(m / k), ax.append((k - m) / k)
        else:
            rx.append(0.0), ax.append(0.0)
    return rx, ax


JUDGED = ("right", "tie", "another", "indeterminate", "unjudged", "none", "rightly_none", "answered_none")


def rate_row(task, table, route, role, half, per, sub, left=0):
    """One row of `rates`: a cell's classes, right and another (each also by the one rule for several genes,
    `expectation`) with their 95 % intervals. On rows (`per` = `row`) a unit may hold several rows of the cell, so the
    intervals are the bootstrap over the units (`unit_bootstrap`, `DRAWS` draws, `SEED`); on distinct units (`per` =
    `unit`, `per_unit`) the cell holds one row per unit by construction, so the intervals are Wilson's."""
    c = sub["class"].value_counts()
    n = int(sum(c.get(k, 0) for k in JUDGED))
    right, another = int(c.get("right", 0)), int(c.get("another", 0)) + int(c.get("answered_none", 0))
    judged = sub[sub["class"].isin(JUDGED)]
    rx = float(judged["right_x"].sum()) if "right_x" in judged else float(right)
    ax = float(judged["another_x"].sum()) if "another_x" in judged else float(another)
    if per == "unit":
        ci = dict(right=C.wilson(right, n), another=C.wilson(another, n), right_x=C.wilson(rx, n),
                  another_x=C.wilson(ax, n))
    else:
        cls = judged["class"]
        ci = UB.share_intervals(judged["unit"].astype(str), dict(
            right=cls == "right", another=cls.isin(("another", "answered_none")),
            right_x=judged["right_x"] if "right_x" in judged else cls == "right",
            another_x=judged["another_x"] if "another_x" in judged else cls.isin(("another", "answered_none"))),
            n=DRAWS, seed=SEED)
    rl, rh = ci["right"]
    al, ah = ci["another"]
    d = dict(task=task, table=table, route=route, role=role, half=half, per=per, units=n,
             undecided=int(c.get("undecided", 0)), right_share=right / n if n else np.nan, right_low=rl,
             right_high=rh, another_share=another / n if n else np.nan, another_low=al, another_high=ah,
             another_near=int(sub.loc[sub["class"] == "another", "near_flag"].astype(int).sum()))
    for k in JUDGED:
        d[k] = int(c.get(k, 0))
    d["judged_units"], d["left_out_seen"] = int(judged["unit"].nunique()), int(left)
    d["right_expected"], d["another_expected"] = rx, ax
    d["right_expected_share"] = rx / n if n else np.nan
    d["right_expected_low"], d["right_expected_high"] = ci["right_x"]
    d["another_expected_share"] = ax / n if n else np.nan
    d["another_expected_low"], d["another_expected_high"] = ci["another_x"]
    return d


def per_unit(sub):
    """One class per distinct unit: its rows' most frequent class (ties by the order of `common.CLASSES`)."""
    order = {k: i for i, k in enumerate(C.CLASSES + ("undecided",))}
    g = sub.groupby(["unit", "class"]).size().reset_index(name="n")
    g["o"] = g["class"].map(order)
    g = g.sort_values(["unit", "n", "o"], ascending=[True, False, True]).drop_duplicates("unit")
    g["near_flag"] = 0
    if "right_x" in sub:
        x = sub.groupby(["unit", "class"])[["right_x", "another_x"]].mean()
        g = g.join(x, on=["unit", "class"])
    return g


def cells(lines, masks, left, by):
    """{half: {key: the positions of the cell's rows on the half}} and {key: the cell's units left out as seen}, for
    every key of `by` (columns) that `lines` holds (positions, not copies: the tables of lines are large)."""
    out = {}
    keys = lines[by]
    for half in HALVES:
        pos = np.flatnonzero(masks[half])
        g = keys.iloc[pos].groupby(by, sort=False).indices
        out[half] = {k if isinstance(k, tuple) else (k,): pos[i] for k, i in g.items()}
    gone = lines.loc[left, by + ["unit"]]
    lo = {k if isinstance(k, tuple) else (k,): int(v) for k, v in gone.groupby(by)["unit"].nunique().items()}
    return out, lo


def rates(task, lines, masks=None):
    """Per table (and `all`), route and half (`fold.HALVES`, `half_masks`): the rates of every route, on rows and on
    distinct units, with the units judged and the units left out as seen."""
    masks, left = masks or C.half_masks(lines)
    rows = []
    empty = lines.iloc[:0]
    by_all, lo_all = cells(lines, masks, left, ["route", "role"])
    by_tab, lo_tab = cells(lines, masks, left, ["table", "route", "role"])
    keys = [("all",) + k for k in sorted(set(zip(lines["route"], lines["role"])))] + \
        sorted(set(zip(lines["table"], lines["route"], lines["role"])))
    for key in keys:
        table_key, route, role = key
        src, lo, k = (by_all, lo_all, key[1:]) if table_key == "all" else (by_tab, lo_tab, key)
        for half in HALVES:
            pos = src[half].get(k)
            hs = empty if pos is None else lines.iloc[pos]
            n = 0 if half == "open" else lo.get(k, 0)
            rows.append(rate_row(task, table_key, route, role, half, "row", hs, n))
            rows.append(rate_row(task, table_key, route, role, half, "unit", per_unit(hs), n))
    return rows


def _boot(diff_by_cluster_sums, rng):
    """Bootstrap of a difference of shares over clusters: rows of (sum_a, sum_b, n) per cluster; (low, high)."""
    s = np.asarray(diff_by_cluster_sums, dtype=float)
    k = len(s)
    if k < 2:
        return np.nan, np.nan
    out = []
    for start in range(0, DRAWS, 100):
        w = rng.poisson(1.0, size=(min(100, DRAWS - start), k))
        t = w @ s
        with np.errstate(invalid="ignore", divide="ignore"):
            out.append((t[:, 0] - t[:, 1]) / t[:, 2])
    out = np.concatenate(out)
    out = out[np.isfinite(out)]
    return float(np.quantile(out, 0.025)), float(np.quantile(out, 0.975))


def paired(task, lines, masks=None):
    """IDTrack's readings against each route compared with them, on each half (`fold.HALVES`): one bootstrap per
    half, seeded alike."""
    masks, left = masks or C.half_masks(lines)
    gone = lines[left]
    rows = []
    for half in HALVES:
        for d in _paired(task, lines[masks[half]]):
            sub = gone if d["table"] == "all" else gone[gone["table"] == d["table"]]
            d.update(half=half, left_out_seen=0 if half == "open" else
                     int(sub.loc[sub["route"].isin((d["idtrack"], d["other"])), "unit"].nunique()))
            rows.append(d)
    return rows


def _paired(task, op):
    rng = np.random.default_rng(SEED)
    rows = []
    wide = op.pivot_table(index=["table", "row", "cluster", "unit"], columns="route", values="class",
                          aggfunc="first").reset_index()
    ex = {v: op.pivot_table(index=["table", "row", "cluster", "unit"], columns="route", values=v,
                            aggfunc="first").reset_index() for v in ("right_x", "another_x")}
    roles = C.roles(task)
    idts = [r for r, ro in roles.items() if ro in IDT_ROLES]
    others = [r for r, ro in roles.items() if ro in COMPARE]
    for table_key, w in [("all", wide)] + list(wide.groupby("table")):
        exw = {v: (e if table_key == "all" else e[e["table"] == table_key]).set_index(["table", "row"])
               for v, e in ex.items()}
        for a in idts:
            for b in others:
                if a not in w.columns or b not in w.columns:
                    continue
                x = w[w[a].isin(JUDGED) & w[b].isin(JUDGED)]
                if x.empty:
                    continue
                d = dict(task=task, table=table_key, idtrack=a, other=b, other_role=roles[b], units=len(x),
                         judged_units=int(x["unit"].nunique()))
                rows_ix = pd.MultiIndex.from_frame(x[["table", "row"]])
                for name, ka in (("right", ("right",)), ("another", ("another", "answered_none")),
                                 ("none", ("none",)), ("right_expected", None), ("another_expected", None)):
                    if ka is None:  # the one rule for several genes (`expectation`), the same for both routes
                        e = exw[name.replace("_expected", "_x")].reindex(rows_ix)
                        ia, ib = e[a].astype(float).fillna(0.0), e[b].astype(float).fillna(0.0)
                    else:
                        ia, ib = x[a].isin(ka).astype(int), x[b].isin(ka).astype(int)
                    d[f"{name}_idtrack"], d[f"{name}_other"] = round(float(ia.sum()), 2), round(float(ib.sum()), 2)
                    d[f"{name}_diff"] = (ia.sum() - ib.sum()) / len(x)
                    for per, key in (("cluster", "cluster"), ("unit", "unit")):
                        sums = pd.DataFrame({"a": ia.values, "b": ib.values, "n": 1, "k": x[key].values}) \
                            .groupby("k")[["a", "b", "n"]].sum().to_numpy()
                        d[f"{name}_diff_low_{per}"], d[f"{name}_diff_high_{per}"] = _boot(sums, rng)
                    d["clusters"] = int(x["cluster"].nunique())
                d["restored"] = int((x[a] == "right").sum() - ((x[a] == "right") & (x[b] == "right")).sum())
                d["lost_to_other"] = int(((x[b] == "right") & (x[a] != "right")).sum())
                d["harm"] = int((x[a].isin(("another", "answered_none")) & x[b].isin(("right", "none",
                                                                                         "rightly_none"))).sum())
                d["harm_of_other"] = int((x[b].isin(("another", "answered_none")) & x[a].isin(
                    ("right", "none", "rightly_none"))).sum())
                rows.append(d)
    return rows


def compares_coalesced(task):
    """Whether the task has IDTrack's default call and a coalesced route, the two sides of `graph_only` (its design,
    whatever its rows)."""
    roles = C.roles(task)
    return "idtrack" in roles and any(ro == "coalesced" for ro in roles.values())


def graph_only(task, units, lines):
    """(the rows IDTrack answers and the coalesced route does not, the reverse): one row per unit's row, every half,
    with the unit, its fold and organism (`write_lines` puts the held-out rows in the sealed twin)."""
    roles = C.roles(task)
    co = [r for r, ro in roles.items() if ro == "coalesced"]
    if not compares_coalesced(task):
        return pd.DataFrame(), pd.DataFrame()
    i = lines[lines["route"] == "idtrack"].set_index(["table", "row"])
    c = lines[lines["route"] == co[0]].set_index(["table", "row"])
    both = i.join(c[["answer", "class", "via"]], suffixes=("", "_co"), how="inner")
    u = units.set_index(["table", "row"])[["id", "id_db", "id_kind", "id_status", "name"]]
    both = both.join(u, how="left").reset_index()
    keep = ["table", "row", "unit", "fold", "organism", "id", "id_db", "id_kind", "id_status", "name", "answer",
            "class", "near_flag", "read_release", "decided_by", "bridges", "from_databases", "answer_co", "class_co",
            "via_co"]
    go = both[(both["answer"] != "") & (both["answer_co"] == "")][keep].assign(task=task)
    oc = both[(both["answer"] == "") & (both["answer_co"] != "")][keep].assign(task=task)
    return go, oc


def write_lines(df, path):
    """A table of lines that holds IDTrack's answers: the rows of the open half of a developed organism into `path`,
    every other row (the sealed half, the units seen, an organism nothing was developed on) into its sealed twin."""
    if df.empty:
        C.write_tsv(df, path)
        C.write_tsv(df, C.sealed_twin(path))
        return
    out = np.array([C.held(f, [o]) for f, o in zip(df["fold"], df["organism"])], dtype=bool)
    C.write_tsv(df[~out], path)
    C.write_tsv(df[out], C.sealed_twin(path))


def summary_of(task, df, which, tables, key="class"):
    """Per table (`all` and each of `tables`, the task's tables as its units name them) and half: the rows of one side
    of `graph_only`, judged, by class, right with its 95 % interval, the units judged and the units left out as
    seen. `right` and `judged` count rows, and a unit may hold several rows of a side, so the interval is the bootstrap
    over the units judged (`unit_bootstrap`, `DRAWS` draws, `SEED`), every row of a unit drawn with it. Every table
    has its rows, whatever rows the side holds, so that which tables hold a row only one route answers on the sealed
    half shows in no row of the open half; a task without both sides (`compares_coalesced`) has none."""
    rows = []
    if not compares_coalesced(task):
        return rows
    if df.empty:
        df = pd.DataFrame(columns=["table", "unit", "fold", key])
    masks, left = C.half_masks(df)
    for table_key in ["all"] + sorted(set(tables)):
        tm = np.ones(len(df), dtype=bool) if table_key == "all" else (df["table"] == table_key).to_numpy()
        for half in HALVES:
            d = df[tm & masks[half]]
            c = d[key].value_counts() if len(d) else pd.Series(dtype=int)
            judged = int(sum(c.get(k, 0) for k in JUDGED))
            right = int(c.get("right", 0))
            jd = d[d[key].isin(JUDGED)]
            lo, hi = UB.share_intervals(jd["unit"].astype(str), {"right": jd[key] == "right"}, n=DRAWS,
                                        seed=SEED)["right"]
            rows.append(dict(task=task, table=table_key, half=half, which=which, rows=len(d), judged=judged,
                             right=right, tie=int(c.get("tie", 0)),
                             another=int(c.get("another", 0)) + int(c.get("answered_none", 0)),
                             indeterminate=int(c.get("indeterminate", 0)), undecided=int(c.get("undecided", 0)) +
                             int(c.get("unjudged", 0)), right_share=right / judged if judged else np.nan, right_low=lo,
                             right_high=hi, judged_units=int(d.loc[d[key].isin(JUDGED), "unit"].nunique()),
                             left_out_seen=0 if half == "open" else C.left_out(df, tm, left)))
    return rows


def withdrawn(task, units, lines, masks=None):
    """Per database, status, route (IDTrack's default call and the coalesced route) and half: the units whose
    identifier its database replaced, withdrew or deleted, and how each route answers them."""
    roles = C.roles(task)
    co = [r for r, ro in roles.items() if ro == "coalesced"]
    rows = []
    masks, left = masks or C.half_masks(lines)
    u = units.set_index(["table", "row"])[["id_db", "id_status"]]
    st = lines[["table", "row"]].join(u, on=["table", "row"])
    for route in ["idtrack"] + co[:1]:
        rm = (lines["route"] == route).to_numpy()
        wm = rm & st["id_status"].isin(("replaced", "secondary", "withdrawn", "deleted")).to_numpy()
        if not wm.any():
            continue
        keys = sorted(set(zip(st.loc[wm, "id_db"], st.loc[wm, "id_status"])))
        for db, status in keys:
            cell = wm & (st["id_db"] == db).to_numpy() & (st["id_status"] == status).to_numpy()
            for half in HALVES:
                d = lines[cell & masks[half]]
                c = d["class"].value_counts()
                rows.append(dict(task=task, id_db=db, id_status=status, route=route, half=half, units=len(d),
                                 answered=int((d["answer"] != "").sum()),
                                 right=int(c.get("right", 0)), tie=int(c.get("tie", 0)),
                                 another=int(c.get("another", 0)), answered_none=int(c.get("answered_none", 0)),
                                 rightly_none=int(c.get("rightly_none", 0)), none=int(c.get("none", 0)),
                                 undecided=int(c.get("undecided", 0)) + int(c.get("unjudged", 0)),
                                 judged_units=int(d.loc[d["class"].isin(JUDGED), "unit"].nunique()),
                                 left_out_seen=0 if half == "open" else C.left_out(lines, cell, left)))
    return rows


def denominator(task, units, lines):
    """Per table (and `all`): the distinct identifier strings of the id and name columns by kind, on both halves
    (no answer of IDTrack); and per half, the rows whose identifier IDTrack's default call answers, by kind
    (`column` = `id_answered`)."""
    rows = []
    umasks, uleft = C.half_masks(units)
    ans = lines[lines["route"] == "idtrack"].set_index(["table", "row"])["answer"]
    for table_key in ["all"] + sorted(set(units["table"])):
        tm = np.ones(len(units), dtype=bool) if table_key == "all" else (units["table"] == table_key).to_numpy()
        d = units[tm & umasks["both"]]
        for col in ("id", "name"):
            s = d[["table", "row", col]].copy()
            s = s[s[col] != ""]
            # a name column holds names: a symbol shaped like an accession (a UniProt-like string) is a name there
            s["kind"] = [C.kind(x) for x in s[col]] if col == "id" else \
                [("empty" if C.kind(x) == "empty" else "name") for x in s[col]]
            distinct = s.drop_duplicates(col)
            tot = len(distinct)
            for k, g in distinct.groupby("kind"):
                rows.append(dict(task=task, table=table_key, half="both", column=col, kind=k, read=int(k in C.READ),
                                 strings=len(g), share=len(g) / tot if tot else np.nan, total=tot,
                                 judged_units=int(d.loc[d[col].isin(set(g[col])), "unit"].nunique()),
                                 left_out_seen=C.left_out(units, tm, uleft)))
        for half in HALVES:
            d = units[tm & umasks[half]]
            s = d[["table", "row", "unit", "id"]]
            s = s[s["id"] != ""].copy()
            s["kind"] = [C.kind(x) for x in s["id"]]
            j = s.set_index(["table", "row"]).join(ans, how="inner")
            for k, g in j.groupby("kind"):
                rows.append(dict(task=task, table=table_key, half=half, column="id_answered", kind=k,
                                 read=int(k in C.READ), strings=int((g["answer"] != "").sum()),
                                 share=(g["answer"] != "").mean(), total=len(g), judged_units=int(g["unit"].nunique()),
                                 left_out_seen=0 if half == "open" else C.left_out(units, tm, uleft)))
    return rows


def cases(task, units, lines):
    """Named cases by rules fixed before looking: among the open units the truth decides, (a) IDTrack right where the
    coalesced route is not (another gene first, then none), (b) the coalesced route right where IDTrack is not, (c)
    IDTrack on another gene where the coalesced route is right: in each, the identifier that the most rows of the
    task carry, ties by the identifier string."""
    roles = C.roles(task)
    co = [r for r, ro in roles.items() if ro == "coalesced"]
    if not co:
        return []
    op = lines[lines["fold"] == "open"]
    w = op.pivot_table(index=["table", "row", "unit"], columns="route", values="class", aggfunc="first").reset_index()
    if "idtrack" not in w.columns or co[0] not in w.columns:
        return []
    cnt = units.groupby("unit").size()
    w["rows_with_unit"] = w["unit"].map(cnt)
    u = units.set_index(["table", "row"])
    out = []
    rules = (("idtrack_right_coalesced_another", (w["idtrack"] == "right") & (w[co[0]] == "another")),
             ("idtrack_right_coalesced_none", (w["idtrack"] == "right") & (w[co[0]] == "none")),
             ("coalesced_right_idtrack_not", (w[co[0]] == "right") & w["idtrack"].isin(("none", "another", "tie"))),
             ("idtrack_another_coalesced_right", (w["idtrack"] == "another") & (w[co[0]] == "right")))
    for rule, mask in rules:
        x = w[mask].sort_values(["rows_with_unit", "unit"], ascending=[False, True])
        if x.empty:
            continue
        r = x.iloc[0]
        ur = u.loc[(r["table"], r["row"])]
        ans = op[(op["table"] == r["table"]) & (op["row"] == r["row"])].set_index("route")["answer"]
        out.append(dict(task=task, rule=rule, table=r["table"], row=r["row"], id=ur["id"], name=ur["name"],
                        id_status=ur["id_status"], truth=ur["truth"], idtrack=ans.get("idtrack", ""),
                        coalesced=ans.get(co[0], ""), usual=";".join(f"{k}={ans.get(k, '')}" for k, ro in
                                                                     roles.items() if ro == "usual"),
                        rows_with_unit=int(r["rows_with_unit"]), candidates=int(mask.sum())))
    return out


def panel(task, units, lines):
    """Per table and half, the two columns of the panel "what comes back can be counted before joining": the share
    of units the target release's own Ensembl table does not attach (by the row's identifier where it has one, else by
    its name: the routes marked `target` in `design.tsv`; every unit, no IDTrack involved, the same on every half),
    and, on the units of the half the truth decides, the share the usual route does not read right and the default
    call (`idtrack`) reads right, with each one's count on another gene beside it."""
    d = C.design()
    d = d[d["task"] == task]
    tid = d.loc[d["target"] == "id", "route"].tolist()
    tname = d.loc[d["target"] == "name", "route"].tolist()
    usual = d.loc[d["role"] == "usual", "route"].tolist()
    ans = lines.pivot_table(index=["table", "row"], columns="route", values="answer", aggfunc="first")
    cls = lines.pivot_table(index=["table", "row"], columns="route", values="class", aggfunc="first")
    u = units.set_index(["table", "row"])
    umasks, uleft = C.half_masks(units)
    umasks = {h: pd.Series(m, index=u.index) for h, m in umasks.items()}
    uleft = pd.Series(uleft, index=u.index)
    has_id = u["id"].map(lambda x: C.kind(x) not in ("empty", "name"))
    rows = []
    for table_key in ["all"] + sorted(set(units["table"])):
        idx = u.index if table_key == "all" else u.index[u.index.get_level_values(0) == table_key]
        a = ans.reindex(idx)
        att_id = a[tid[0]].fillna("") != "" if tid else pd.Series(False, index=idx)
        att_name = a[tname[0]].fillna("") != "" if tname else pd.Series(False, index=idx)
        attached = (has_id.reindex(idx) & att_id) | (~has_id.reindex(idx) & att_name)
        c = cls.reindex(idx)
        decided = c.get("idtrack", pd.Series("", index=idx)).isin(JUDGED)
        release = ";".join(sorted(set(units.loc[units["table"].eq(table_key) | (table_key == "all"),
                                                "target_release"])))
        gone = int(u.loc[idx].loc[uleft.reindex(idx), "unit"].nunique())
        for half in HALVES:
            op = umasks[half].reindex(idx) & decided
            for us in usual:
                co = c.loc[op]
                n = len(co)
                not_right = int((co[us] != "right").sum())
                back = int(((co[us] != "right") & (co["idtrack"] == "right")).sum())
                rows.append(dict(task=task, table=table_key, half=half, usual=us, units=len(idx),
                                 not_attached=int((~attached).sum()),
                                 not_attached_share=float((~attached).mean()) if len(idx) else np.nan, judged=n,
                                 usual_not_right=not_right,
                                 usual_another=int(co[us].isin(("another", "answered_none")).sum()),
                                 read_back=back, read_back_share=back / n if n else np.nan,
                                 idtrack_another=int(co["idtrack"].isin(("another", "answered_none")).sum()),
                                 target_release=release, judged_units=int(u.loc[co.index, "unit"].nunique()),
                                 left_out_seen=0 if half == "open" else gone))
    return rows


def halves_table(rows, first=("task", "table")):
    """A summary's rows as a table, its half column after the columns that name its cell."""
    df = pd.DataFrame(rows)
    if df.empty or "half" not in df:
        return df
    lead = [c for c in first if c in df] + ["half"]
    return df[lead + [c for c in df.columns if c not in lead]]


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        sys.exit(__doc__)
    label, task = argv
    units, lines = lines_of(task, label)
    o = lambda name: C.scores(label, task, name)  # noqa: E731
    orgs = C.organisms_of(units)
    by_table = lambda df: df["table"].map(orgs) if len(df) else None  # noqa: E731
    masks = C.half_masks(lines)
    pn = halves_table(panel(task, units, lines))
    C.write_halves(pn, o("panel.tsv"), np.ones(len(pn), dtype=bool), organisms=by_table(pn))
    # every route's verdict per line, IDTrack's on both halves: a file of the sealed half (`steps.SEALED`)
    C.write_tsv(lines[["table", "row", "unit", "fold", "organism", "route", "role", "answer", "class", "right_x",
                       "another_x", "near_flag", "via", "read_release", "status", "decided_by", "bridges"]],
                o("lines.tsv.gz"))
    r = halves_table(rates(task, lines, masks))
    C.write_halves(r, o("rates.tsv"), C.sealed_mask(r, task), organisms=by_table(r))
    p = halves_table(paired(task, lines, masks))
    C.write_halves(p, o("paired.tsv"), np.ones(len(p), dtype=bool), organisms=by_table(p))
    go, oc = graph_only(task, units, lines)
    write_lines(go, o("graph_only.tsv"))
    write_lines(oc, o("coalesced_only.tsv"))
    gos = halves_table(summary_of(task, go, "only_idtrack", units["table"]) + summary_of(
        task, oc.assign(**{"class": oc["class_co"]}) if len(oc) else oc, "only_coalesced", units["table"]))
    C.write_halves(gos, o("graph_only_summary.tsv"), np.ones(len(gos), dtype=bool), organisms=by_table(gos))
    w = halves_table(withdrawn(task, units, lines, masks), first=("task", "id_db", "id_status", "route"))
    C.write_halves(w, o("withdrawn.tsv"), C.sealed_mask(w, task),
                   organisms=[orgs["all"]] * len(w))
    dn = halves_table(denominator(task, units, lines))
    C.write_halves(dn, o("denominator.tsv"), (dn["column"] == "id_answered").to_numpy() if len(dn) else [],
                   organisms=by_table(dn))
    # the named cases: the open half's, by their rules
    C.write_tsv(pd.DataFrame(cases(task, units, lines)), o("cases.tsv"))
    print(task, len(units), "units", len(lines), "lines")


if __name__ == "__main__":
    main()
