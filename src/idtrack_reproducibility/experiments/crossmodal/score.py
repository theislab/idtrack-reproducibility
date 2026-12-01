"""Every route's verdict per unit and the experiment's tables, for one version of IDTrack.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.score <label> <task>

Reads, per task, `tables/<task>/units.tsv.gz`, `routes/<task>.tsv.gz` and IDTrack's answers
(`answers/<label>/<task>__<organism>.tsv.gz`); a task whose truth is judged by data (a task module `<task>.judge` with a
function `verdicts(units, lines)`) has its classes from it, every other task from the one rule of
`common.verdict`. A row that asked IDTrack several strings (the members of a protein group) takes the first member in
order that IDTrack answers. **The fold**: the classes of IDTrack's readings are computed on the open half only (on a
sealed unit they are `sealed`, never computed); the routes that read no IDTrack are scored on every unit and on the
open half apart. Writes into `scores/<label>/<task>/` (`report` gathers every task's tables into `scores/<label>/`):

- `lines.tsv.gz`: one row per unit and route: the answer, its class (`common.CLASSES`, or `sealed`), `near`
  (1: an answer on another gene lies at the truth's place), the source that answered a coalesced route, and for
  IDTrack the release the identifier was read at, the status and what decided it;
- `rates.tsv`: per task, table (`all`: every table of the task), route and half (`open`; `all` and `sealed` for the
  routes without IDTrack): units judged, each class's count, right and another with Wilson intervals, the share
  undecided; per distinct unit as well (`per`: `row` or `unit`; a distinct unit takes its rows' most frequent class);
- `paired.tsv`: IDTrack's readings against the coalesced routes and the usual route, on the open units the truth
  decides: right, another and none of each, their differences with bootstrap intervals over the task's clusters and
  over units (1,000 draws, seed 20261130), restored (IDTrack right where the other is not) and harm (IDTrack on
  another gene where the other was right or answered nothing);
- `graph_only.tsv` (the open rows IDTrack answers and no source of the coalesced route does, each with its class, the
  release it was read at, the decision, the bridges and the identifier's record status), `coalesced_only.tsv` (the
  reverse), and `graph_only_summary.tsv` (their counts with Wilson intervals, per task);
- `withdrawn.tsv`: per task and database, the open units whose identifier its database replaced, withdrew or deleted:
  how many IDTrack and the coalesced route answer, and how many of those are right, on another gene or answered
  where the truth names no gene;
- `denominator.tsv`: per task, table and column, the distinct identifier strings by kind (`common.kind`), whether the
  package reads the kind, and the share IDTrack answers on the open half;
- `cases.tsv`: the named cases by the rules of the document.
"""
import importlib
import os
import sys

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C

SEED = 20261130
DRAWS = 1000
IDT_ROLES = ("idtrack", "idtrack_dated", "idtrack_recorded", "idtrack_extra")
COMPARE = ("coalesced", "coalesced_other", "usual", "usual_fair")


def load_answers(label, task, organisms):
    frames = []
    for org in organisms:
        p = C.answers(label, f"{task}__{org}.tsv.gz")
        if os.path.exists(p):
            a = C.read_tsv(p)
            frames.append(a[a["task"] == task])
    if not frames:
        return pd.DataFrame(columns=["table", "row", "reading", "best"])
    a = pd.concat(frames, ignore_index=True)
    a["member_i"] = pd.to_numeric(a["member"], errors="coerce").fillna(0).astype(int)
    a["has"] = a["best"] != ""
    # the first member in order that IDTrack answers, else the first member
    a = a.sort_values(["table", "row", "reading", "has", "member_i"], ascending=[True, True, True, False, True])
    return a.drop_duplicates(["table", "row", "reading"], keep="first")


def lines_of(task, label):
    """(units, lines) of one task: one line per unit and route."""
    units = C.read_tsv(C.tables(task, "units.tsv.gz"))
    roles = C.roles(task)
    routes = C.read_tsv(C.routes_file(task))
    routes = routes[routes["route"].isin(roles)]
    ans = load_answers(label, task, sorted(set(units["organism"])))
    idt = ans.rename(columns={"reading": "route", "best": "answer"})
    idt = idt[idt["route"].isin(roles)]
    idt = idt.assign(via="")[["table", "row", "route", "answer", "via", "read_release", "status", "decided_by",
                              "bridges", "from_databases", "string"]]
    lines = pd.concat([routes.drop(columns=["task"]), idt], ignore_index=True)
    lines = lines.merge(units[["table", "row", "unit", "fold", "cluster", "truth", "truth_status", "near"]],
                        on=["table", "row"], how="inner")
    lines["role"] = lines["route"].map(roles)
    for c in ("read_release", "status", "decided_by", "bridges", "from_databases", "string"):
        lines[c] = lines[c].fillna("")
    lines["near_flag"] = 0
    judge = _judge(task)
    if judge is not None:
        lines["class"] = judge.verdicts(units, lines)
    else:
        cls, near = [], []
        for a, t, s, n in zip(lines["answer"], lines["truth"], lines["truth_status"], lines["near"]):
            a, t = C.split(a), C.split(t)
            v = C.verdict(a, t, s)
            cls.append(v or "undecided")
            near.append(int(v == "another" and bool(a) and a <= (C.split(n) | t)))
        lines["class"], lines["near_flag"] = cls, near
    sealed = lines["role"].isin(IDT_ROLES) & (lines["fold"] != "open")
    lines.loc[sealed, ["class", "answer", "read_release", "decided_by", "bridges", "status"]] = \
        ["sealed", "", "", "", "", ""]
    lines.loc[sealed, "near_flag"] = 0
    return units, lines


def _judge(task):
    try:
        return importlib.import_module(f"idtrack_reproducibility.experiments.crossmodal.{task}.judge")
    except ModuleNotFoundError:
        return None


JUDGED = ("right", "tie", "another", "indeterminate", "unjudged", "none", "rightly_none", "answered_none")


def rate_row(task, table, route, role, half, per, sub):
    c = sub["class"].value_counts()
    n = int(sum(c.get(k, 0) for k in JUDGED))
    right, another = int(c.get("right", 0)), int(c.get("another", 0)) + int(c.get("answered_none", 0))
    rl, rh = C.wilson(right, n)
    al, ah = C.wilson(another, n)
    d = dict(task=task, table=table, route=route, role=role, half=half, per=per, units=n,
             undecided=int(c.get("undecided", 0)), right_share=right / n if n else np.nan, right_low=rl,
             right_high=rh, another_share=another / n if n else np.nan, another_low=al, another_high=ah,
             another_near=int(sub.loc[sub["class"] == "another", "near_flag"].astype(int).sum()))
    for k in JUDGED:
        d[k] = int(c.get(k, 0))
    return d


def per_unit(sub):
    """One class per distinct unit: its rows' most frequent class (ties by the order of `common.CLASSES`)."""
    order = {k: i for i, k in enumerate(C.CLASSES + ("undecided", "sealed"))}
    g = sub.groupby(["unit", "class"]).size().reset_index(name="n")
    g["o"] = g["class"].map(order)
    g = g.sort_values(["unit", "n", "o"], ascending=[True, False, True]).drop_duplicates("unit")
    g["near_flag"] = 0
    return g


def rates(task, lines):
    rows = []
    for (table_key, tsub) in [("all", lines)] + list(lines.groupby("table")):
        for (route, role), sub in tsub.groupby(["route", "role"]):
            halves = [("open", sub[sub["fold"] == "open"])]
            if role not in IDT_ROLES:
                halves += [("all", sub), ("sealed", sub[sub["fold"] == "sealed"])]
            for half, hs in halves:
                rows.append(rate_row(task, table_key, route, role, half, "row", hs))
                rows.append(rate_row(task, table_key, route, role, half, "unit", per_unit(hs)))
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


def paired(task, lines):
    rng = np.random.default_rng(SEED)
    rows = []
    op = lines[(lines["fold"] == "open")]
    wide = op.pivot_table(index=["table", "row", "cluster", "unit"], columns="route", values="class",
                          aggfunc="first").reset_index()
    roles = C.roles(task)
    idts = [r for r, ro in roles.items() if ro in ("idtrack", "idtrack_dated", "idtrack_recorded", "idtrack_extra")]
    others = [r for r, ro in roles.items() if ro in COMPARE]
    for table_key, w in [("all", wide)] + list(wide.groupby("table")):
        for a in idts:
            for b in others:
                if a not in w.columns or b not in w.columns:
                    continue
                x = w[w[a].isin(JUDGED) & w[b].isin(JUDGED)]
                if x.empty:
                    continue
                d = dict(task=task, table=table_key, idtrack=a, other=b, other_role=roles[b], units=len(x))
                for name, ka in (("right", ("right",)), ("another", ("another", "answered_none")),
                                 ("none", ("none",))):
                    ia, ib = x[a].isin(ka).astype(int), x[b].isin(ka).astype(int)
                    d[f"{name}_idtrack"], d[f"{name}_other"] = int(ia.sum()), int(ib.sum())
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


def graph_only(task, units, lines):
    roles = C.roles(task)
    co = [r for r, ro in roles.items() if ro == "coalesced"]
    if not co or "idtrack" not in roles:
        return pd.DataFrame(), pd.DataFrame()
    op = lines[lines["fold"] == "open"]
    i = op[op["route"] == "idtrack"].set_index(["table", "row"])
    c = op[op["route"] == co[0]].set_index(["table", "row"])
    both = i.join(c[["answer", "class", "via"]], suffixes=("", "_co"), how="inner")
    u = units.set_index(["table", "row"])[["id", "id_db", "id_kind", "id_status", "name"]]
    both = both.join(u, how="left").reset_index()
    keep = ["table", "row", "id", "id_db", "id_kind", "id_status", "name", "answer", "class", "near_flag",
            "read_release", "decided_by", "bridges", "from_databases", "answer_co", "class_co", "via_co"]
    go = both[(both["answer"] != "") & (both["answer_co"] == "")][keep].assign(task=task)
    oc = both[(both["answer"] == "") & (both["answer_co"] != "")][keep].assign(task=task)
    return go, oc


def summary_of(task, df, which, key="class"):
    rows = []
    for table_key, d in [("all", df)] + (list(df.groupby("table")) if len(df) else []):
        c = d[key].value_counts() if len(d) else pd.Series(dtype=int)
        judged = int(sum(c.get(k, 0) for k in JUDGED))
        right = int(c.get("right", 0))
        lo, hi = C.wilson(right, judged)
        rows.append(dict(task=task, table=table_key, which=which, rows=len(d), judged=judged, right=right,
                         tie=int(c.get("tie", 0)), another=int(c.get("another", 0)) + int(c.get("answered_none", 0)),
                         indeterminate=int(c.get("indeterminate", 0)), undecided=int(c.get("undecided", 0)) +
                         int(c.get("unjudged", 0)), right_share=right / judged if judged else np.nan, right_low=lo,
                         right_high=hi))
    return rows


def withdrawn(task, units, lines):
    roles = C.roles(task)
    co = [r for r, ro in roles.items() if ro == "coalesced"]
    rows = []
    op = lines[(lines["fold"] == "open")]
    u = units.set_index(["table", "row"])[["id_db", "id_status"]]
    for route in ["idtrack"] + co[:1]:
        sub = op[op["route"] == route].set_index(["table", "row"]).join(u, how="left").reset_index()
        sub = sub[sub["id_status"].isin(("replaced", "secondary", "withdrawn", "deleted"))]
        for (db, st), d in sub.groupby(["id_db", "id_status"]):
            c = d["class"].value_counts()
            ans = int((d["answer"] != "").sum())
            rows.append(dict(task=task, id_db=db, id_status=st, route=route, units=len(d), answered=ans,
                             right=int(c.get("right", 0)), tie=int(c.get("tie", 0)),
                             another=int(c.get("another", 0)), answered_none=int(c.get("answered_none", 0)),
                             rightly_none=int(c.get("rightly_none", 0)), none=int(c.get("none", 0)),
                             undecided=int(c.get("undecided", 0)) + int(c.get("unjudged", 0))))
    return rows


def denominator(task, units, lines):
    rows = []
    op = lines[(lines["fold"] == "open") & (lines["route"] == "idtrack")].set_index(["table", "row"])["answer"]
    for table_key, d in [("all", units)] + list(units.groupby("table")):
        for col in ("id", "name"):
            s = d[["table", "row", col]].copy()
            s = s[s[col] != ""]
            # a name column holds names: a symbol shaped like an accession (a UniProt-like string) is a name there
            s["kind"] = [C.kind(x) for x in s[col]] if col == "id" else \
                [("empty" if C.kind(x) == "empty" else "name") for x in s[col]]
            distinct = s.drop_duplicates(col)
            tot = len(distinct)
            for k, g in distinct.groupby("kind"):
                rows.append(dict(task=task, table=table_key, column=col, kind=k, read=int(k in C.READ),
                                 strings=len(g), share=len(g) / tot if tot else np.nan, total=tot))
        if True:
            s = d[["table", "row", "id"]]
            s = s[s["id"] != ""].copy()
            s["kind"] = [C.kind(x) for x in s["id"]]
            j = s.set_index(["table", "row"]).join(op, how="inner")
            for k, g in j.groupby("kind"):
                rows.append(dict(task=task, table=table_key, column="id_open_answered", kind=k, read=int(k in C.READ),
                                 strings=int((g["answer"] != "").sum()), share=(g["answer"] != "").mean(),
                                 total=len(g)))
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


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        sys.exit(__doc__)
    label, task = argv
    units, lines = lines_of(task, label)
    o = lambda name: C.scores(label, task, name)  # noqa: E731
    C.write_tsv(lines[["table", "row", "unit", "fold", "route", "role", "answer", "class", "near_flag", "via",
                       "read_release", "status", "decided_by", "bridges"]], o("lines.tsv.gz"))
    C.write_tsv(pd.DataFrame(rates(task, lines)), o("rates.tsv"))
    C.write_tsv(pd.DataFrame(paired(task, lines)), o("paired.tsv"))
    go, oc = graph_only(task, units, lines)
    C.write_tsv(go, o("graph_only.tsv"))
    C.write_tsv(oc, o("coalesced_only.tsv"))
    gos = summary_of(task, go, "only_idtrack") + summary_of(
        task, oc.assign(**{"class": oc["class_co"]}) if len(oc) else oc, "only_coalesced")
    C.write_tsv(pd.DataFrame(gos), o("graph_only_summary.tsv"))
    C.write_tsv(pd.DataFrame(withdrawn(task, units, lines)), o("withdrawn.tsv"))
    C.write_tsv(pd.DataFrame(denominator(task, units, lines)), o("denominator.tsv"))
    C.write_tsv(pd.DataFrame(cases(task, units, lines)), o("cases.tsv"))
    print(task, len(units), "units", len(lines), "lines")


if __name__ == "__main__":
    main()
