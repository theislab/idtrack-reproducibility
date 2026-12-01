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
- `cases.tsv`: the named cases by the rules of the document;
- `panel.tsv`: per table, the share of units the target release's own table does not attach (countable before any
  join) beside the share the usual route does not read right and the default call reads right (`panel`).

**One rule for an answer of several genes** (`expectation`), for every route alike: the expected outcome of taking one
of its genes at random (a tie of k genes holding m truth genes counts m/k right and (k - m)/k on another gene). The
counts by class are printed beside it; the rates and paired differences carry both (`right` and `right_expected`).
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
COMPARE = ("coalesced", "coalesced_other", "usual", "usual_fair", "own_key")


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
    lines["right_x"], lines["another_x"] = expectation(lines)
    return units, lines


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
    judged = sub[sub["class"].isin(JUDGED)]
    rx = float(judged["right_x"].sum()) if "right_x" in judged else float(right)
    ax = float(judged["another_x"].sum()) if "another_x" in judged else float(another)
    d["right_expected"], d["another_expected"] = rx, ax
    d["right_expected_share"] = rx / n if n else np.nan
    d["right_expected_low"], d["right_expected_high"] = C.wilson(rx, n)
    d["another_expected_share"] = ax / n if n else np.nan
    d["another_expected_low"], d["another_expected_high"] = C.wilson(ax, n)
    return d


def per_unit(sub):
    """One class per distinct unit: its rows' most frequent class (ties by the order of `common.CLASSES`)."""
    order = {k: i for i, k in enumerate(C.CLASSES + ("undecided", "sealed"))}
    g = sub.groupby(["unit", "class"]).size().reset_index(name="n")
    g["o"] = g["class"].map(order)
    g = g.sort_values(["unit", "n", "o"], ascending=[True, False, True]).drop_duplicates("unit")
    g["near_flag"] = 0
    if "right_x" in sub:
        x = sub.groupby(["unit", "class"])[["right_x", "another_x"]].mean()
        g = g.join(x, on=["unit", "class"])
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
    ex = {v: op.pivot_table(index=["table", "row", "cluster", "unit"], columns="route", values=v,
                            aggfunc="first").reset_index() for v in ("right_x", "another_x")}
    roles = C.roles(task)
    idts = [r for r, ro in roles.items() if ro in ("idtrack", "idtrack_dated", "idtrack_recorded", "idtrack_extra")]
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
                d = dict(task=task, table=table_key, idtrack=a, other=b, other_role=roles[b], units=len(x))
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


def panel(task, units, lines):
    """Per table, the two columns of the panel "what comes back can be counted before joining": the share of units
    the target release's own Ensembl table does not attach (by the row's identifier where it has one, else by its
    name: the routes marked `target` in `design.tsv`; every unit, no IDTrack involved), and, on the open units the
    truth decides, the share the usual route does not read right and the default call (`idtrack`) reads right, with
    each one's count on another gene beside it."""
    d = C.design()
    d = d[d["task"] == task]
    tid = d.loc[d["target"] == "id", "route"].tolist()
    tname = d.loc[d["target"] == "name", "route"].tolist()
    usual = d.loc[d["role"] == "usual", "route"].tolist()
    ans = lines.pivot_table(index=["table", "row"], columns="route", values="answer", aggfunc="first")
    cls = lines.pivot_table(index=["table", "row"], columns="route", values="class", aggfunc="first")
    u = units.set_index(["table", "row"])
    has_id = u["id"].map(lambda x: C.kind(x) not in ("empty", "name"))
    rows = []
    for table_key in ["all"] + sorted(set(units["table"])):
        idx = u.index if table_key == "all" else u.index[u.index.get_level_values(0) == table_key]
        a = ans.reindex(idx)
        att_id = a[tid[0]].fillna("") != "" if tid else pd.Series(False, index=idx)
        att_name = a[tname[0]].fillna("") != "" if tname else pd.Series(False, index=idx)
        attached = (has_id.reindex(idx) & att_id) | (~has_id.reindex(idx) & att_name)
        c = cls.reindex(idx)
        op = (u.loc[idx, "fold"] == "open") & c.get("idtrack", pd.Series("", index=idx)).isin(JUDGED)
        for us in usual:
            co = c.loc[op]
            n = len(co)
            not_right = int((co[us] != "right").sum())
            back = int(((co[us] != "right") & (co["idtrack"] == "right")).sum())
            rows.append(dict(task=task, table=table_key, usual=us, units=len(idx), not_attached=int((~attached).sum()),
                             not_attached_share=float((~attached).mean()) if len(idx) else np.nan, open_judged=n,
                             usual_not_right=not_right, usual_another=int(co[us].isin(("another",
                                                                                         "answered_none")).sum()),
                             read_back=back, read_back_share=back / n if n else np.nan,
                             idtrack_another=int(co["idtrack"].isin(("another", "answered_none")).sum()),
                             target_release=";".join(sorted(set(units.loc[units["table"].eq(table_key) |
                                                                           (table_key == "all"),
                                                                           "target_release"])))))
    return rows


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        sys.exit(__doc__)
    label, task = argv
    units, lines = lines_of(task, label)
    o = lambda name: C.scores(label, task, name)  # noqa: E731
    C.write_tsv(pd.DataFrame(panel(task, units, lines)), o("panel.tsv"))
    C.write_tsv(lines[["table", "row", "unit", "fold", "route", "role", "answer", "class", "right_x", "another_x",
                       "near_flag", "via",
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
