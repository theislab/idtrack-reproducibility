"""Score every route's answer of every row against the truth, by fold, input, organism and the rows at issue.

    python -m idtrack_reproducibility.experiments.uc_lists.score --label <IDTrack's version>

One rule scores one answer (a set of gene ids at the target release) against the truth of the row (`routes.py`):

- truth `alive` (the reference's gene is listed at the target release): `right` when the answer is that gene alone;
  `wrong` when it is one other gene; `several` when it holds more than one gene (`several_with_truth` counts those that
  hold it); `none` when it is empty;
- truth `gene_record` or `subgene_record` (the gene was retired; Ensembl's record names successors): `right` when the
  answer is one gene among the successors, `wrong` when one gene outside them, `several`, `none` as above;
- truth `none` (retired, the record names no successor in either tier): not scored; counted apart (`record_none`) with
  the rows each route answers anyway (`record_none_answered`): no truth of this experiment says whether such an answer
  (by name, or across mouse's change of assembly where the record often names no successor) is right;
- rows whose truth is `several`, `not_held` or `no_reference` are counted apart and never scored, and so are the rows
  whose token the list itself carries on more than one row (`repeated_in_list`: two genes of one name in the list's
  own reference; only their place in the list tells them apart, and every reading by name gives both rows one answer).

`harm`: a row a route answers wrongly (one other gene, or several genes) where `exact_target` was right or gave
nothing: a gene put into the wrong row. `at_issue`: the rows `exact_target` does not get right (the rows a route can
restore).

Writes `derived/scores/<label>/`: `rows.tsv.gz` (per row: truth, every route's outcome, fold), `table.tsv` (per input,
route: counts, shares with Wilson 95 % intervals, on all rows and on the rows at issue; `fold` the input's half,
`seen` whether it is a unit of the sealed half seen before the freeze, and, the input being one unit of the fold,
`judged_units` and `seen_left_out` as `fold.halves` counts it: `judged_of`),
`pooled.tsv` (per class of input, organism, half and route: shares pooled over inputs with a bootstrap over series),
`paired.tsv` (IDTrack's routes against each other route on the same rows, per half: the difference of right shares
with its bootstrap interval), `dating.tsv`, `agreement.tsv` (truth T1 against the committees' dated record T2),
`examples.tsv`, `faults.tsv`.

Every input of both halves is scored by every route, IDTrack's included. The pooled shares and the paired differences
are written for the open half, the sealed half and both (`fold.halves` over the inputs; column `fold`), each row with
its judged units (`judged_units`: the distinct units of the fold its inputs are drawn from, so that two lists of one
series are one unit) and the units of the sealed half left out as seen (`seen_left_out`). An
input's half is drawn from its members, the units of the fold (`members`: a deposit's series, a vendor's whole list
by its checksum, a published table by its file's checksum; `reference.py` writes the half, `fold.of_units`), and
`fold.halves` reads the member that decides it (`fold_unit`); `seen` says whether a member is a unit of the sealed half
seen before the freeze. The rows of IDTrack's routes held out (`fold.held_out`), with those of every route compared with
them, lie in the sealed twins `table_sealed.tsv`, `pooled_sealed.tsv`, `paired_sealed.tsv` and `dating_sealed.tsv`
(`experiments/sealed_twin.py`); in `dating.tsv` a sealed input's row keeps the dating by hand with IDTrack's columns
empty. The named examples and IDTrack's faults are of the open half; `examples.tsv` also holds the example of one
table read by the annotation of three consecutive releases (kind `one_table`, by the rule of `one_table`).
"""
import argparse
import collections
import math
import os
import random

from idtrack_reproducibility.experiments import bands as B
from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as SV
from idtrack_reproducibility.experiments.uc_lists import design as D
from idtrack_reproducibility.experiments.uc_lists import routes as RT
from idtrack_reproducibility.target import TARGET

ROUTES = ["exact_target", "committee", "updater_target", "two_line", "table_right", "table_right_join",
          "table_right_tiers",
          "table_before",
          "table_after", "table_hand"]
IDT = ["idtrack_undated", "idtrack_selfdated", "idtrack_given", "idtrack_undated_recorded",
       "idtrack_selfdated_recorded", "idtrack_given_recorded"]
SCORED = ("alive", "gene_record", "subgene_record")
EXPERIMENT = "uc_lists"


def wilson(k, n, z=1.959964):
    if n == 0:
        return "", ""
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return round(max(0.0, c - h), 6), round(min(1.0, c + h), 6)


def outcome(truth_class, truth_target, answer):
    ans = set(answer.split()) if answer else set()
    tr = set(truth_target.split()) if truth_target else set()
    if truth_class == "none":
        return "right" if not ans else "unjudged"
    if not ans:
        return "none"
    if len(ans) > 1:
        return "several_with_truth" if ans & tr else "several"
    return "right" if ans <= tr else "wrong"


def unit_tables():
    """({content: [unit]} of the vendor's lists, of the published tables): their units of the fold, the whole list's
    checksum (`vendor.py`) and the file's checksum (`published.py`)."""
    def table(*parts):
        p = D.derived(*parts)
        return D.read_tsv(p) if os.path.exists(p) else []

    return ({v["content"]: [v["whole"]] for v in table("vendor", "lists.tsv")},
            {v["content"]: [v["file_sha256"]] for v in table("published", "lists.tsv")})


def members(d, vendor, published):
    """The units of the fold an input's half is drawn from (a row of `deposits.tsv`, as `reference.py` draws its
    `fold`): a deposit's series, a vendor's list by the checksum of its whole list, a published table by its file's
    checksum."""
    if d["input"].startswith("deposit"):
        return d["series"].split()
    if d["input"].startswith("vendor_"):
        return vendor[d["content"]]
    return published[d["content"]]


def members_cell(units):
    """The column `members` of a row: the input's units of the fold, `;`-joined (the units `exercise check` reads)."""
    return ";".join(sorted(units))


def fold_unit(units, gone):
    """The unit `fold.halves` reads for an input of the members `units`: a member seen before the freeze (`gone`),
    else one sealed as the fold was drawn, else the first. So the input is left out of the sealed half as seen where a
    member was, and the split's test of a unit sealed as drawn holds where a member is sealed as drawn, as
    `fold.of_units` draws the input's half; never by the checksum of its content, which is no unit of the fold."""
    units = sorted(units)
    return next((u for u in units if u in gone), next((u for u in units if FO.drawn(u) == "sealed"), units[0]))


def judged_of(fold, unit, gone):
    """(judged units, units left out as seen) of one row of `table.tsv`: its input is one unit of the fold (`unit`, the
    member that decides its half, `fold_unit`), counted as `fold.halves` counts it: judged in its half, or, where it is
    a unit of the sealed half seen before the freeze (`gone`), left out of the sealed half (`seen_left_out` 1)."""
    parts = {h: (rows, left) for h, rows, left in FO.halves([unit], EXPERIMENT, str, lambda _: fold)}
    return len(parts["open"][0]) + len(parts["sealed"][0]), parts["sealed"][1]


def load(version):
    deposits = D.read_tsv(D.derived("reference", "deposits.tsv"))
    vendor, published = unit_tables()
    out = []
    for d in deposits:
        d = dict(d, units=members(d, vendor, published))
        if d["input"] == "deposit":  # a deposit's class by the mode of its truth: order (row identity), set, none
            d = dict(d, input=f"deposit_{d['mode'] or 'none'}")
        c = d["content"]
        tpath = D.derived("routes", f"{c}.truth.tsv.gz")
        if not os.path.exists(tpath):
            continue
        truth = {r["row"]: r for r in D.read_tsv(tpath)}
        ans = collections.defaultdict(dict)
        for r in D.read_tsv(D.derived("routes", f"{c}.tsv.gz")):
            ans[r["row"]][r["route"]] = r
        ipath = D.answers(version, d["organism"], f"{c}.tsv.gz")
        if os.path.exists(ipath):
            for r in D.read_tsv(ipath):
                ans[r["row"]][r["route"]] = r
        out.append((d, truth, ans))
    return out


def boot_ci(units, stat, n, seed):
    """Percentile 95 % interval of stat over `n` resamples of the units (with replacement)."""
    rng = random.Random(seed)
    vals = []
    for _ in range(n):
        s = [units[rng.randrange(len(units))] for _ in units]
        v = stat(s)
        if v is not None:
            vals.append(v)
    if not vals:
        return "", ""
    vals.sort()
    return round(vals[int(0.025 * len(vals))], 6), round(vals[min(len(vals) - 1, int(0.975 * len(vals)))], 6)


def build(version):
    des = D.design()
    nboot, seed = des["score"]["bootstrap"], des["dating"]["seed"]
    loaded = load(version)
    out = D.derived("scores", version)
    rows_out, table = [], []
    per_input = collections.defaultdict(list)
    gone = FO.seen(EXPERIMENT)
    unit_of = {d["content"]: fold_unit(d["units"], gone) for d, _, _ in loaded}
    for d, truth, ans in loaded:
        routes = ROUTES + IDT
        counts = {r: collections.Counter() for r in routes}
        issue = {r: collections.Counter() for r in routes}
        repeats = collections.Counter(t["token"] for t in truth.values())
        for row, t in truth.items():
            a = ans.get(row, {})
            if t["truth_class"] in SCORED and repeats[t["token"]] > 1:
                t = dict(t, truth_class="repeated_in_list")  # the list names two rows alike: no reading by name tells them apart
            if t["truth_class"] not in SCORED:
                for r in routes:
                    counts[r]["undecided_" + t["truth_class"]] += 1
                    if t["truth_class"] == "none" and r in a and a[r]["answer"]:
                        counts[r]["record_none_answered"] += 1
                continue
            oc = {r: outcome(t["truth_class"], t["truth_target"], a[r]["answer"]) if r in a else "missing"
                  for r in routes}
            at_issue = oc.get("exact_target") != "right"
            rec = dict(input=d["input"], content=d["content"], series=d["series"], members=members_cell(d["units"]),
                       organism=d["organism"], fold=d["fold"], row=row, token=t["token"], truth_class=t["truth_class"],
                       truth_target=t["truth_target"],
                       biotype=t["biotype"], at_issue=int(at_issue))
            for r in routes:
                o = oc[r]
                harm = o in ("wrong", "several") and oc.get("exact_target") in ("right", "none")
                counts[r][o] += 1
                counts[r]["harm"] += harm
                counts[r]["n"] += 1
                if at_issue:
                    issue[r][o] += 1
                    issue[r]["n"] += 1
                rec[r] = o
                rec[r + "_answer"] = a[r]["answer"] if r in a else ""
            rows_out.append(rec)
        unit = d["series"]
        judged, left = judged_of(d["fold"], unit_of[d["content"]], gone)
        for r in routes:
            c, i = counts[r], issue[r]
            lo, hi = wilson(c["right"], c["n"])
            ilo, ihi = wilson(i["right"], i["n"])
            table.append(dict(input=d["input"], content=d["content"], series=d["series"],
                              members=members_cell(d["units"]), organism=d["organism"], fold=d["fold"],
                              seen=int(any(u in gone for u in d["units"])), judged_units=judged,
                              seen_left_out=left, route=r, n=c["n"],
                              right=c["right"], wrong=c["wrong"],
                              several=c["several"] + c["several_with_truth"], several_with_truth=c["several_with_truth"],
                              none=c["none"], unjudged=c["unjudged"], harm=c["harm"],
                              right_share=round(c["right"] / c["n"], 6) if c["n"] else "", right_lo=lo, right_hi=hi,
                              at_issue_n=i["n"], at_issue_right=i["right"], at_issue_wrong=i["wrong"],
                              at_issue_share=round(i["right"] / i["n"], 6) if i["n"] else "", at_issue_lo=ilo,
                              at_issue_hi=ihi,
                              undecided=sum(v for k, v in c.items() if k.startswith("undecided_")),
                              repeated_in_list=c["undecided_repeated_in_list"], record_none=c["undecided_none"],
                              record_none_answered=c["record_none_answered"]))
            per_input[(d["input"], d["organism"], r)].append(dict(
                content=d["content"], unit=unit_of[d["content"]], fold=d["fold"], series=unit,
                counts=collections.Counter({"n": c["n"], "right": c["right"], "wrong": c["wrong"], "harm": c["harm"],
                                            "in": i["n"], "iright": i["right"]})))
    D.write_tsv(os.path.join(out, "rows.tsv.gz"), rows_out,
                list(dict.fromkeys(k for r in rows_out for k in r)) if rows_out else None)
    write_halves(table, os.path.join(out, "table.tsv"))
    write_halves(pool(per_input, nboot, seed), os.path.join(out, "pooled.tsv"))
    write_halves(pairs(rows_out, nboot, seed, unit_of), os.path.join(out, "paired.tsv"))
    write_dating(dating(version), os.path.join(out, "dating.tsv"))
    D.write_tsv(os.path.join(out, "agreement.tsv"), agreement(loaded))
    ex, faults = examples(rows_out)
    ex += one_table(table, D.read_tsv(D.derived("reference", "deposits.tsv")),
                    {r["content"]: r for r in D.read_tsv(D.derived("routes", "releases.tsv"))})
    D.write_tsv(os.path.join(out, "examples.tsv"), ex, list(dict.fromkeys(k for r in ex for k in r)) or None)
    D.write_tsv(os.path.join(out, "faults.tsv"), faults)
    return out


def sealed(route):
    """Whether the rows of `route` on held-out inputs lie in the sealed twins: it is IDTrack's or composed
    (`experiments/composed.py`, `routes.ROUTE_SOURCES`)."""
    return CO.sealed(RT.ROUTE_SOURCES, route)


def write_halves(rows, path):
    """The published file and its sealed twin of a table of dicts (`experiments/sealed_twin.py`): a row is sealed on a
    held-out input when its route, or either route of a pair (`a`, `b`), is IDTrack's or composed (`sealed`)."""
    import pandas as pd

    t = pd.DataFrame(rows)
    if not len(t):
        D.write_tsv(path, [])
        D.write_tsv(SV.twin_path(path), [])
        return t
    cols = ["route"] if "route" in t.columns else ["a", "b"]
    uses = t[cols].apply(lambda r: CO.sealed_any(RT.ROUTE_SOURCES, *r), axis=1).astype(bool)
    SV.write_pair(t, path, uses, lambda f, p: D.write_tsv(p, f.to_dict("records"), list(f.columns)), half="fold",
                  organism="organism")
    return t


def write_dating(rows, path):
    """`dating.tsv` (every input; a held-out input's IDTrack columns empty) and its sealed twin (the held-out inputs'
    rows whole)."""
    import pandas as pd

    t = pd.DataFrame(rows)
    if not len(t):
        D.write_tsv(path, [])
        D.write_tsv(SV.twin_path(path), [])
        return
    held = SV.held(t, "fold", "organism")
    cols = [c for c in t.columns if c.startswith("idtrack_")]
    published = t.copy().astype(object)
    published.loc[held, cols] = ""
    D.write_tsv(path, published.fillna("").to_dict("records"), list(t.columns))
    D.write_tsv(SV.twin_path(path), t[held].fillna("").to_dict("records"), list(t.columns))


def pool(per_input, nboot, seed):
    """Per class of input, organism, route and half (`fold.halves` over the inputs, by the unit that decides each
    one's half, `fold_unit`): the shares pooled over the half's inputs with a bootstrap over series; the judged units
    (`fold.judged_units` over the unit that decides each input's half: two lists of one series are one unit) and the
    units left out as seen."""
    pooled = []
    for (inp, org, r), entries in sorted(per_input.items()):
        for fold, part, left in FO.halves(entries, EXPERIMENT, lambda e: e["unit"], lambda e: e["fold"]):
            units = collections.defaultdict(collections.Counter)
            for e in part:
                units[e["series"]].update(e["counts"])
            if not units:
                continue
            pooled.append(dict(pooled_row(inp, org, fold, r, list(units.values()), nboot, seed),
                               judged_units=FO.judged_units(part, lambda e: e["unit"]), seen_left_out=left))
    return pooled


def pooled_row(inp, org, fold, r, us, nboot, seed):
    """One row of `pooled.tsv`: the shares of the units `us` (one counter per series) pooled."""
    tot = collections.Counter()
    for u in us:
        tot.update(u)
    share = (lambda s: (sum(u["right"] for u in s) / sum(u["n"] for u in s)) if sum(u["n"] for u in s) else None)
    ishare = (lambda s: (sum(u["iright"] for u in s) / sum(u["in"] for u in s)) if sum(u["in"] for u in s) else None)
    lo, hi = boot_ci(us, share, nboot, seed) if len(us) > 1 else wilson(tot["right"], tot["n"])
    ilo, ihi = boot_ci(us, ishare, nboot, seed) if len(us) > 1 else wilson(tot["iright"], tot["in"])
    return dict(input=inp, organism=org, fold=fold, route=r, units=len(us), n=tot["n"], right=tot["right"],
                wrong=tot["wrong"], harm=tot["harm"], right_share=round(tot["right"] / tot["n"], 6) if tot["n"] else "",
                lo=lo, hi=hi, interval="bootstrap_series" if len(us) > 1 else "wilson_rows",
                at_issue_n=tot["in"], at_issue_right=tot["iright"],
                at_issue_share=round(tot["iright"] / tot["in"], 6) if tot["in"] else "", at_issue_lo=ilo,
                at_issue_hi=ihi)


def pairs(rows_out, nboot, seed, unit_of):
    """IDTrack's routes against each other route on the same rows, per class of input, organism and half
    (`fold.halves` over the rows, by the unit that decides their input's half: `unit_of`, {content: `fold_unit`}):
    the difference of right shares with a bootstrap over series; the judged units (the distinct units of the fold of
    the rows' inputs, `fold.judged_units`) and the units left out as seen."""
    paired = []
    by_input = collections.defaultdict(list)
    for rec in rows_out:
        by_input[(rec["input"], rec["organism"])].append(rec)
    for (inp, org), whole in sorted(by_input.items()):
        for fold, recs, left in FO.halves(whole, EXPERIMENT, lambda x: unit_of[x["content"]], lambda x: x["fold"]):
            if not recs:
                continue
            for a in ("idtrack_selfdated", "idtrack_given", "idtrack_undated"):
                for b in ROUTES:
                    if a not in recs[0] or b not in recs[0]:
                        continue
                    for issue in (False, True):
                        row = paired_row(recs, a, b, issue, nboot, seed)
                        if row:
                            paired.append(dict(input=inp, organism=org, fold=fold, rows="at_issue" if issue else "all",
                                               **row, judged_units=FO.judged_units(
                                                   recs, lambda x: unit_of[x["content"]]),
                                               seen_left_out=left))
    return paired


def paired_row(recs, a, b, issue, nboot, seed):
    """The difference of the right shares of routes `a` and `b` on the rows `recs` (at issue only with `issue`)."""
    tally = collections.defaultdict(lambda: [0, 0, 0])  # series -> [rows, a right, b right]
    for x in recs:
        if issue and not x["at_issue"]:
            continue
        t = tally[x["series"]]
        t[0] += 1
        t[1] += x[a] == "right"
        t[2] += x[b] == "right"
    ul = list(tally.values())
    n = sum(u[0] for u in ul)
    if not n:
        return None
    da, db = sum(u[1] for u in ul), sum(u[2] for u in ul)
    diff = (lambda s: (sum(u[1] - u[2] for u in s) / sum(u[0] for u in s)) if sum(u[0] for u in s) else None)
    lo, hi = boot_ci(ul, diff, nboot, seed) if len(ul) > 1 else ("", "")
    sel = [x for x in recs if not issue or x["at_issue"]]
    return dict(a=a, b=b, n=n, a_right=da, b_right=db,
                a_only=sum(1 for x in sel if x[a] == "right" and x[b] != "right"),
                b_only=sum(1 for x in sel if x[b] == "right" and x[a] != "right"),
                diff=round((da - db) / n, 6), lo=lo, hi=hi, units=len(ul))


def _place(T, g):
    r = T.genes.get(g)
    return (r["seqname"], int(r["start"]), int(r["end"]), r["strand"]) if r and r["start"].isdigit() else None


def examples(rows_out):
    """Named examples by a rule fixed before looking, on the open half and the deposits read by order (row identity):
    per kind, the tokens held by the most series (then the most deposits, then the token): `restored` (exact_target not
    right, idtrack_selfdated right), `careful_too` (of those, table_hand right as well), `idtrack_only` (table_hand
    not right, idtrack_selfdated right), `careful_only` (table_hand right, idtrack_selfdated not), `harm` (idtrack_selfdated
    wrong or several). And every row IDTrack answers wrongly on the open half (`faults.tsv`) with what the tables say of
    it: whether the answered gene ever bore the token as its name (`answer_had_name`: a name another gene bore at
    another release), whether it overlaps the truth's gene (`place`: same sequence and strand and overlapping, the last
    release's coordinates of each; else `elsewhere`), and the names of both at the target release."""
    from idtrack_reproducibility.experiments.uc_lists.tables import Tables
    deposits = {d["content"]: d for d in D.read_tsv(D.derived("reference", "deposits.tsv"))}
    mine = [r for r in rows_out if r["fold"] == "open" and r["input"] == "deposit_order" and "idtrack_selfdated" in r]
    kinds = {
        "restored": lambda r: r["exact_target"] != "right" and r["idtrack_selfdated"] == "right",
        "careful_too": lambda r: (r["exact_target"] != "right" and r["idtrack_selfdated"] == "right"
                                  and r["table_hand"] == "right"),
        "idtrack_only": lambda r: r["table_hand"] != "right" and r["idtrack_selfdated"] == "right",
        "careful_only": lambda r: r["table_hand"] == "right" and r["idtrack_selfdated"] != "right",
        "harm": lambda r: r["idtrack_selfdated"] in ("wrong", "several"),
    }
    out = []
    for kind, f in kinds.items():
        by = collections.defaultdict(list)
        for r in mine:
            if f(r):
                by[(r["organism"], r["token"])].append(r)
        ranked = sorted(by.items(), key=lambda kv: (-len({x["series"] for x in kv[1]}), -len(kv[1]), kv[0]))
        for (org, tok), rs in ranked[:10]:
            r = rs[0]
            out.append(dict(kind=kind, organism=org, token=tok, series=len({x["series"] for x in rs}), rows=len(rs),
                            truth_target=r["truth_target"], exact_target=r["exact_target_answer"],
                            updater_target=r["updater_target_answer"],
                            table_hand=r["table_hand_answer"], idtrack_selfdated=r["idtrack_selfdated_answer"],
                            idtrack_undated=r.get("idtrack_undated_answer", ""), biotype=r["biotype"],
                            in_series=" ".join(sorted({x["series"] for x in rs}))))
    tables = {}
    faults = []
    for r in rows_out:
        if r["fold"] != "open" or r["input"] == "published":
            continue
        for route in ("idtrack_selfdated", "idtrack_given", "idtrack_undated"):
            if r.get(route) not in ("wrong", "several"):
                continue
            org = r["organism"]
            if org not in tables:
                tables[org] = Tables(org)
            T = tables[org]
            ans = r[route + "_answer"].split()
            had = any((a, r["token"]) in T.pair_mask for a in ans)
            tp = [_place(T, g) for g in r["truth_target"].split()]
            place = "elsewhere"
            for a in ans:
                ap = _place(T, a)
                if ap and any(t and t[0] == ap[0] and t[3] == ap[3] and t[1] <= ap[2] and ap[1] <= t[2] for t in tp):
                    place = "overlaps_truth"
            faults.append(dict(input=r["input"], content=r["content"], series=r["series"], members=r["members"],
                               organism=org, row=r["row"],
                               token=r["token"], route=route, outcome=r[route], answer=r[route + "_answer"],
                               truth_target=r["truth_target"], truth_class=r["truth_class"], biotype=r["biotype"],
                               answer_had_name=int(had), place=place,
                               answer_name_target=" ".join(T.name_of(a, TARGET) for a in ans),
                               truth_name_target=" ".join(T.name_of(g, TARGET) for g in r["truth_target"].split()),
                               exact_target=r["exact_target"], table_hand=r["table_hand"],
                               table_right=r.get("table_right", "")))
    return out, faults


ONE_TABLE = ("table_before", "table_right", "table_after")
"""The routes of the example of one table: the annotation of the release before the reference's band, of its release
(r*), and of the release after it."""


def one_table(table, deposits, releases):
    """The example of one table read by the annotation of three consecutive releases, by a rule fixed before looking:
    of the deposits of the open half read by order (row identity) whose reference's band is one release wide with a
    release on either side (`releases`, {content: row of `releases.tsv`}: `before` and `after`), so that the releases
    before, at and after it are consecutive, the one with the most rows, ties by its series accessions and then its
    content. Rows of kind `one_table`, one per route of `ONE_TABLE` that `table` (the rows of `table.tsv`) holds for
    it: the release the route reads, the rows judged (`n`), right, wrong and with no gene; `series` is the count of its
    series and `in_series` their accessions, as in the other kinds. None where no deposit qualifies."""
    ok = [d for d in deposits
          if d["input"] == "deposit" and d["mode"] == "order" and d["fold"] == "open" and len(d["band"].split()) == 1
          and releases.get(d["content"], {}).get("before") and releases.get(d["content"], {}).get("after")]
    if not ok:
        return []
    pick = min(ok, key=lambda d: (-int(d["rows"]), d["series"], d["content"]))
    rel = releases[pick["content"]]
    read = {"table_before": rel["before"], "table_right": rel["r_star"], "table_after": rel["after"]}
    by_route = {t["route"]: t for t in table if t["content"] == pick["content"]}
    return [dict(kind="one_table", organism=pick["organism"], fold=pick["fold"], content=pick["content"],
                 series=len(pick["series"].split()), in_series=pick["series"], rows=pick["rows"], route=r,
                 release=read[r], n=by_route[r]["n"], right=by_route[r]["right"], wrong=by_route[r]["wrong"],
                 none=by_route[r]["none"])
            for r in ONE_TABLE if r in by_route]


def dating(version):
    """Per input: the reference's band (the truth of its release), the release found by hand, whether the band holds
    it and how many releases it lies outside (`bands.distance`); IDTrack's own band (its oldest and newest release, its
    width and margin) and whether it meets the reference's band (`idtrack_band_holds`: the two bands share a release,
    `bands.meet`); `write_dating` keeps the held-out inputs' IDTrack columns in the sealed twin. No one release of
    IDTrack's band is compared."""
    rel = {r["content"]: r for r in D.read_tsv(D.derived("routes", "releases.tsv"))}
    deposits = {d["content"]: d for d in D.read_tsv(D.derived("reference", "deposits.tsv"))}
    vendor, published = unit_tables()
    idt = {}
    for organism in D.ORGANISMS:
        folder = D.answers(version, organism, "dating")
        for f in sorted(os.listdir(folder)) if os.path.isdir(folder) else []:
            for r in D.read_tsv(os.path.join(folder, f)):
                idt[r["content"]] = r
    out = []
    for c, r in rel.items():
        d = deposits[c]
        band = [int(x) for x in d["band"].split()]
        hand = int(r["hand"])
        row = dict(input=d["input"], content=c, series=d["series"],
                   members=members_cell(members(d, vendor, published)), organism=d["organism"], fold=d["fold"],
                   rows=d["rows"], band=d["band"], r_star=d["r_star"], hand=hand,
                   hand_in_band=int(B.holds(band, hand)) if band else "",
                   hand_off=B.distance(band, hand) if band else "")
        if c in idt:
            ib = [int(x) for x in idt[c]["band"].split()]
            row.update(idtrack_band_lo=B.oldest(ib) if ib else "", idtrack_band_hi=B.newest(ib) if ib else "",
                       idtrack_band_width=len(ib), idtrack_margin=idt[c]["margin"],
                       idtrack_band_holds=int(B.meet(ib, band)) if band else "")
        out.append(row)
    return out


def agreement(loaded):
    """Truth T1 (the reference's id) against T2 (the committee's record of the deposit's date), per input: rows where
    both give an id, and how many agree; both halves (no answer of IDTrack is used)."""
    out = []
    for d, truth, _ in loaded:
        both = [t for t in truth.values() if t["truth_id"] and t["t2_ensembl"]]
        agree = sum(1 for t in both if t["t2_agrees"] == "1")
        lo, hi = wilson(agree, len(both))
        named = sum(1 for t in truth.values() if t["truth_id"])
        out.append(dict(input=d["input"], content=d["content"], series=d["series"],
                        members=members_cell(d["units"]), organism=d["organism"], fold=d["fold"],
                        rows_with_t1=named, rows_with_both=len(both), agree=agree,
                        agree_share=round(agree / len(both), 6) if both else "", lo=lo, hi=hi,
                        t2_how=" ".join(f"{k}:{v}" for k, v in collections.Counter(t["t2_how"] for t in truth.values()).most_common())))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--label", required=True, help="IDTrack's version: the answers read and the outputs' folder")
    a = ap.parse_args(argv)
    print(build(a.label))


if __name__ == "__main__":
    main()
