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
route: counts, shares with Wilson 95 % intervals, on all rows and on the rows at issue), `pooled.tsv` (per class of
input, organism, fold and route: shares pooled over inputs with a bootstrap over series), `paired.tsv` (IDTrack's
routes against each other route on the same rows: the difference of right shares with its bootstrap interval),
`dating.tsv`, `agreement.tsv` (truth T1 against the committees' dated record T2), `examples.tsv`, `faults.tsv`.
IDTrack's routes are read only for the open half.
"""
import argparse
import collections
import math
import os
import random

from idtrack_reproducibility.experiments import bands as B
from idtrack_reproducibility.experiments.uc_lists import design as D
from idtrack_reproducibility.target import TARGET

ROUTES = ["exact_target", "committee", "updater_target", "two_line", "table_right", "table_right_join",
          "table_right_tiers",
          "table_before",
          "table_after", "table_hand"]
IDT = ["idtrack_undated", "idtrack_selfdated", "idtrack_given", "idtrack_undated_recorded",
       "idtrack_selfdated_recorded", "idtrack_given_recorded"]
SCORED = ("alive", "gene_record", "subgene_record")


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


def load(version):
    deposits = D.read_tsv(D.derived("reference", "deposits.tsv"))
    out = []
    for d in deposits:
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
        ipath = D.derived("answers", f"idtrack_{version}", f"{c}.tsv.gz")
        if d["fold"] == "open" and os.path.exists(ipath):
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
    per_unit = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
    for d, truth, ans in loaded:
        routes = ROUTES + (IDT if d["fold"] == "open" else [])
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
            rec = dict(input=d["input"], content=d["content"], series=d["series"], organism=d["organism"],
                       fold=d["fold"], row=row, token=t["token"], truth_class=t["truth_class"],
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
        for r in routes:
            c, i = counts[r], issue[r]
            lo, hi = wilson(c["right"], c["n"])
            ilo, ihi = wilson(i["right"], i["n"])
            table.append(dict(input=d["input"], content=d["content"], series=d["series"], organism=d["organism"],
                              fold=d["fold"], route=r, n=c["n"], right=c["right"], wrong=c["wrong"],
                              several=c["several"] + c["several_with_truth"], several_with_truth=c["several_with_truth"],
                              none=c["none"], unjudged=c["unjudged"], harm=c["harm"],
                              right_share=round(c["right"] / c["n"], 6) if c["n"] else "", right_lo=lo, right_hi=hi,
                              at_issue_n=i["n"], at_issue_right=i["right"], at_issue_wrong=i["wrong"],
                              at_issue_share=round(i["right"] / i["n"], 6) if i["n"] else "", at_issue_lo=ilo,
                              at_issue_hi=ihi,
                              undecided=sum(v for k, v in c.items() if k.startswith("undecided_")),
                              repeated_in_list=c["undecided_repeated_in_list"], record_none=c["undecided_none"],
                              record_none_answered=c["record_none_answered"]))
            per_unit[(d["input"], d["organism"], d["fold"], r)][unit].update(
                {"n": c["n"], "right": c["right"], "wrong": c["wrong"], "harm": c["harm"], "in": i["n"],
                 "iright": i["right"]})
    D.write_tsv(os.path.join(out, "rows.tsv.gz"), rows_out,
                list(dict.fromkeys(k for r in rows_out for k in r)) if rows_out else None)
    D.write_tsv(os.path.join(out, "table.tsv"), table)
    # pooled over inputs of a class, with a bootstrap over series
    pooled = []
    for (inp, org, fold, r), units in sorted(per_unit.items()):
        us = list(units.values())
        tot = collections.Counter()
        for u in us:
            tot.update(u)
        share = (lambda s: (sum(u["right"] for u in s) / sum(u["n"] for u in s)) if sum(u["n"] for u in s) else None)
        ishare = (lambda s: (sum(u["iright"] for u in s) / sum(u["in"] for u in s)) if sum(u["in"] for u in s) else None)
        lo, hi = boot_ci(us, share, nboot, seed) if len(us) > 1 else wilson(tot["right"], tot["n"])
        ilo, ihi = boot_ci(us, ishare, nboot, seed) if len(us) > 1 else wilson(tot["iright"], tot["in"])
        pooled.append(dict(input=inp, organism=org, fold=fold, route=r, units=len(us), n=tot["n"], right=tot["right"],
                           wrong=tot["wrong"], harm=tot["harm"], right_share=round(tot["right"] / tot["n"], 6) if tot["n"] else "",
                           lo=lo, hi=hi, interval="bootstrap_series" if len(us) > 1 else "wilson_rows",
                           at_issue_n=tot["in"], at_issue_right=tot["iright"],
                           at_issue_share=round(tot["iright"] / tot["in"], 6) if tot["in"] else "", at_issue_lo=ilo,
                           at_issue_hi=ihi))
    D.write_tsv(os.path.join(out, "pooled.tsv"), pooled)
    # paired: IDTrack's routes against each other route, same rows, open half
    paired = []
    by_input = collections.defaultdict(list)
    for rec in rows_out:
        if rec["fold"] == "open":
            by_input[(rec["input"], rec["organism"])].append(rec)
    for (inp, org), recs in sorted(by_input.items()):
        for a in ("idtrack_selfdated", "idtrack_given", "idtrack_undated"):
            for b in ROUTES:
                if a not in recs[0] or b not in recs[0]:
                    continue
                for issue in (False, True):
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
                        continue
                    da, db = sum(u[1] for u in ul), sum(u[2] for u in ul)
                    diff = (lambda s: (sum(u[1] - u[2] for u in s) / sum(u[0] for u in s)) if sum(u[0] for u in s) else None)
                    lo, hi = boot_ci(ul, diff, nboot, seed) if len(ul) > 1 else ("", "")
                    paired.append(dict(input=inp, organism=org, rows="at_issue" if issue else "all", a=a, b=b,
                                       n=n, a_right=da, b_right=db,
                                       a_only=sum(1 for x in recs if (not issue or x["at_issue"]) and x[a] == "right" and x[b] != "right"),
                                       b_only=sum(1 for x in recs if (not issue or x["at_issue"]) and x[b] == "right" and x[a] != "right"),
                                       diff=round((da - db) / n, 6), lo=lo, hi=hi, units=len(ul)))
    D.write_tsv(os.path.join(out, "paired.tsv"), paired)
    D.write_tsv(os.path.join(out, "dating.tsv"), dating(version))
    D.write_tsv(os.path.join(out, "agreement.tsv"), agreement(loaded))
    ex, faults = examples(rows_out)
    D.write_tsv(os.path.join(out, "examples.tsv"), ex)
    D.write_tsv(os.path.join(out, "faults.tsv"), faults)
    return out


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
            faults.append(dict(input=r["input"], content=r["content"], series=r["series"], organism=org, row=r["row"],
                               token=r["token"], route=route, outcome=r[route], answer=r[route + "_answer"],
                               truth_target=r["truth_target"], truth_class=r["truth_class"], biotype=r["biotype"],
                               answer_had_name=int(had), place=place,
                               answer_name_target=" ".join(T.name_of(a, TARGET) for a in ans),
                               truth_name_target=" ".join(T.name_of(g, TARGET) for g in r["truth_target"].split()),
                               exact_target=r["exact_target"], table_hand=r["table_hand"],
                               table_right=r.get("table_right", "")))
    return out, faults


def dating(version):
    """Per input: the reference's band (the truth of its release), the release found by hand, whether the band holds
    it and how many releases it lies outside (`bands.distance`); on the open half IDTrack's own band (its oldest and
    newest release, its width and margin) and whether it meets the reference's band (`idtrack_band_holds`: the two
    bands share a release, `bands.meet`). No one release of IDTrack's band is compared."""
    rel = {r["content"]: r for r in D.read_tsv(D.derived("routes", "releases.tsv"))}
    deposits = {d["content"]: d for d in D.read_tsv(D.derived("reference", "deposits.tsv"))}
    idt = {}
    folder = D.derived("answers", f"idtrack_{version}", "dating")
    for f in sorted(os.listdir(folder)) if os.path.isdir(folder) else []:
        for r in D.read_tsv(os.path.join(folder, f)):
            idt[r["content"]] = r
    out = []
    for c, r in rel.items():
        d = deposits[c]
        band = [int(x) for x in d["band"].split()]
        hand = int(r["hand"])
        row = dict(input=d["input"], content=c, series=d["series"], organism=d["organism"], fold=d["fold"],
                   rows=d["rows"], band=d["band"], r_star=d["r_star"], hand=hand,
                   hand_in_band=int(B.holds(band, hand)) if band else "",
                   hand_off=B.distance(band, hand) if band else "")
        if d["fold"] == "open" and c in idt:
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
        out.append(dict(input=d["input"], content=d["content"], series=d["series"], organism=d["organism"],
                        fold=d["fold"], rows_with_t1=named, rows_with_both=len(both), agree=agree,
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
