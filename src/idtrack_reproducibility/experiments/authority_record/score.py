"""Every route's answers against the committees' truth, on the open half of the fold.

Usage: python -m idtrack_reproducibility.experiments.authority_record.score --organism <o> --answers <IDTrack answers>
       [--task retired|symbols] (writes `scores/<task>_<organism>.tsv.gz` and `results/score_<task>_<organism>.md`)

**One rule scores one answer** (the genes of the target a route gives a line, without versions) against a truth of one
gene: `right` (the answer is that gene alone), `tie_right` (the gene among several: a tie that holds it), `wrong`
(genes, not that one), `lost` (no gene). A line whose truth is no gene (the committee withdrew the record; NCBI
discontinued the gene) or a gene without an Ensembl id is a class of its own: `answered` or `unanswered`, never right
or wrong. **Harm** (the glossary's): a `wrong` answer where exact matching (`by_id` for an id, `exact_symbol` for a
symbol) was right or lost. **Inferred links through a name**: an answer of `idtrack_inferred` whose inferred link
passed through a name database (`NAME_DATABASE`) is counted apart (`name_bridge`) in the task `retired`, where the
committee's own names would otherwise judge a link built on them (the plan's rule that a truth never judges what it is
made of).

Rates: the share of lines right (and right or a tie that holds the truth) among the scored lines, weighted by the
lines' sampling weights, with a bootstrap over committee identifiers; routes compared paired, line by line (the
difference of two routes' right shares with the same bootstrap). Only lines of the open half are read: the scoring
refuses a line of the sealed half.
"""
import argparse
import collections
import os
import re
import sys

from idtrack_reproducibility.experiments.authority_record import stats as ST
from idtrack_reproducibility.experiments.authority_record import store as S
from idtrack_reproducibility.experiments.authority_record import symbols as SY
from idtrack_reproducibility.experiments.authority_record.lines import read_gz

NAME_DATABASE = re.compile(r"(Symbol|Gene Name|gene name|WikiGene|Clone-based|Clone_based|display)", re.I)
SCORED = ("right", "tie_right", "wrong", "lost")
ROUTES = {"retired": ["by_id", "release_aware", "record_tiers", "updater", "idtrack_recorded", "idtrack_inferred"],
          "symbols": ["exact_symbol", "updater", "release_aware", "idtrack_recorded", "idtrack_inferred"]}
EXACT = {"retired": "by_id", "symbols": "exact_symbol"}


def outcome(answer, truth):
    if not truth:
        return "answered" if answer else "unanswered"
    if not answer:
        return "lost"
    if truth in answer:
        return "right" if len(answer) == 1 else "tie_right"
    return "wrong"


def load(task, org, answers):
    lines = {r["qid"]: r for r in read_gz(os.path.join(S.exp_dir(), "lines", f"{task}_{org}.tsv.gz"))}
    for r in lines.values():
        if r["fold"] != "open":
            raise SystemExit(f"{r['qid']}: a line of the sealed half; the scoring reads the open half only")
    ans = collections.defaultdict(dict)
    for r in read_gz(os.path.join(S.exp_dir(), "routes", f"{task}_{org}.tsv.gz")):
        ans[r["qid"]][r["route"]] = dict(targets=set(filter(None, r["targets"].split(","))), name_bridge=False)
    version = ""
    if answers:
        for r in read_gz(answers):
            version = r["idtrack_version"]
            nb = bool(r["bridge_databases"]) and any(NAME_DATABASE.search(x) for x in r["bridge_databases"].split(";"))
            ans[r["qid"]][r["route"]] = dict(targets=set(filter(None, r["targets"].split(","))), name_bridge=nb,
                                             status=r["status"], bridges=r["bridges"], bridge_databases=r["bridge_databases"])
    return lines, ans, version


def score(task, lines, ans, truth_key="truth"):
    rows = []
    ex = EXACT[task]
    for qid, ln in lines.items():
        t = ln[truth_key]
        base = outcome(ans[qid].get(ex, {}).get("targets", set()), t)
        for route in ROUTES[task]:
            a = ans[qid].get(route)
            if a is None:
                continue
            o = outcome(a["targets"], t)
            rows.append(dict(qid=qid, route=route, outcome=o, harm=int(o == "wrong" and base in ("right", "lost")),
                             name_bridge=int(a.get("name_bridge", False)), targets=",".join(sorted(a["targets"])),
                             truth=t, truth_cls=ln[f"{truth_key}_cls"] if f"{truth_key}_cls" in ln else ln["truth_cls"],
                             unit=ln["unit"], weight=float(ln["weight"] or 1), stratum=ln["stratum"],
                             year=ln["date"][:4], fold=ln["fold"]))
    return rows


def summary(rows, title, out, group=None, exclude_name_bridge=False):
    by = collections.defaultdict(list)
    for r in rows:
        if r["outcome"] in SCORED:
            if exclude_name_bridge and r["name_bridge"]:
                continue
            by[(group(r) if group else "all", r["route"])].append(r)
    groups = sorted({g for g, _ in by})
    head = ["group", "route", "lines", "right", "right or tie", "wrong (harm)", "lost", "right: 95 % interval"]
    body = []
    for g in groups:
        for route in sorted({rt for gg, rt in by if gg == g}, key=lambda x: list(ROUTES["retired"] + ROUTES["symbols"]).index(x)):
            rs = by[(g, route)]
            w = sum(r["weight"] for r in rs)
            c = collections.Counter()
            for r in rs:
                c[r["outcome"]] += r["weight"]
                c["harm"] += r["weight"] * r["harm"]
            est = ST.cluster_boot(rs, lambda r: r["unit"], lambda r: float(r["outcome"] == "right"), weight=lambda r: r["weight"], B=500)
            body.append([g, route, f"{len(rs):,}", f"{100 * c['right'] / w:.1f} %", f"{100 * (c['right'] + c['tie_right']) / w:.1f} %",
                         f"{100 * c['wrong'] / w:.1f} % ({100 * c['harm'] / w:.1f} %)", f"{100 * c['lost'] / w:.1f} %",
                         f"{100 * est[1]:.1f} to {100 * est[2]:.1f} %" if est and est[1] is not None else ""])
    out.append(f"### {title}\n")
    out.append("| " + " | ".join(head) + " |")
    out.append("| " + " | ".join("---" for _ in head) + " |")
    out.extend("| " + " | ".join(b) + " |" for b in body)
    out.append("")


def paired(rows, a, b, out, title, exclude_name_bridge=False):
    """The paired difference of the right shares of routes a and b on the lines both scored."""
    x = collections.defaultdict(dict)
    for r in rows:
        if r["outcome"] in SCORED:
            x[r["qid"]][r["route"]] = r
    both = [(v[a], v[b]) for v in x.values() if a in v and b in v and not (exclude_name_bridge and (v[a]["name_bridge"] or v[b]["name_bridge"]))]
    if not both:
        return
    rows2 = [dict(unit=ra["unit"], w=ra["weight"], d=float(ra["outcome"] == "right") - float(rb["outcome"] == "right"))
             for ra, rb in both]
    est = ST.cluster_boot(rows2, lambda r: r["unit"], lambda r: r["d"], weight=lambda r: r["w"], B=500)
    gain = sum(1 for ra, rb in both if ra["outcome"] == "right" and rb["outcome"] != "right")
    loss = sum(1 for ra, rb in both if rb["outcome"] == "right" and ra["outcome"] != "right")
    out.append(f"{title}: `{a}` minus `{b}` on {len(both):,} paired lines: {100 * est[0]:+.2f} points (95 % interval "
               f"{100 * est[1]:+.2f} to {100 * est[2]:+.2f}); right only by `{a}` {gain:,} lines, only by `{b}` {loss:,}.\n")


def classes(rows, out, title):
    c = collections.Counter((r["truth_cls"], r["route"], r["outcome"]) for r in rows if r["outcome"] in ("answered", "unanswered"))
    if not c:
        return
    out.append(f"### {title}: lines whose truth is no gene (not scored)\n")
    out.append("| truth class | route | answered | unanswered |")
    out.append("| --- | --- | --- | --- |")
    for cls, route in sorted({(k[0], k[1]) for k in c}):
        out.append(f"| {cls} | {route} | {c[(cls, route, 'answered')]:,} | {c[(cls, route, 'unanswered')]:,} |")
    out.append("")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--task", required=True, choices=sorted(ROUTES))
    ap.add_argument("--answers", default="")
    a = ap.parse_args(argv)
    lines, ans, version = load(a.task, a.organism, a.answers)
    out = [f"# Scores of the task `{a.task}` ({a.organism}; IDTrack {version or 'not asked'}; open half of the fold)\n"]
    allrows = []
    readings = [("truth", "primary truth")] if a.task == "symbols" else [("d_truth", "reading d (the committee's dated files)"),
                                                                          ("a_truth", "reading a (Ensembl's display attachment)")]
    for key, name in readings:
        ck = "truth_cls" if key == "truth" else key.replace("truth", "cls")
        sub = {q: dict(ln, truth=ln[key], truth_cls=ln[ck]) for q, ln in lines.items() if ln[ck] != "no_reading"}
        rows = score(a.task, sub, ans)
        for r in rows:
            r["reading"] = key
        allrows += rows
        summary(rows, f"{name}: all scored lines", out)
        if a.task == "retired":
            summary(rows, f"{name}: by Ensembl's record (gene, transcript or translation, none)", out, group=lambda r: r["stratum"])
            summary(rows, f"{name}: inferred links through a name set apart", out, exclude_name_bridge=True)
            nb = sum(1 for r in rows if r["route"] == "idtrack_inferred" and r["name_bridge"] and r["outcome"] in SCORED)
            out.append(f"Answers of `idtrack_inferred` through a name, not judged by the committee: {nb:,}.\n")
            paired(rows, "idtrack_inferred", "record_tiers", out, name, exclude_name_bridge=True)
            paired(rows, "idtrack_inferred", "release_aware", out, name, exclude_name_bridge=True)
            paired(rows, "idtrack_recorded", "release_aware", out, name)
        else:
            summary(rows, f"{name}: by stratum", out, group=lambda r: r["stratum"])
            summary(rows, f"{name}: changed symbols by year of the date", out,
                    group=lambda r: r["year"] if r["stratum"] == "changed" else "unchanged (all years)")
            paired(rows, "idtrack_inferred", "release_aware", out, name)
            paired(rows, "idtrack_inferred", "updater", out, name)
            paired(rows, "idtrack_inferred", "exact_symbol", out, name)
        classes(rows, out, name)
    cols = ["qid", "reading", "route", "outcome", "harm", "name_bridge", "targets", "truth", "truth_cls", "unit", "weight",
            "stratum", "year", "fold"]
    SY.write_tsv(os.path.join(S.exp_dir(), "scores", f"{a.task}_{a.organism}.tsv.gz"), cols, allrows)
    os.makedirs(S.results_dir(), exist_ok=True)
    p = os.path.join(S.results_dir(), f"score_{a.task}_{a.organism}.md")
    with open(p, "w") as fh:
        fh.write("\n".join(out) + "\n")
    print(p, file=sys.stderr)


if __name__ == "__main__":
    main()
