"""Every route's answers against the committees' truth, on the open half of the fold, the sealed half and both.

Usage: python -m idtrack_reproducibility.experiments.authority_record.score --organism <o> --answers <IDTrack answers>
       [--task retired|symbols] (writes `scores/<task>_<organism>.tsv.gz`, `results/score_<task>_<organism>.md` and
       `results/summary_<task>_<organism>.tsv`, each beside its sealed twin `<name>_sealed.<ext>`)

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
lines' sampling weights, with a bootstrap over committee identifiers (`right_lo`, `right_hi`; the share wrong's by the
same resampling, `wrong_lo`, `wrong_hi`); routes compared paired, line by line (the difference of two routes' right
shares with the same bootstrap).

**The symbols the committee knows** (task `symbols`): a changed symbol (stratum `changed`) whose committee's current
file, read as the route `updater` reads it, gives a gene (`updater_answers`) is one the committee knows; the table
`committee_knows` gives every route's rates on those lines (group `all`, and per era of the dated file that gives the
symbol, the line's `date_source`: `hgnc_archive`, `ncbi_bioc`), and `committee_knows_paired` IDTrack's inferred links
less the updater on them, paired. **The names only one database used**: a changed symbol of NCBI's era (`ncbi_bioc`)
that the committee's current file does not read (`updater_answers` 0); the table `one_database` gives every route's
rates on those lines.

**Refusals.** A line is asked of IDTrack as the dated file writes it; where the package refuses the identifier as an
input error (`answers.py` keeps the error's type, `<type>: <message>`), its answer is no gene and the line is scored as
every route's is (`lost`): the symbol is one the dated file gave a gene, and IDTrack gave none. The page counts the
refusals of each half by the error's type.

**The halves**: every summary is made for the open half, the sealed half and both (`fold.halves` over the lines'
committee identifiers, the fold's unit: the sealed half leaves out the identifiers on the fold's list of what was
seen), each cell with its judged identifiers (`judged_units`) and the identifiers it left out (`left_out_seen`). The
summary table (`summary_<task>_<organism>.tsv`, column `half`) holds the sealed routes (IDTrack's, and the composed
updater of the task `retired`: `ROUTE_SOURCES`, `sealed`) on the open half and every other route on every half; its
sealed twin holds the sealed routes, and every row compared with one, on the halves held out (`fold.held_out`). The
page (`score_<task>_<organism>.md`) states the open half, every route side by side; its sealed twin states the sealed
half and both. The per-line scores hold the sealed routes' lines of the open half; their twin, those held out.
"""
import argparse
import collections
import os
import re
import sys

from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.authority_record import stats as ST
from idtrack_reproducibility.experiments.authority_record import store as S
from idtrack_reproducibility.experiments.authority_record import symbols as SY
from idtrack_reproducibility.experiments.authority_record.lines import read_gz

NAME_DATABASE = re.compile(r"(Symbol|Gene Name|gene name|WikiGene|Clone-based|Clone_based|display)", re.I)
SCORED = ("right", "tie_right", "wrong", "lost")
ROUTES = {"retired": ["by_id", "release_aware", "record_tiers", "updater", "idtrack_recorded", "idtrack_inferred"],
          "symbols": ["exact_symbol", "updater", "release_aware", "idtrack_recorded", "idtrack_inferred"]}
EXACT = {"retired": "by_id", "symbols": "exact_symbol"}
# The sources each route of each task reads (`experiments/composed.py`; IDTrack's routes are IDTrack's by name). In the
# task `retired` the updater reads the retired id's name from Ensembl's display attachment, else from the committee's
# dated files, and then the committee's current file: more than one source, composed. Every other route reads one.
ROUTE_SOURCES = {"retired": {"by_id": ("ensembl",), "release_aware": ("ensembl",), "record_tiers": ("ensembl",),
                             "updater": ("ensembl", "committee")},
                 "symbols": {"exact_symbol": ("ensembl",), "updater": ("committee",), "release_aware": ("ensembl",)}}
EXPERIMENT = "authority_record"  # the fold's list of what was seen (`fold.seen`) is read for this experiment's units
SUMMARY_COLUMNS = ["reading", "table", "group", "route", "against", "half", "lines", "judged_units", "left_out_seen",
                   "right", "right_or_tie", "wrong", "harm", "lost", "right_lo", "right_hi", "wrong_lo", "wrong_hi",
                   "difference",
                   "difference_lo", "difference_hi", "right_only_route", "right_only_against", "answered",
                   "unanswered", "truth_cls"]


def halves(rows, unit=lambda r: r["unit"], half=lambda r: r["fold"]):
    """{half: (its rows, units left out)} (`fold.halves` over the committee identifiers)."""
    return {h: (rs, n) for h, rs, n in FO.halves(rows, EXPERIMENT, unit, half)}


def sealed(task, *routes):
    """Whether a row that names `routes` (a route, and the route it is compared with) rests on a sealed route of
    `task` (`composed.sealed_any`: IDTrack's routes and the composed ones)."""
    return CO.sealed_any(ROUTE_SOURCES[task], *routes)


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
    ans = collections.defaultdict(dict)
    for r in read_gz(os.path.join(S.exp_dir(), "routes", f"{task}_{org}.tsv.gz")):
        ans[r["qid"]][r["route"]] = dict(targets=set(filter(None, r["targets"].split(","))), name_bridge=False)
    version = ""
    if answers:
        for r in read_gz(answers):
            version = r["idtrack_version"]
            nb = bool(r["bridge_databases"]) and any(NAME_DATABASE.search(x) for x in r["bridge_databases"].split(";"))
            ans[r["qid"]][r["route"]] = dict(targets=set(filter(None, r["targets"].split(","))), name_bridge=nb,
                                             status=r["status"], bridges=r["bridges"],
                                             bridge_databases=r["bridge_databases"], error=r.get("error", ""))
    return lines, ans, version


def refusal(answer):
    """The type of the input error by which the package refused a line (`answers.py`'s `error`, `<type>: <message>`),
    else empty."""
    if answer.get("status") != "error":
        return ""
    return (answer.get("error") or "").split(":", 1)[0].strip() or "error"


def committee_knows(r):
    """Whether a scored row is of a changed symbol that the committee's current file reads (module docstring)."""
    return r["stratum"] == "changed" and bool(r["updater_answers"])


def one_database(r):
    """Whether a scored row is of a changed symbol of NCBI's era that the committee's current file does not read."""
    return r["stratum"] == "changed" and r["date_source"] == "ncbi_bioc" and not r["updater_answers"]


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
                             year=ln["date"][:4], fold=ln["fold"], date_source=ln["date_source"],
                             updater_answers=int(bool(ans[qid].get("updater", {}).get("targets"))),
                             refused=refusal(a)))
    return rows


def summary(rows, title, out, half, table, group=None, exclude_name_bridge=False):
    """The rates of every route per group on one half (each cell split by `halves`); appends the page's table to
    `out` and returns the rows of the summary table."""
    by = collections.defaultdict(list)
    for r in rows:
        if r["outcome"] in SCORED:
            if exclude_name_bridge and r["name_bridge"]:
                continue
            by[(group(r) if group else "all", r["route"])].append(r)
    groups = sorted({g for g, _ in by})
    head = ["group", "route", "lines", "identifiers", "left out as seen", "right", "right or tie", "wrong (harm)",
            "lost", "right: 95 % interval"]
    body, table_rows = [], []
    order = list(ROUTES["retired"] + ROUTES["symbols"])
    for g in groups:
        for route in sorted({rt for gg, rt in by if gg == g}, key=order.index):
            rs, left = halves(by[(g, route)])[half]
            if not rs:
                continue
            w = sum(r["weight"] for r in rs)
            c = collections.Counter()
            for r in rs:
                c[r["outcome"]] += r["weight"]
                c["harm"] += r["weight"] * r["harm"]
            est = ST.cluster_boot(rs, lambda r: r["unit"], lambda r: float(r["outcome"] == "right"), weight=lambda r: r["weight"], B=500)
            bad = ST.cluster_boot(rs, lambda r: r["unit"], lambda r: float(r["outcome"] == "wrong"),
                                  weight=lambda r: r["weight"], B=500)
            units = FO.judged_units(rs, lambda r: r["unit"])
            body.append([g, route, f"{len(rs):,}", f"{units:,}", f"{left:,}", f"{100 * c['right'] / w:.1f} %",
                         f"{100 * (c['right'] + c['tie_right']) / w:.1f} %",
                         f"{100 * c['wrong'] / w:.1f} % ({100 * c['harm'] / w:.1f} %)", f"{100 * c['lost'] / w:.1f} %",
                         f"{100 * est[1]:.1f} to {100 * est[2]:.1f} %" if est and est[1] is not None else ""])
            table_rows.append(dict(table=table, group=g, route=route, half=half, lines=len(rs), judged_units=units,
                                   left_out_seen=left, right=round(c["right"] / w, 6),
                                   right_or_tie=round((c["right"] + c["tie_right"]) / w, 6),
                                   wrong=round(c["wrong"] / w, 6), harm=round(c["harm"] / w, 6),
                                   lost=round(c["lost"] / w, 6),
                                   right_lo=round(est[1], 6) if est and est[1] is not None else "",
                                   right_hi=round(est[2], 6) if est and est[2] is not None else "",
                                   wrong_lo=round(bad[1], 6) if bad and bad[1] is not None else "",
                                   wrong_hi=round(bad[2], 6) if bad and bad[2] is not None else ""))
    out.append(f"### {title}\n")
    out.append("| " + " | ".join(head) + " |")
    out.append("| " + " | ".join("---" for _ in head) + " |")
    out.extend("| " + " | ".join(b) + " |" for b in body)
    out.append("")
    return table_rows


def paired(rows, a, b, out, title, half, exclude_name_bridge=False, table=None):
    """The paired difference of the right shares of routes a and b on the lines both scored, on one half; appends
    the page's line to `out` and returns the row of the summary table (`table`: its name, else `paired`)."""
    x = collections.defaultdict(dict)
    for r in rows:
        if r["outcome"] in SCORED:
            x[r["qid"]][r["route"]] = r
    pairs = [(v[a], v[b]) for v in x.values() if a in v and b in v and not (exclude_name_bridge and (v[a]["name_bridge"] or v[b]["name_bridge"]))]
    both, left = halves(pairs, lambda p: p[0]["unit"], lambda p: p[0]["fold"])[half]
    if not both:
        return []
    rows2 = [dict(unit=ra["unit"], w=ra["weight"], d=float(ra["outcome"] == "right") - float(rb["outcome"] == "right"))
             for ra, rb in both]
    est = ST.cluster_boot(rows2, lambda r: r["unit"], lambda r: r["d"], weight=lambda r: r["w"], B=500)
    gain = sum(1 for ra, rb in both if ra["outcome"] == "right" and rb["outcome"] != "right")
    loss = sum(1 for ra, rb in both if rb["outcome"] == "right" and ra["outcome"] != "right")
    units = FO.judged_units(rows2, lambda r: r["unit"])
    out.append(f"{title}: `{a}` minus `{b}` on {len(both):,} paired lines ({units:,} identifiers, {left:,} left out as "
               f"seen): {100 * est[0]:+.2f} points (95 % interval "
               f"{100 * est[1]:+.2f} to {100 * est[2]:+.2f}); right only by `{a}` {gain:,} lines, only by `{b}` {loss:,}.\n")
    name = table or "paired" + ("_without_name_bridges" if exclude_name_bridge else "")
    return [dict(table=name, group="all", route=a,
                 against=b, half=half, lines=len(both), judged_units=units, left_out_seen=left,
                 difference=round(est[0], 6), difference_lo=round(est[1], 6), difference_hi=round(est[2], 6),
                 right_only_route=gain, right_only_against=loss)]


def classes(rows, out, title, half):
    rows, left = halves(rows)[half]
    c = collections.Counter((r["truth_cls"], r["route"], r["outcome"]) for r in rows if r["outcome"] in ("answered", "unanswered"))
    if not c:
        return []
    out.append(f"### {title}: lines whose truth is no gene (not scored)\n")
    out.append("| truth class | route | answered | unanswered |")
    out.append("| --- | --- | --- | --- |")
    table_rows = []
    for cls, route in sorted({(k[0], k[1]) for k in c}):
        out.append(f"| {cls} | {route} | {c[(cls, route, 'answered')]:,} | {c[(cls, route, 'unanswered')]:,} |")
        table_rows.append(dict(table="no_gene", group=cls, truth_cls=cls, route=route, half=half,
                               answered=c[(cls, route, "answered")], unanswered=c[(cls, route, "unanswered")],
                               left_out_seen=left))
    out.append("")
    return table_rows


def report(task, rows, name, out, half):
    """The page's sections and the summary table's rows of one reading on one half."""
    t = []
    t += summary(rows, f"{name}: all scored lines", out, half, "all")
    if task == "retired":
        t += summary(rows, f"{name}: by Ensembl's record (gene, transcript or translation, none)", out, half,
                     "record", group=lambda r: r["stratum"])
        t += summary(rows, f"{name}: inferred links through a name set apart", out, half, "without_name_bridges",
                     exclude_name_bridge=True)
        sel, _ = halves(rows)[half]
        nb = sum(1 for r in sel if r["route"] == "idtrack_inferred" and r["name_bridge"] and r["outcome"] in SCORED)
        out.append(f"Answers of `idtrack_inferred` through a name, not judged by the committee: {nb:,}.\n")
        t += paired(rows, "idtrack_inferred", "record_tiers", out, name, half, exclude_name_bridge=True)
        t += paired(rows, "idtrack_inferred", "release_aware", out, name, half, exclude_name_bridge=True)
        t += paired(rows, "idtrack_recorded", "release_aware", out, name, half)
    else:
        t += summary(rows, f"{name}: by stratum", out, half, "stratum", group=lambda r: r["stratum"])
        t += summary(rows, f"{name}: changed symbols by year of the date", out, half, "year",
                     group=lambda r: r["year"] if r["stratum"] == "changed" else "unchanged (all years)")
        t += paired(rows, "idtrack_inferred", "release_aware", out, name, half)
        t += paired(rows, "idtrack_inferred", "updater", out, name, half)
        t += paired(rows, "idtrack_inferred", "exact_symbol", out, name, half)
        knows = [r for r in rows if committee_knows(r)]
        t += summary(knows, f"{name}: changed symbols the committee's current file reads", out, half,
                     "committee_knows")
        t += summary(knows, f"{name}: the same by the era of the dated file", out, half, "committee_knows",
                     group=lambda r: r["date_source"])
        t += paired(knows, "idtrack_inferred", "updater", out, f"{name}, symbols the committee knows", half,
                    table="committee_knows_paired")
        t += summary([r for r in rows if one_database(r)], f"{name}: changed symbols of NCBI's era the committee's "
                     "current file does not read", out, half, "one_database")
    t += classes(rows, out, name, half)
    refused(rows, out, name, half)
    return t


def refused(rows, out, title, half):
    """The page's count of IDTrack's lines the package refused as an input error, by the error's type, on one half."""
    sel, _ = halves(rows)[half]
    c = collections.Counter((r["route"], r["refused"]) for r in sel if r["refused"])
    for (route, kind), n in sorted(c.items()):
        out.append(f"{title}: `{route}` refused {n:,} lines as an input error (`{kind}`), each scored `lost`.\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--task", required=True, choices=sorted(ROUTES))
    ap.add_argument("--answers", default="")
    a = ap.parse_args(argv)
    lines, ans, version = load(a.task, a.organism, a.answers)
    held = {h: FO.held_out(h, a.organism) for h in FO.HALVES}
    pages = {k: [f"# Scores of the task `{a.task}` ({a.organism}; IDTrack {version or 'not asked'}; {what})\n"]
             for k, what in ((False, "open half of the fold"), (True, "sealed half of the fold and both halves"))}
    allrows, table = [], []
    readings = [("truth", "primary truth")] if a.task == "symbols" else [("d_truth", "reading d (the committee's dated files)"),
                                                                          ("a_truth", "reading a (Ensembl's display attachment)")]
    for half in FO.HALVES:
        pages[held[half]].append(f"## The {half} half" if half != "both" else "## Both halves")
        pages[held[half]].append("")
    for key, name in readings:
        ck = "truth_cls" if key == "truth" else key.replace("truth", "cls")
        sub = {q: dict(ln, truth=ln[key], truth_cls=ln[ck]) for q, ln in lines.items() if ln[ck] != "no_reading"}
        rows = score(a.task, sub, ans)
        for r in rows:
            r["reading"] = key
        allrows += rows
        for half in FO.HALVES:
            part = []
            table += [dict(t, reading=key) for t in report(a.task, rows, f"{name} ({half})", part, half)]
            pages[held[half]] += part
    cols = ["qid", "reading", "route", "outcome", "harm", "name_bridge", "targets", "truth", "truth_cls", "unit", "weight",
            "stratum", "year", "fold", "date_source", "updater_answers", "refused"]
    # the lines and rows of a sealed route (IDTrack's, or composed) on the halves held out lie in the sealed twins;
    # every other route's on every half not
    late = [r for r in allrows if sealed(a.task, r["route"]) and held[r["fold"]]]
    SY.write_tsv(os.path.join(S.exp_dir(), "scores", f"{a.task}_{a.organism}.tsv.gz"), cols,
                 [r for r in allrows if not (sealed(a.task, r["route"]) and held[r["fold"]])])
    SY.write_tsv(os.path.join(S.exp_dir(), "scores", f"{a.task}_{a.organism}_sealed.tsv.gz"), cols, late)
    os.makedirs(S.results_dir(), exist_ok=True)
    shut = [sealed(a.task, r["route"], r.get("against")) and held[r["half"]] for r in table]
    twin = [r for r, s in zip(table, shut) if s]
    SY.write_tsv(os.path.join(S.results_dir(), f"summary_{a.task}_{a.organism}.tsv"), SUMMARY_COLUMNS,
                 [r for r, s in zip(table, shut) if not s])
    SY.write_tsv(os.path.join(S.results_dir(), f"summary_{a.task}_{a.organism}_sealed.tsv"), SUMMARY_COLUMNS, twin)
    for held_page, page in pages.items():
        p = os.path.join(S.results_dir(), f"score_{a.task}_{a.organism}{'_sealed' if held_page else ''}.md")
        with open(p, "w") as fh:
            fh.write("\n".join(page) + "\n")
        print(p, file=sys.stderr)


if __name__ == "__main__":
    main()
