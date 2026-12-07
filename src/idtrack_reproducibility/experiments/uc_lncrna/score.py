"""The scoring of every route against the papers' own truths, for the open half, the sealed half and both.

Usage: python -m idtrack_reproducibility.experiments.uc_lncrna.score --label <version>

Reads `tables/questions.tsv`, `routes/answers.tsv`, `routes/readings.tsv` and `answers/<label>/answers.tsv`; writes
under `scores/<label>/`:

- `lines.tsv`: one row per question, truth and route (`unit`, `fold`, `name`, `kind`, `truth`, `truth_genes`, `route`,
  `answer`, `outcome`, `reused`, `stated`, `region`): every answer paired with its truth, to be scored again (both
  halves: a file declared sealed);
- `rates.tsv`: per half, truth, stratum and route, the counts of each outcome, the share right and the share wrong
  (harm), each with its 95 % interval from a bootstrap that resamples the cell's papers with all their questions (a
  paper asks several: `rate_rows`), and the number of papers;
- `paired.tsv`: per half, truth and stratum, IDTrack's routes against each other route on the same questions: the
  difference in share right and in share wrong, with a 95 % interval from a bootstrap over papers (`N_BOOT`,
  `SEED`, drawn afresh for each half);
- `coverage.tsv`: per half and route, the share of all questions (with or without a truth) answered at all.

The halves are `fold.halves` over the papers (column `fold`: `open`, `sealed`, `both`); each row carries its judged
units (`judged_units`, the papers) and the papers of the sealed half left out as seen (`seen_left_out`). The rows of
IDTrack's routes held out (`fold.held_out`), with those of every route compared with them, lie in the sealed twins
`rates_sealed.tsv`, `paired_sealed.tsv` and `coverage_sealed.tsv`; the published files hold the open half and the
routes without IDTrack.

**One rule scores one answer** (`outcome`), fixed before reading any answer. With the truth a set T of genes of the
target (one gene, or several where the paper's primers measure several) and the answer a set A: `right` when A is not
empty and A is a subset of T; `tie` when A meets T but holds a gene outside it; `wrong` when A is not empty and does
not meet T (harm: the name is read as another gene); `none` when the route gives no gene (`not_a_name`, `none`, or not
asked because the paper states no release).

**Truths**: `primer` (the genes the paper's primers for the name measure: `primer_class` `pair`) and `printed` (the
Ensembl gene id the paper prints beside the name, at the target). A question without a truth is not scored; how many
there are is printed. **Strata**: `all`; `kind` (clone-based, accession-based); `reused` (the name named more than one
gene set over the releases of Ensembl's tables) against `stable`; `stated` (the paper's methods state a release)
against `unstated`; `region`: `primary` where every truth gene lies on the primary assembly.
"""
import argparse
import collections
import csv
import gzip
import random
import sys

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as ST
from idtrack_reproducibility.experiments import unit_bootstrap as UB
from idtrack_reproducibility.experiments.uc_lncrna import answers as A
from idtrack_reproducibility.experiments.uc_lncrna import paths as P
from idtrack_reproducibility.experiments.uc_lncrna import routes as R
from idtrack_reproducibility.experiments.uc_lncrna import truth as T

N_BOOT = 2000
SEED = 20261130
OUTCOMES = ("right", "tie", "wrong", "none")
IDTRACK = ("idtrack_undated", "idtrack_self_dated", "idtrack_given")
EXPERIMENT = "uc_lncrna"
ORGANISM = "homo_sapiens"


def sealed_row(row):
    """Whether a row of a summary rests on a sealed route (`routes.sealed`: IDTrack's routes and the composed ones):
    its route, or the route a pair holds as `idtrack`."""
    return any(R.sealed(row[k]) for k in ("route", "idtrack") if row.get(k))


def held(row):
    """Whether a row lies in the sealed twin: `sealed_twin.held_one` of its half (`fold`)."""
    return ST.held_one(row.get("fold"), ORGANISM)


def write_halves(path, rows, uses=sealed_row, cols=None):
    """The published file (every row not held out, and the held-out rows of the routes that are not sealed) and its
    sealed twin `<name>_sealed.tsv` (every held-out row)."""
    cols = cols or list(dict.fromkeys(k for r in rows for k in r))
    T.write_to(path, [r for r in rows if not held(r) or not uses(r)], cols)
    T.write_to(path[: -len(".tsv")] + "_sealed.tsv", [r for r in rows if held(r)], cols)


def halves(rows):
    """`fold.halves` over rows that carry their paper (`unit`) and its half (`fold`)."""
    return FO.halves(rows, EXPERIMENT, lambda r: r["unit"], lambda r: r["fold"])


def outcome(answer, truth):
    a = set(filter(None, answer.split("|")))
    t = set(filter(None, truth.split("|")))
    if not a:
        return "none"
    if a <= t:
        return "right"
    if a & t:
        return "tie"
    return "wrong"


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def regions():
    out = {}
    with gzip.open(P.gene_table(P.SNAPSHOT), "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["gene_id"]] = r["region"]
    return out


def strata(line):
    yield "all"
    yield f"kind={line['kind']}"
    yield "reused" if str(line["reused"]) == "1" else "stable"
    yield "stated" if str(line["stated"]) == "1" else "unstated"
    if line["region"] == "primary":
        yield "region=primary"
    else:
        yield "region=other"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--label", required=True)
    args = ap.parse_args(argv)
    qs = {(q["unit"], q["name"]): q for q in T.read("questions.tsv")}
    reused = {r["name"]: int(r["n_readings"]) > 1 for r in read_tsv(P.routes("readings.tsv"))}
    ans = collections.defaultdict(dict)
    for r in read_tsv(P.routes("answers.tsv")) + read_tsv(P.answers(args.label, "answers.tsv")):
        ans[(r["unit"], r["name"])][r["route"]] = r["answer"]
    routes = list(R.ROUTES) + list(A.ROUTES)
    reg = regions()
    lines = []
    for key, q in sorted(qs.items()):
        for truth, genes in (("primer", q["primer_genes"] if q["primer_class"] == "pair" else ""),
                             ("printed", q["printed_genes"] if q["printed_tier"] in ("alive", "gene", "product") else "")):
            if not genes:
                continue
            rg = "primary" if all(reg.get(g) == "primary" for g in genes.split("|")) else "other"
            for route in routes:
                a = ans[key].get(route, "")
                lines.append(dict(unit=q["unit"], fold=q["fold"], name=q["name"], kind=q["kind"], truth=truth,
                                  truth_genes=genes,
                                  route=route, answer=a, outcome=outcome(a, genes),
                                  reused=int(reused.get(q["name"], False)), stated=int(bool(q["stated_release"])),
                                  region=rg))
    out = P.scores(args.label, "lines.tsv")
    T.write_to(out, lines)
    rates, paired, cov = [], [], []
    for half, part, left in halves(lines):
        extra = dict(fold=half, seen_left_out=left)
        rates += [dict(r, **extra, judged_units=r["papers"]) for r in rate_rows(part)]
        paired += [dict(r, **extra, judged_units=r["papers"]) for r in paired_rows(part, routes)]
    for half, part, left in halves(list(qs.values())):
        cov += [dict(r, fold=half, judged_units=len({q["unit"] for q in part}), seen_left_out=left)
                for r in coverage_rows(part, ans, routes)]
    write_halves(P.scores(args.label, "rates.tsv"), rates)
    write_halves(P.scores(args.label, "paired.tsv"), paired)
    write_halves(P.scores(args.label, "coverage.tsv"), cov)
    print(len(lines), "scored lines;", out)
    for r in rates:  # printed: the open half only
        if r["stratum"] == "all" and r["fold"] == "open":
            print(r["truth"], r["route"], r["n"], r["right"], r["tie"], r["wrong"], r["none"], r["right_share"])


def rate_rows(lines):
    """Per truth, stratum and route of the lines: the counts of each outcome and the shares right and wrong with their
    95 % intervals, the percentile interval of a bootstrap that resamples the cell's papers with all their questions
    (`experiments/unit_bootstrap.py`; `N_BOOT`, `SEED`): a paper asks several questions."""
    cells = collections.defaultdict(lambda: collections.Counter())
    papers = collections.defaultdict(set)
    rows = collections.defaultdict(list)
    for ln in lines:
        for s in strata(ln):
            cells[(ln["truth"], s, ln["route"])][ln["outcome"]] += 1
            papers[(ln["truth"], s, ln["route"])].add(ln["unit"])
            rows[(ln["truth"], s, ln["route"])].append((ln["unit"], ln["outcome"]))
    rates = []
    for (truth, s, route), c in sorted(cells.items()):
        n = sum(c.values())
        units, outs = zip(*rows[(truth, s, route)])
        ci = UB.share_intervals(units, {o: [x == o for x in outs] for o in ("right", "wrong")}, n=N_BOOT, seed=SEED)
        (lo, hi), (wlo, whi) = ci["right"], ci["wrong"]
        rates.append(dict(truth=truth, stratum=s, route=route, n=n, papers=len(papers[(truth, s, route)]),
                          **{o: c[o] for o in OUTCOMES}, right_share=round(c["right"] / n, 4),
                          right_lo=round(lo, 4), right_hi=round(hi, 4), wrong_share=round(c["wrong"] / n, 4),
                          wrong_lo=round(wlo, 4), wrong_hi=round(whi, 4)))
    return rates


def paired_rows(lines, routes):
    """Per truth and stratum of the lines: IDTrack's routes against each other route on the same questions, with a
    bootstrap over papers (one generator from `SEED` for the lines given)."""
    by = collections.defaultdict(lambda: collections.defaultdict(dict))  # (truth, stratum) -> unit -> (name) -> route
    for ln in lines:
        for s in strata(ln):
            by[(ln["truth"], s)][ln["unit"]].setdefault(ln["name"], {})[ln["route"]] = ln["outcome"]
    rng = random.Random(SEED)
    paired = []
    for (truth, s), units in sorted(by.items()):
        us = sorted(units)
        for a in IDTRACK:
            for b in routes:
                if b == a:
                    continue

                def diff(sample):
                    n = dr = dw = 0
                    for u in sample:
                        for nm, o in units[u].items():
                            if a in o and b in o:
                                n += 1
                                dr += (o[a] == "right") - (o[b] == "right")
                                dw += (o[a] == "wrong") - (o[b] == "wrong")
                    return (dr / n, dw / n, n) if n else (float("nan"), float("nan"), 0)

                d_r, d_w, n = diff(us)
                if not n:
                    continue
                boots = [diff([rng.choice(us) for _ in us]) for _ in range(N_BOOT if len(us) > 1 else 0)]
                br = sorted(x[0] for x in boots if x[2])
                bw = sorted(x[1] for x in boots if x[2])

                def q(v, p):
                    return round(v[int(p * (len(v) - 1))], 4) if v else float("nan")

                paired.append(dict(truth=truth, stratum=s, idtrack=a, route=b, n=n, papers=len(us),
                                   right_diff=round(d_r, 4), right_lo=q(br, 0.025), right_hi=q(br, 0.975),
                                   wrong_diff=round(d_w, 4), wrong_lo=q(bw, 0.025), wrong_hi=q(bw, 0.975)))
    return paired


def coverage_rows(questions, ans, routes):
    """Per route: the share of the questions (with or without a truth) answered at all."""
    cov = collections.Counter()
    for q in questions:
        for route in routes:
            if ans[(q["unit"], q["name"])].get(route):
                cov[route] += 1
    tot = len(questions)
    return [dict(route=r, questions=tot, answered=cov[r], share=round(cov[r] / tot, 4) if tot else "")
            for r in routes]


if __name__ == "__main__":
    sys.exit(main())
