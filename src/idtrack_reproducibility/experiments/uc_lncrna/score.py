"""The scoring of every route against the papers' own truths, on the open half.

Usage: python -m idtrack_reproducibility.experiments.uc_lncrna.score --label <version>

Reads `tables/questions.tsv`, `routes/answers.tsv`, `routes/readings.tsv` and `answers/<label>/answers.tsv`; writes
under `scores/<label>/`:

- `lines.tsv`: one row per question, truth and route (`unit`, `name`, `kind`, `truth`, `truth_genes`, `route`,
  `answer`, `outcome`, `reused`, `stated`, `region`): every answer paired with its truth, to be scored again;
- `rates.tsv`: per truth, stratum and route, the counts of each outcome, the share right with its Wilson interval,
  the share wrong (harm) with its interval, and the number of papers;
- `paired.tsv`: per truth and stratum, IDTrack's routes against each other route on the same questions: the
  difference in share right and in share wrong, with a 95 % interval from a bootstrap over papers (`N_BOOT`,
  `SEED`);
- `coverage.tsv`: per route, the share of all questions (with or without a truth) answered at all.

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
import math
import random
import sys

from idtrack_reproducibility.experiments.uc_lncrna import answers as A
from idtrack_reproducibility.experiments.uc_lncrna import paths as P
from idtrack_reproducibility.experiments.uc_lncrna import routes as R
from idtrack_reproducibility.experiments.uc_lncrna import truth as T

N_BOOT = 2000
SEED = 20261130
OUTCOMES = ("right", "tie", "wrong", "none")
IDTRACK = ("idtrack_undated", "idtrack_self_dated", "idtrack_given")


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


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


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
    qs = {(q["unit"], q["name"]): q for q in T.read("questions.tsv") if q["fold"] == "open"}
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
                lines.append(dict(unit=q["unit"], name=q["name"], kind=q["kind"], truth=truth, truth_genes=genes,
                                  route=route, answer=a, outcome=outcome(a, genes),
                                  reused=int(reused.get(q["name"], False)), stated=int(bool(q["stated_release"])),
                                  region=rg))
    out = P.scores(args.label, "lines.tsv")
    T.write_to(out, lines)
    # rates
    cells = collections.defaultdict(lambda: collections.Counter())
    papers = collections.defaultdict(set)
    for ln in lines:
        for s in strata(ln):
            cells[(ln["truth"], s, ln["route"])][ln["outcome"]] += 1
            papers[(ln["truth"], s, ln["route"])].add(ln["unit"])
    rates = []
    for (truth, s, route), c in sorted(cells.items()):
        n = sum(c.values())
        lo, hi = wilson(c["right"], n)
        wlo, whi = wilson(c["wrong"], n)
        rates.append(dict(truth=truth, stratum=s, route=route, n=n, papers=len(papers[(truth, s, route)]),
                          **{o: c[o] for o in OUTCOMES}, right_share=round(c["right"] / n, 4),
                          right_lo=round(lo, 4), right_hi=round(hi, 4), wrong_share=round(c["wrong"] / n, 4),
                          wrong_lo=round(wlo, 4), wrong_hi=round(whi, 4)))
    T.write_to(P.scores(args.label, "rates.tsv"), rates)
    # paired differences, bootstrap over papers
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
    T.write_to(P.scores(args.label, "paired.tsv"), paired)
    cov = collections.Counter()
    tot = 0
    for key in qs:
        tot += 1
        for route in routes:
            if ans[key].get(route):
                cov[route] += 1
    T.write_to(P.scores(args.label, "coverage.tsv"),
            [dict(route=r, questions=tot, answered=cov[r], share=round(cov[r] / tot, 4)) for r in routes])
    print(len(lines), "scored lines;", out)
    for r in rates:
        if r["stratum"] == "all":
            print(r["truth"], r["route"], r["n"], r["right"], r["tie"], r["wrong"], r["none"], r["right_share"])


if __name__ == "__main__":
    sys.exit(main())
