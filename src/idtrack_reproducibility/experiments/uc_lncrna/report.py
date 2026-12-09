"""The experiment's headline tables and its named cases, from the stored scores.

Usage: python -m idtrack_reproducibility.experiments.uc_lncrna.report --label <label>
       python -m idtrack_reproducibility.experiments.uc_lncrna.report --instrument

Writes `scores/<label>/headline.tsv` (per truth and stratum (`all`, `region=primary`, `kind=clone`, `kind=accession`,
`reused`), the routes of `HEADLINE` with n, share right and share wrong with their intervals from a bootstrap over
papers, `score.rate_rows`), `scores/<label>/reused.tsv` (the names that named more than one gene, against the primers),
`scores/<label>/wrong_kinds.tsv` (where the wrong answers lie), `scores/<label>/dated.tsv` and
`scores/<label>/dated_crossed.tsv` (IDTrack self-dated against undated on the names that named more than one gene, a
class fixed before any answer was read: `dated`), `signatures/<label>/summary.tsv` (per class of the signatures,
`signature_class`: a signature the citations chose is `cited` only where it is written with no clone-based name; one
the citations chose that is written with a clone-based name is of neither clean class and is counted apart,
`cited_and_clone`), `scores/<label>/cases.tsv` (the named cases, by the rules of `CASE_RULES`, three per rule with
their rank, their half and the stratum of their name's kind) and `signatures/<label>/headline.tsv` (per
chosen signature and route of `SIGNATURE_ROUTES`: the terms found, whether it can be computed whole, why no score is
computed where none is (`unscored`), the hazard ratio of the high against the low half and its log-rank p, beside the
published value of `published.tsv`; it stops when a chosen signature of either half has no row there).

With `--instrument` it writes only `tables/instrument.tsv` (the instrument's check: the primer pairs of reference and
other named genes and how many measure the gene of their label), from the controls alone: it reads no answer of
IDTrack and names no label, so it is a step of its own that the package does not make again (`instrument`).

The headline tables, `wrong_kinds.tsv`, `dated.tsv`, `dated_crossed.tsv` and `signatures/<label>/summary.tsv` are
given for the open half, the sealed half and both (`fold.halves` over the papers; column `fold`, with `judged_units`
and `seen_left_out` where the table pools papers), and the signatures' headline per signature with its half; the rows
of IDTrack's routes held out, with those of every route compared with them, lie in each table's sealed twin
(`<name>_sealed.tsv`; `score.write_halves`). The named cases and `reused.tsv` are of the open half.

**Named cases** (rules fixed before the cases were read; the count of a name is the number of the open half's
papers whose title or abstract names it, ties by the papers' summed citations, then by name):

- `only_history`: names with a primer truth that IDTrack without a release reads right and that no current table
  (`exact_target`, `hgnc`, `ncbi`) reads right;
- `reused`: names with a primer truth that named more than one gene over Ensembl's releases;
- `all_wrong`: names with a primer truth that the newest table, the release found by hand and IDTrack without a
  release all read as another gene.
"""
import argparse
import collections
import csv
import os
import sys

from idtrack_reproducibility.experiments import unit_bootstrap as UB
from idtrack_reproducibility.experiments.uc_lncrna import paths as P
from idtrack_reproducibility.experiments.uc_lncrna import readings as RD
from idtrack_reproducibility.experiments.uc_lncrna import score as SC
from idtrack_reproducibility.experiments.uc_lncrna import truth as T

HEADLINE = ("exact_target", "hgnc", "ncbi", "two_line", "stated", "stated_next", "era", "newest", "by_hand",
            "release_aware", "idtrack_undated", "idtrack_recorded", "idtrack_self_dated", "idtrack_given")
STRATA = ("all", "region=primary", "kind=clone", "kind=accession", "reused", "stable")
SIGNATURE_ROUTES = ("exact_v36", "hgnc", "two_line", "newest", "by_hand", "release_aware", "idtrack_undated",
                    "idtrack_recorded", "idtrack_self_dated")
CASE_RULES = ("only_history", "reused", "all_wrong")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--label", help="IDTrack's version label of the scores read (every table but the instrument's)")
    ap.add_argument("--instrument", action="store_true", help="write the instrument's check alone (no label)")
    args = ap.parse_args(argv)
    if args.instrument:
        instrument()
        return
    if not args.label:
        ap.error("the headline tables read IDTrack's scores: --label is required")
    rates = read_halves(P.scores(args.label, "rates.tsv"))
    head = [r for r in rates if r["route"] in HEADLINE and r["stratum"] in STRATA]
    head.sort(key=lambda r: (r["fold"], r["truth"], STRATA.index(r["stratum"]), HEADLINE.index(r["route"])))
    SC.write_halves(P.scores(args.label, "headline.tsv"), head)
    # named cases
    papers = {r["unit"]: r for r in T.read("papers.tsv")}
    count, cites = collections.Counter(), collections.Counter()
    for r in T.read("abstract_names.tsv"):
        if papers[r["unit"]]["fold"] == "open":
            count[r["name"]] += 1
            cites[r["name"]] += int(papers[r["unit"]]["cited"] or 0)
    lines = [x for x in T.read_tsv_path(P.scores(args.label, "lines.tsv")) if x["truth"] == "primer"]
    by = collections.defaultdict(dict)  # the open half's questions: the named cases and the reused names
    for x in lines:
        if x["fold"] == "open":
            by[(x["unit"], x["name"])][x["route"]] = x
    readings = {r["name"]: r for r in T.read_tsv_path(P.routes("readings.tsv"))}
    cases = named_cases(by, count, cites, readings)
    T.write_to(P.scores(args.label, "cases.tsv"), cases)
    # signatures
    sig = signature_scores(args.label)
    if sig:
        pub = RD.published()
        choice = signature_choice()
        missing = RD.unread(choice.values(), pub)
        if missing:
            raise SystemExit(f"published.tsv holds no row of the chosen signatures {', '.join(missing)}: read them "
                             "from their texts (readings export) first")
        out = []
        for r in sig:
            if r["route"] not in SIGNATURE_ROUTES:
                continue
            p = pub.get(r["unit"], {})
            out.append(dict(unit=r["unit"], fold=r["fold"], stratum=choice.get(r["unit"], {}).get("stratum", ""),
                            project=r["project"], route=r["route"], terms=r["terms"], found=r["found"],
                            complete=r["complete"], missing=r["missing"], unscored=r.get("unscored", ""),
                            hr_median=r.get("hr_median", ""),
                            p_logrank=r.get("p_logrank", ""), hr_sd=r.get("hr_sd", ""), p_sd=r.get("p_sd", ""),
                            published_cohort=p.get("cohort", ""), published_hr_kind=p.get("hr_kind", ""),
                            published_hr=p.get("hr", ""), published_p=p.get("p", ""), published_km_p=p.get("km_p", "")))
        SC.write_halves(P.signatures(args.label, "headline.tsv"), out)
    wrong_kinds(args.label, lines)
    reused(args.label, by, readings)
    dated(args.label)
    signature_summary(args.label)
    print(len(head), "headline rows;", len(cases), "cases")


def named_cases(by, count, cites, readings):
    """The named cases of the open half's questions `by` ({(paper, name): {route: line}}): per rule of `CASE_RULES`,
    the first three by the count of the name (`count`), then the papers' summed citations (`cites`), then the name
    (module docstring). Each row carries its half (`fold`, its paper's) and the stratum of its name's kind
    (`stratum`: `kind=clone` or `kind=accession`, as the rates name it)."""
    picks = collections.defaultdict(list)
    for (u, n), o in by.items():
        oc = {k: v["outcome"] for k, v in o.items()}
        if oc.get("idtrack_undated") == "right" and all(oc.get(k) != "right"
                                                        for k in ("exact_target", "hgnc", "ncbi")):
            picks["only_history"].append((u, n))
        if readings.get(n, {}).get("n_readings", "0") not in ("0", "1"):
            picks["reused"].append((u, n))
        if all(oc.get(k) == "wrong" for k in ("newest", "by_hand", "idtrack_undated")):
            picks["all_wrong"].append((u, n))
    cases = []
    for rule in CASE_RULES:
        ranked = sorted(picks[rule], key=lambda k: (-count[k[1]], -cites[k[1]], k[1], k[0]))
        for i, (u, n) in enumerate(ranked[:3], 1):
            o = by[(u, n)]
            first = next(iter(o.values()))
            cases.append(dict(rule=rule, rank=i, of=len(ranked), fold=first["fold"], stratum=f"kind={first['kind']}",
                              unit=u, name=n, papers=count[n], cited=cites[n],
                              primer_genes=o["newest"]["truth_genes"],
                              exact_target=o["exact_target"]["answer"], hgnc=o["hgnc"]["answer"],
                              newest=o["newest"]["answer"], by_hand=o["by_hand"]["answer"],
                              idtrack_undated=o["idtrack_undated"]["answer"],
                              idtrack_given=o.get("idtrack_given", {}).get("answer", ""),
                              readings=readings.get(n, {}).get("readings", "")))
    return cases


def read_halves(path):
    """The rows of a published table and of its sealed twin (each row once: the twin's held-out rows, the published
    file's others)."""
    twin = path[: -len(".tsv")] + "_sealed.tsv"
    rows = [r for r in T.read_tsv_path(path) if not SC.held(r)]
    return rows + (T.read_tsv_path(twin) if os.path.exists(twin) else [])


def signature_scores(label):
    """The signatures' scores of both halves (`signatures/<label>/scores.tsv` and `scores_sealed.tsv`), each row with
    its half."""
    rows = []
    for name in ("scores.tsv", "scores_sealed.tsv"):
        path = P.signatures(label, name)
        if os.path.exists(path):
            rows += [dict(r, fold=r.get("fold") or "open") for r in T.read_tsv_path(path)]
    return rows


def instrument():
    """`tables/instrument.tsv`: the primer pairs of reference and other named genes (`truth.py`, controls) by class,
    and how many of those held as a pair measure the gene of their label (no answer of IDTrack)."""
    c = T.read("controls.tsv")
    rows = []
    for cls in ("pair", "pair_swapped", "one_primer", "none", "all"):
        x = [r for r in c if cls == "all" or r["cls"] == cls]
        rows.append(dict(cls=cls, pairs=len(x), papers=len({r["unit"] for r in x}),
                         measure_label=sum(r["measures_it"] == "1" for r in x),
                         only_label=sum(r["only_it"] == "1" for r in x)))
    T.write("instrument.tsv", rows)


def wrong_kinds(label, lines):
    """`scores/<label>/wrong_kinds.tsv`: per half, each route's wrong answers against the primer truth, by where the
    answered gene lies from the truth's genes at the target release (`within_100kb`, `within_1mb`, `farther`,
    `other_chromosome`) and by the truth's biotype."""
    import gzip
    pos = {}
    with gzip.open(P.gene_table(P.SNAPSHOT), "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pos[r["gene_id"]] = (r["seqname"], int(r["start"]), int(r["end"]), r["gene_biotype"])
    out = collections.Counter()
    left = {}
    for half, part, n_left in SC.halves(lines):
        left[half] = n_left
        for x in part:
            if x["outcome"] == "wrong":
                out[(half,) + where_wrong(x, pos)] += 1
    SC.write_halves(P.scores(label, "wrong_kinds.tsv"),
                    [dict(fold=h, route=r, where=w, truth_biotype=b, n=n, seen_left_out=left[h])
                     for (h, r, w, b), n in sorted(out.items())],
                    cols=["fold", "route", "where", "truth_biotype", "n", "seen_left_out"])


def where_wrong(x, pos):
    """(route, where the wrong answer lies from the truth, the truth's biotype) of a wrong line."""
    tg = [pos[g] for g in x["truth_genes"].split("|") if g in pos]
    ag = [pos[g] for g in x["answer"].split("|") if g in pos]
    best = "other_chromosome"
    for t in tg:
        for a in ag:
            if a[0] != t[0]:
                continue
            d = max(0, max(a[1], t[1]) - min(a[2], t[2]))
            k = "within_100kb" if d <= 100_000 else "within_1mb" if d <= 1_000_000 else "farther"
            order = ("within_100kb", "within_1mb", "farther", "other_chromosome")
            if order.index(k) < order.index(best):
                best = k
    bt = "protein_coding" if any(t[3] == "protein_coding" for t in tg) else (tg[0][3] if tg else "")
    return x["route"], best, bt


def reused(label, by, readings):
    """`scores/<label>/reused.tsv`: every question with a primer truth whose name named more than one gene over
    Ensembl's releases: whether the gene the primers measure is one of the name's readings (and at which releases),
    and the outcome of the newest table, the release found by hand and IDTrack's routes."""
    out = []
    for (u, n), o in sorted(by.items()):
        rd = readings.get(n, {})
        if rd.get("n_readings", "0") in ("0", "1"):
            continue
        truth = set(o["newest"]["truth_genes"].split("|"))
        at = [part.split("@")[1] for part in rd["readings"].split(" ; ")
              if set(part.split("@")[0].split("|")) & truth]
        out.append(dict(unit=u, name=n, primer_genes="|".join(sorted(truth)), truth_is_a_reading=int(bool(at)),
                        truth_read_at="|".join(at), readings=rd["readings"],
                        **{k: o[k]["outcome"] for k in ("exact_target", "hgnc", "newest", "by_hand", "release_aware",
                                                         "idtrack_undated", "idtrack_self_dated") if k in o}))
    T.write_to(P.scores(label, "reused.tsv"), out)


DATED = ("idtrack_undated", "idtrack_self_dated")


def _readings(text):
    """[(gene set, first release, last release)] of a name's readings over Ensembl's tables (`routes/readings.tsv`)."""
    out = []
    for part in filter(None, (text or "").split(" ; ")):
        genes, span = part.rsplit("@", 1)
        a, b = span.split("-")
        out.append((set(genes.split("|")), int(a), int(b)))
    return out


def latest_swap(answer, truth, readings):
    """Whether a question is of the subset defined after its cases were read: the truth is one of the name's readings,
    the answer meets the reading of the latest release, and the truth is not that reading."""
    rd = _readings(readings)
    if not rd:
        return False
    latest = max(rd, key=lambda x: (x[2], x[1]))[0]
    a, t = set(filter(None, answer.split("|"))), set(filter(None, truth.split("|")))
    return bool(any(g & t for g, _, _ in rd) and a & latest and not t & latest)


def dated(label):
    """`scores/<label>/dated.tsv` and `scores/<label>/dated_crossed.tsv`: IDTrack without a release (`idtrack_undated`)
    against IDTrack given the release its own dating of the paper's names gives (`idtrack_self_dated`), on the same
    questions, per truth and class. The class `reused` is fixed before any answer was read: the names that named more
    than one gene set over the releases of Ensembl's tables (`routes/readings.tsv`, `n_readings` above 1; the stratum
    `reused` of `score.py`); `stable` the others; `all` both. Per class: the questions, papers and names; each route's
    outcomes (right, tie, wrong: another gene, none), the shares right and wrong with their 95 % intervals from a
    bootstrap that resamples the papers with all their questions (`experiments/unit_bootstrap.py`); the paired
    differences self-dated minus
    undated in the shares right, wrong and none, with a 95 % interval from a bootstrap over papers (`score.N_BOOT`,
    `score.SEED`). The class `post_hoc_latest` is the subset defined after the cases were read (`latest_swap` of the
    undated answer), given for the record. `dated_crossed.tsv`: the questions by the pair of outcomes (undated,
    self-dated). Both per half (`fold.halves` over the papers), with their sealed twins."""
    import random

    from idtrack_reproducibility.experiments.uc_lncrna import score as SC

    lines = T.read_tsv_path(P.scores(label, "lines.tsv"))
    readings = {r["name"]: r["readings"] for r in T.read_tsv_path(P.routes("readings.tsv"))}
    by = collections.defaultdict(dict)
    for x in lines:
        if x["route"] in DATED:
            by[(x["truth"], x["unit"], x["name"])][x["route"]] = x
    q = []
    for (truth, u, n), o in sorted(by.items()):
        if len(o) < len(DATED):
            continue
        und = o["idtrack_undated"]
        classes = ["all", "reused" if und["reused"] == "1" else "stable"]
        if und["reused"] == "1" and latest_swap(und["answer"], und["truth_genes"], readings.get(n, "")):
            classes.append("post_hoc_latest")
        q.append(dict(truth=truth, unit=u, fold=und["fold"], name=n, classes=classes,
                      **{r: o[r]["outcome"] for r in DATED}))
    out, crossed = [], []
    cells = [(truth, cls, half, qq, left) for truth in sorted({x["truth"] for x in q})
             for cls in ("all", "reused", "stable", "post_hoc_latest")
             for half, qq, left in SC.halves([x for x in q if x["truth"] == truth and cls in x["classes"]])]
    for truth, cls, half, qq, left in cells:
        if not qq:
            continue
        units = collections.defaultdict(list)
        for x in qq:
            units[x["unit"]].append(x)
        us = sorted(units)
        row = dict(fold=half, truth=truth, lines=cls, questions=len(qq), papers=len(us),
                   names=len({x["name"] for x in qq}), judged_units=len(us), seen_left_out=left)
        for r, key in zip(DATED, ("undated", "dated")):
            c = collections.Counter(x[r] for x in qq)
            for o in SC.OUTCOMES:
                row[f"{key}_{o}"] = c[o]
            ci = UB.share_intervals([x["unit"] for x in qq], {o: [x[r] == o for x in qq] for o in ("right", "wrong")},
                                    n=SC.N_BOOT, seed=SC.SEED)
            for o in ("right", "wrong"):
                lo, hi = ci[o]
                row.update({f"{key}_{o}_share": round(c[o] / len(qq), 4), f"{key}_{o}_lo": round(lo, 4),
                            f"{key}_{o}_hi": round(hi, 4)})

        def diff(sample):
            n = d = w = z = 0
            for u in sample:
                for x in units[u]:
                    n += 1
                    d += (x["idtrack_self_dated"] == "right") - (x["idtrack_undated"] == "right")
                    w += (x["idtrack_self_dated"] == "wrong") - (x["idtrack_undated"] == "wrong")
                    z += (x["idtrack_self_dated"] == "none") - (x["idtrack_undated"] == "none")
            return d / n, w / n, z / n

        est = diff(us)
        rng = random.Random(SC.SEED)  # each row's draws its own: an interval does not depend on the other rows
        boots = [diff([rng.choice(us) for _ in us]) for _ in range(SC.N_BOOT)] if len(us) > 1 else []
        for i, o in enumerate(("right", "wrong", "none")):
            v = sorted(b[i] for b in boots)
            row.update({f"diff_{o}": round(est[i], 4),
                        f"diff_{o}_lo": round(v[int(0.025 * (len(v) - 1))], 4) if v else "",
                        f"diff_{o}_hi": round(v[int(0.975 * (len(v) - 1))], 4) if v else ""})
        out.append(row)
        for (a, b), n in sorted(collections.Counter((x["idtrack_undated"], x["idtrack_self_dated"])
                                                    for x in qq).items()):
            crossed.append(dict(fold=half, truth=truth, lines=cls, undated=a, self_dated=b, questions=n))
    every = lambda r: True  # noqa: E731  (every row compares IDTrack's two routes)
    SC.write_halves(P.scores(label, "dated.tsv"), out, every)
    SC.write_halves(P.scores(label, "dated_crossed.tsv"), crossed, every,
                    cols=["fold", "truth", "lines", "undated", "self_dated", "questions"])


def signature_choice():
    """{unit: its row of the choice} of both halves (`tables/signature_choice.tsv` and `signature_choice_sealed.tsv`,
    those that exist)."""
    return {r["unit"]: r for name in ("signature_choice.tsv", "signature_choice_sealed.tsv")
            if os.path.exists(P.tables(name)) for r in T.read(name)}


SIGNATURE_CLASSES = ("clone", "cited", "cited_and_clone")
"""The classes of a chosen signature that the summary counts apart (`signature_class`), beside `all`."""


def signature_class(choice):
    """The class of a chosen signature by its row of the choice: `cited` where the citations alone chose it and it is
    written with no clone-based name; `clone` where only the rule of clone-based names chose it; `cited_and_clone`
    where the citations chose it and it is written with a clone-based name (a term the rule reads as clone-based,
    `clone_terms`, whether the rule of clone-based names took it too or not): such a signature is of neither clean
    class and is counted apart."""
    chosen_by = set(filter(None, choice.get("stratum", "").split("|")))
    if not chosen_by & {"cited", "clone"}:
        raise ValueError(f"a signature the choice did not take by either rule: {choice.get('unit', '')!r}")
    clone_based = int(choice.get("clone_terms") or 0) > 0 or "clone" in chosen_by
    if "cited" in chosen_by:
        return "cited_and_clone" if clone_based else "cited"
    return "clone"


def signature_summary(label):
    """`signatures/<label>/summary.tsv`: per half (`fold.halves` over the signatures' papers), class of the signatures
    (`stratum`: `all` and each of `SIGNATURE_CLASSES`, `signature_class`) and route, the signatures, those computed
    whole, and those whose high-risk half has worse overall survival at p < 0.05 (log-rank) on the whole cohort,
    computed whole and on the terms found; every route of a half has a row of each class, a class without a signature
    in the half one of zero counts. With its sealed twin."""
    every = signature_scores(label)
    if not every:
        return
    choice = signature_choice()
    out = []
    for half, rows, left in SC.halves(every):
        routes = sorted({r["route"] for r in rows})
        for stratum in ("all",) + SIGNATURE_CLASSES:
            part = [r for r in rows if stratum == "all" or signature_class(choice.get(r["unit"], r)) == stratum]
            out += [dict(r, fold=half, stratum=stratum, judged_units=r["signatures"], seen_left_out=left)
                    for r in signature_counts(part, routes)]
    SC.write_halves(P.signatures(label, "summary.tsv"), out,
                    cols=["fold", "stratum", "route", "signatures", "whole", "none_found", "worse_whole",
                          "worse_found", "judged_units", "seen_left_out"])


def signature_counts(rows, routes=None):
    """Per route of the signatures' rows (or of `routes`, those without a row counted as none): the signatures, those
    computed whole and those with worse survival."""
    out = []
    for rt in routes if routes is not None else sorted({r["route"] for r in rows}):
        x = [r for r in rows if r["route"] == rt]

        def worse(r):
            return r.get("hr_median") not in ("", None) and float(r["hr_median"]) > 1 and float(r["p_logrank"]) < 0.05

        out.append(dict(route=rt, signatures=len(x), whole=sum(r["complete"] == "1" for r in x),
                        none_found=sum(r["found"] == "0" for r in x),
                        worse_whole=sum(worse(r) and r["complete"] == "1" for r in x),
                        worse_found=sum(worse(r) for r in x)))
    return out


if __name__ == "__main__":
    sys.exit(main())
