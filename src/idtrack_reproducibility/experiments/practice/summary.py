"""The tables of the reading (docs/experiments/practice.md, "The pilot").

    python -m idtrack_reproducibility.experiments.practice.summary --reader r1

From the frame's counts, the order of reading, one reader's codings and the joins of the inputs, it writes
`records/summary_<reader>.json` and `records/coded_<reader>.tsv` (one row per eligible article, with the quotes):

- the frame and the reading: articles read per year, eligible and not (by reason), the proxy's precision;
- per item of the codebook, the distribution of codes among eligible articles: counts with Wilson intervals of the
  sample's share, and the share of the frame weighted by year (an article of a year whose frame holds N articles of which
  n eligible were read stands for N / n; eligibility is assumed to be of the same rate in the unread part of the year);
- the minutes per article; what could not be told and how often;
- the joins of the inputs (`records/joins.jsonl`), where they exist.
"""
import argparse
import collections
import csv
import json
import math
import os
import sys

from idtrack_reproducibility.experiments.practice import codes as C
from idtrack_reproducibility.experiments.practice import frame as FR
from idtrack_reproducibility.experiments.practice import store as S
from idtrack_reproducibility.experiments.survey import frame as SF

Z = 1.959963984540054


def wilson(k, n, z=Z):
    """The Wilson score interval of k of n (None, None when n is 0)."""
    if not n:
        return (None, None)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def share(k, n):
    lo, hi = wilson(k, n)
    return dict(k=k, n=n, share=round(k / n, 4) if n else None, lo=round(lo, 4) if lo is not None else None,
                hi=round(hi, 4) if hi is not None else None)


def values(reading, item):
    v = reading.get(item)
    if item == "updater":
        return ["none_stated"] if not v else sorted({C.base(u.get("tool", "")) if isinstance(u, dict) else C.base(u)
                                                     for u in v})
    if isinstance(v, list):
        return [C.base(x) for x in v] or ["(empty)"]
    return [C.base(v)]


def distribution(readings, item, weights, first_only=False):
    n = len(readings)
    counts = collections.Counter()
    wsum = collections.Counter()
    wtot = sum(weights[r["pmcid"]] for r in readings)
    for r in readings:
        vs = values(r, item)
        if first_only:
            vs = vs[:1]
        for v in set(vs):
            counts[v] += 1
            wsum[v] += weights[r["pmcid"]]
    return {v: dict(share(c, n), weighted=round(wsum[v] / wtot, 4) if wtot else None)
            for v, c in counts.most_common()}


def sample_of(readings, pos, per_year):
    """The sample: per year, the readings of the order's head up to (and with) its `per_year`-th eligible article
    (all of the year's readings when it has fewer); and the readings beyond that cut (read, not in the sample)."""
    by_year = collections.defaultdict(list)
    for r in readings:
        by_year[pos[r["pmcid"]][0]].append(r)
    keep, beyond = [], []
    for y, rs in by_year.items():
        rs.sort(key=lambda r: pos[r["pmcid"]][1])
        n = 0
        for i, r in enumerate(rs):
            if n >= per_year:
                beyond += rs[i:]
                break
            keep.append(r)
            n += C.base(r["eligibility"]) in C.ELIGIBLE
    return keep, beyond


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--reader", default="r1")
    ap.add_argument("--per-year", type=int, default=FR.PILOT_PER_YEAR)
    ap.add_argument("--day", default="2026-11-30")
    ap.add_argument("--version", type=int, default=FR.VERSION, help="the frame's version (frame.VERSION)")
    a = ap.parse_args(argv)
    rec = S.records_root()
    with open(os.path.join(rec, f"frame_{FR.tag(a.version)}{a.day}_counts.json")) as fh:
        counts = json.load(fh)["counts"]
    with open(os.path.join(rec, f"order_{FR.tag(a.version)}{a.day}.json")) as fh:
        orders = json.load(fh)["orders"]
    every = SF.read_jsonl(os.path.join(S.readings_root(), f"reader_{a.reader}.jsonl"))
    pos = {p: (int(y), i) for y, o in orders.items() for i, p in enumerate(o)}
    readings, beyond = sample_of(every, pos, a.per_year)
    year_of = {r["pmcid"]: pos[r["pmcid"]][0] for r in readings}
    eligible = [r for r in readings if C.base(r["eligibility"]) in C.ELIGIBLE]
    per_year = collections.Counter(year_of[r["pmcid"]] for r in eligible)
    read_year = collections.Counter(year_of[r["pmcid"]] for r in readings)
    # an eligible article stands for (frame of its year x the year's eligible rate) / the year's eligible read
    weights = {}
    for r in eligible:
        y = year_of[r["pmcid"]]
        weights[r["pmcid"]] = counts[str(y)] * (per_year[y] / read_year[y]) / per_year[y]
    out = dict(reader=a.reader, frame=counts, day=a.day, codebook_sha256=C.codebook_sha256())
    gaps = {}
    for y in FR.YEARS:
        got = sorted(pos[r["pmcid"]][1] for r in readings if pos[r["pmcid"]][0] == y)
        if got:
            gaps[str(y)] = [orders[str(y)][i] for i in range(got[-1] + 1) if i not in set(got)]
    out["reading"] = dict(
        read=len(readings), eligible=len(eligible), read_beyond_the_cut=[r["pmcid"] for r in beyond],
        not_fetched_in_the_head=gaps,
        by_year={str(y): dict(read=read_year[y], eligible=per_year[y], frame=counts[str(y)]) for y in FR.YEARS},
        not_eligible=dict(collections.Counter(C.base(r["eligibility"]) for r in readings
                                              if C.base(r["eligibility"]) not in C.ELIGIBLE)),
        precision=share(len(eligible), len(readings)),
        eligibility=dict(collections.Counter(C.base(r["eligibility"]) for r in eligible)),
        minutes=dict(all=sorted(r.get("minutes") for r in readings),
                     eligible_median=sorted(r["minutes"] for r in eligible)[len(eligible) // 2] if eligible else None,
                     total=sum(r.get("minutes") or 0 for r in readings)))
    items = {}
    for item in ("match", "match_confidence", "release_stated", "unshared", "updater", "loss_reported", "code_match",
                 "match_implied", "cross_species"):
        items[item] = distribution(eligible, item, weights)
    items["match_first"] = distribution(eligible, "match", weights, first_only=True)
    items["organisms"] = distribution(eligible, "organisms", weights)
    items["from"] = dict(collections.Counter(d["from"] for r in eligible for d in r.get("datasets") or []))
    items["n_datasets"] = sorted(r.get("n_datasets") for r in eligible if isinstance(r.get("n_datasets"), int))
    # the joint question: an article that joined by symbol (or did not say) and stated no release for its inputs
    risky = [r for r in eligible if set(values(r, "match")) & {"symbol", "not_stated"}
             and C.base(r["release_stated"]) not in ("all_inputs",)]
    items["symbol_or_unstated_without_release_of_inputs"] = share(len(risky), len(eligible))
    eff = []
    for r in eligible:
        m = set(values(r, "match"))
        if "not_stated" in m and r.get("code_match") not in (None, "not_read", "not_stated"):
            m = {C.base(r["code_match"])}
        elif "not_stated" in m and C.base(r.get("match_implied", "not_stated")) != "not_stated":
            m = {C.base(r["match_implied"])}
        eff.append(sorted(m))
    items["match_with_implied_and_code"] = dict(collections.Counter(x for m in eff for x in m))
    ct = collections.Counter(str(i) for r in eligible for i in r.get("cannot_tell") or [])
    items["cannot_tell"] = {k: share(v, len(eligible)) for k, v in ct.most_common()}
    out["items"] = items
    jp = os.path.join(rec, "joins.jsonl")
    if os.path.exists(jp):
        out["joins"] = SF.read_jsonl(jp)
    with open(os.path.join(rec, f"summary_{a.reader}.json"), "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True, default=str)
    cols = ["year", "pmcid", "eligibility", "organisms", "n_datasets", "match", "match_confidence", "match_quote",
            "match_implied", "code_match", "release_stated", "releases", "release_quote", "unshared", "unshared_quote",
            "updater", "loss_reported", "loss_numbers", "cannot_tell", "minutes"]
    with open(os.path.join(rec, f"coded_{a.reader}.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for r in sorted(readings, key=lambda r: pos[r["pmcid"]]):
            w.writerow([year_of[r["pmcid"]]] + [json.dumps(r.get(c), ensure_ascii=False) if isinstance(r.get(c), (list, dict))
                                                 else r.get(c, "") for c in cols[1:]])
    print(json.dumps(out["reading"], indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
