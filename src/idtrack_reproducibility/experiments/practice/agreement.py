"""The two readings compared item by item, the third reading of what they disagree on, and the headline shares by each
reader and after the third reading (docs/experiments/practice.md, "Two readings").

    python -m idtrack_reproducibility.experiments.practice.agreement --day <day> [--version 2]

Reads the two readings and the third reading (tables of this package: `reader_r1.jsonl`, `reader_r2.jsonl`,
`third_reading.jsonl`) and the order of reading (`records/order_<v>_<day>.json`, which fixes the sample as the first
reading's cut, `summary.sample_of`); writes `records/agreement.json` (per item: the two readers' table of codes, raw
agreement, Cohen's kappa with a bootstrap interval; the headline shares three ways; the third reading's verdicts
counted) and `records/agreement_disagreements.tsv` (one row per disagreement: both codes and both quotes side by side,
and the third reading's decision).

The items compared: eligibility over every article read (its code, and eligible or not); for the articles both readers
find eligible, the matching rule (the set of `match` codes), whether a rule is stated at all, the rule where it can be
told (`match` with what a named tool implies and what the linked code shows, as `summary` reads it), the release stated,
the genes not shared, the loss reported, whether an updater or conversion service is named, and where the datasets
came from (the set of `from` codes).

The third reading decides each disagreement by the codebook: `decision` is `r1` or `r2` (that reader's code stands) or
`neither` (the code in `value` stands: both readers were wrong, or the codebook does not decide and `amend` proposes its
wording); `codebook_decides` says which; `sure` is how sure the third reader is. The reading after the third reading
takes, item by item, the code both readers gave or the third reading's decision; an article found eligible by one
reader and kept eligible by the third reading takes that reader's codes for the items the other did not code.
"""
import argparse
import collections
import csv
import json
import os
import random
import sys

from idtrack_reproducibility.experiments.practice import codes as C
from idtrack_reproducibility.experiments.practice import frame as FR
from idtrack_reproducibility.experiments.practice import store as S
from idtrack_reproducibility.experiments.practice import summary as SM
from idtrack_reproducibility.experiments.survey import frame as SF

HERE = os.path.dirname(os.path.abspath(__file__))
SECOND = os.path.join(HERE, "reader_r2.jsonl")  # the second reading, made blind to the first
THIRD = os.path.join(HERE, "third_reading.jsonl")  # the third reading of every disagreement
SEED = 20261201  # the bootstrap's seed
BOOT = 2000  # bootstrap resamples of the articles
ITEMS = ("match", "match_stated", "match_told", "release_stated", "unshared", "loss_reported", "updater_named", "from")
QUOTE = {"eligibility": "eligibility_quote", "match": "match_quote", "match_stated": "match_quote",
         "match_told": "match_quote", "release_stated": "release_quote", "unshared": "unshared_quote",
         "loss_reported": "loss_quote", "updater_named": "updater_quote", "from": "notes"}


def eligible(r):
    return C.base(r["eligibility"]) in C.ELIGIBLE


def told(r):
    """The matching rule where it can be told: `match`, else what the linked code shows, else what a named tool
    implies (as `summary` reads it); a sorted tuple of codes."""
    m = set(SM.values(r, "match"))
    if "not_stated" in m and r.get("code_match") not in (None, "not_read", "not_stated"):
        m = {C.base(r["code_match"])}
    elif "not_stated" in m and C.base(r.get("match_implied", "not_stated")) != "not_stated":
        m = {C.base(r["match_implied"])}
    return tuple(sorted(m))


def code(r, item):
    """One reader's code of an item, as a hashable category."""
    if item == "eligibility":
        return C.base(r["eligibility"])
    if item == "eligible":
        return "eligible" if eligible(r) else "not eligible"
    if item == "match":
        return tuple(sorted(set(SM.values(r, "match"))))
    if item == "match_stated":
        return "stated" if set(SM.values(r, "match")) - {"not_stated"} else "not stated"
    if item == "match_told":
        return told(r)
    if item == "updater_named":
        return "named" if r.get("updater") else "none"
    if item == "from":
        return tuple(sorted({d["from"] for d in r.get("datasets") or []}))
    return C.base(r[item])


def kappa(pairs):
    """Cohen's kappa of a list of (code by one reader, code by the other); None when chance agreement is total."""
    n = len(pairs)
    if not n:
        return None
    po = sum(a == b for a, b in pairs) / n
    ca, cb = collections.Counter(a for a, _ in pairs), collections.Counter(b for _, b in pairs)
    pe = sum(ca[k] * cb[k] for k in set(ca) | set(cb)) / (n * n)
    return None if pe >= 1 else (po - pe) / (1 - pe)


def agreement(pairs, seed=SEED, boot=BOOT):
    """Raw agreement (with its Wilson interval) and kappa with a percentile bootstrap interval over the units."""
    n = len(pairs)
    k = kappa(pairs)
    rng = random.Random(seed)
    ks = []
    for _ in range(boot if n else 0):
        s = [pairs[rng.randrange(n)] for _ in range(n)]
        v = kappa(s)
        if v is not None:
            ks.append(v)
    ks.sort()
    lo = ks[int(0.025 * len(ks))] if ks else None
    hi = ks[min(len(ks) - 1, int(0.975 * len(ks)))] if ks else None
    same = sum(a == b for a, b in pairs)
    return dict(n=n, agree=SM.share(same, n), kappa=None if k is None else round(k, 4),
                kappa_lo=None if lo is None else round(lo, 4), kappa_hi=None if hi is None else round(hi, 4),
                kappa_resamples=len(ks))


def table(pairs):
    t = collections.Counter((show(a), show(b)) for a, b in pairs)
    return [dict(first=a, second=b, n=c) for (a, b), c in sorted(t.items())]


def show(v):
    return "+".join(v) if isinstance(v, tuple) else v


def disagreements(first, second, both):
    """Every disagreement: eligibility over all articles, the items over the articles both find eligible."""
    out = []
    for p in sorted(first):
        if code(first[p], "eligibility") != code(second[p], "eligibility"):
            out.append((p, "eligibility"))
    for p in both:
        for item in ITEMS:
            if code(first[p], item) != code(second[p], item):
                out.append((p, item))
    return out


FIELD = {"match_stated": "match", "match_told": "match", "updater_named": "updater", "from": "datasets"}


def decided(first, second, third):
    """The reading after the third reading: per article, a record whose items are the agreed codes or the third
    reading's decisions. Raises if a disagreement has no decision."""
    out = {}
    for p in first:
        a, b = first[p], second[p]
        d = third.get((p, "eligibility"))
        if code(a, "eligibility") == code(b, "eligibility"):
            elig = a["eligibility"]
        elif d is None:
            raise ValueError(f"{p}: eligibility differs and the third reading does not decide it")
        else:
            elig = a["eligibility"] if d["decision"] == "r1" else b["eligibility"] if d["decision"] == "r2" \
                else d["value"]
        if C.base(elig) not in C.ELIGIBLE:
            out[p] = dict(pmcid=p, eligibility=elig)
            continue
        if eligible(a) and eligible(b):
            r = dict(a)
            r["eligibility"] = elig
            for item in ITEMS:
                if code(a, item) == code(b, item):
                    continue
                d = third.get((p, item))
                if d is None:
                    raise ValueError(f"{p}: {item} differs and the third reading does not decide it")
                fields = ("match", "match_implied", "code_match") if item in ("match_stated", "match_told") \
                    else (FIELD.get(item, item),)
                src = a if d["decision"] == "r1" else b if d["decision"] == "r2" else None
                for f in fields:
                    if src is not None:
                        r[f] = src.get(f)
                    elif f in d["value"]:
                        r[f] = d["value"][f]
        else:
            r = dict(a if eligible(a) else b)
            r["eligibility"] = elig
        out[p] = r
    return out


def headline(readings, sample):
    """The headline shares (unit: an eligible article of `sample`), with Wilson intervals."""
    el = [readings[p] for p in sample if eligible(readings[p])]
    n = len(el)
    hm = [r for r in el if set(r.get("organisms") or []) & {"human", "mouse"}]
    rel = lambda r: C.base(r["release_stated"])  # noqa: E731
    can = [r for r in el if told(r) != ("not_stated",)]
    return dict(
        eligible=n,
        not_stated=SM.share(sum(1 for r in el if code(r, "match_stated") == "not stated"), n),
        not_stated_for_some_join=SM.share(sum(1 for r in el if "not_stated" in SM.values(r, "match")), n),
        not_told_even_with_tools_and_code=SM.share(n - len(can), n),
        release_every_input=SM.share(sum(1 for r in el if rel(r) == "all_inputs"), n),
        release_every_input_human_mouse=SM.share(sum(1 for r in hm if rel(r) == "all_inputs"), len(hm)),
        release_or_assembly_nothing=SM.share(sum(1 for r in el if rel(r) == "none"), n),
        release_or_assembly_nothing_human_mouse=SM.share(sum(1 for r in hm if rel(r) == "none"), len(hm)),
        release_any=SM.share(sum(1 for r in el if rel(r) in ("all_inputs", "some_inputs", "output_only")), n),
        symbol_where_told=SM.share(sum(1 for r in can if "symbol" in told(r)), len(can)),
        loss_with_a_number=SM.share(sum(1 for r in el if C.base(r["loss_reported"]) == "count"), n),
    )


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--first", default=S.READINGS, help="the first reading (a table of this package)")
    ap.add_argument("--second", default=SECOND, help="the second reading (a table of this package)")
    ap.add_argument("--third", default=THIRD, help="the third reading of the disagreements (a table of this package)")
    ap.add_argument("--day", default="2026-11-30")
    ap.add_argument("--version", type=int, default=FR.VERSION, help="the frame's version (frame.VERSION)")
    ap.add_argument("--per-year", type=int, default=FR.PILOT_PER_YEAR)
    a = ap.parse_args(argv)
    rec = S.records_root()
    first = {r["pmcid"]: r for r in SF.read_jsonl(a.first)}
    second = {r["pmcid"]: r for r in SF.read_jsonl(a.second)}
    if set(first) != set(second):
        raise SystemExit(f"the readings name different articles: {sorted(set(first) ^ set(second))}")
    faults = {p: f for p, f in ((p, C.faults(r)) for p, r in second.items()) if f}
    third = {(r["pmcid"], r["item"]): r for r in SF.read_jsonl(a.third)}
    with open(os.path.join(rec, f"order_{FR.tag(a.version)}{a.day}.json")) as fh:
        orders = json.load(fh)["orders"]
    pos = {p: (int(y), i) for y, o in orders.items() for i, p in enumerate(o)}
    keep, beyond = SM.sample_of(list(first.values()), pos, a.per_year)
    sample = sorted((r["pmcid"] for r in keep), key=lambda p: pos[p])
    every = sorted(first, key=lambda p: pos[p])
    both = [p for p in every if eligible(first[p]) and eligible(second[p])]
    dis = disagreements(first, second, both)
    unknown = sorted(k for k in third if k not in set(dis))
    if unknown:
        raise SystemExit(f"the third reading decides what the readings agree on: {unknown}")
    after = decided(first, second, third)
    out = dict(codebook_sha256=C.codebook_sha256(), faults_second=faults, articles=len(every), sample=len(sample),
               read_beyond_the_cut=[r["pmcid"] for r in beyond], both_eligible=len(both),
               eligible=dict(first=sum(eligible(first[p]) for p in every),
                             second=sum(eligible(second[p]) for p in every),
                             after=sum(eligible(after[p]) for p in every)))
    items = {}
    for item in ("eligibility", "eligible"):
        pairs = [(code(first[p], item), code(second[p], item)) for p in every]
        items[item] = dict(agreement(pairs), table=table(pairs))
    for item in ITEMS:
        pairs = [(code(first[p], item), code(second[p], item)) for p in both]
        items[item] = dict(agreement(pairs), table=table(pairs))
    out["items"] = items
    verdicts = collections.Counter((it, third[(p, it)]["decision"]) for p, it in dis)
    out["third_reading"] = dict(
        disagreements=len(dis),
        by_item={it: dict(n=sum(1 for _, i in dis if i == it),
                          **{d: verdicts[(it, d)] for d in ("r1", "r2", "neither")})
                 for it in ("eligibility",) + ITEMS},
        codebook_does_not_decide=sum(1 for k in dis if third[k]["codebook_decides"] == "no"),
        sure=dict(collections.Counter(third[k]["sure"] for k in dis)))
    out["headline"] = {
        "sample": dict(first=headline(first, sample), second=headline(second, sample),
                       after=headline(after, sample)),
        "every_article_read": dict(first=headline(first, every), second=headline(second, every),
                                   after=headline(after, every)),
    }
    out["eligible_after"] = sorted((p for p in every if eligible(after[p])), key=lambda p: pos[p])
    with open(os.path.join(rec, "agreement.json"), "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    with open(os.path.join(rec, "agreement_disagreements.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["pmcid", "year", "item", "first", "second", "first_quote", "second_quote", "decision", "value",
                    "codebook_decides", "sure", "why", "amend"])
        for p, it in sorted(dis, key=lambda k: (pos[k[0]], k[1])):
            d = third[(p, it)]
            q = QUOTE[it]
            w.writerow([p, pos[p][0], it, show(code(first[p], it)), show(code(second[p], it)),
                        first[p].get(q, ""), second[p].get(q, ""), d["decision"],
                        json.dumps(d.get("value"), ensure_ascii=False) if d.get("value") is not None else "",
                        d["codebook_decides"], d["sure"], d["why"], d.get("amend", "")])
    print(json.dumps(dict(eligible=out["eligible"], third=out["third_reading"]), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
