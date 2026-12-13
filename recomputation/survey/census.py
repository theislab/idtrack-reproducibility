"""Independent recomputation of the census numbers of the survey group from the stored records, written from
docs/experiments/survey.md (and the definitions it names), not by calling the experiment's code.

Usage: python census.py [--dating stored|mine] [--variant base|ids_only|oldest] [--seed N] [--out file.json] [--keys]
(`--dating mine` reads the re-dating of redate.py; `--keys` adds the packaged references and the arbiter)

Reads (data root, read only): experiments/survey/records/census/{series,stated,readings,lists}.jsonl, its overlap.jsonl
(stored dating) or out/redate.jsonl of the output folder (the re-dating of redate.py), the contents of
experiments/survey/records/census/contents/ (with --keys), experiments/survey/records/universe_2026-11-30.jsonl, and
IDTrack 0.2.0's release dates (trees/v0.2.0/idtrack/default_config/ensembl_release_dates.json).
Writes out/census_<dating>_<variant>.json in the output folder (or --out) and prints its summary.
"""
import argparse
import collections
import gzip
import hashlib
import json
import math
import os
import random
import re
import statistics
import sys

import numpy as np

from common import DATA, out_folder

R = str(DATA)
C = R + "/experiments/survey/records/census"
OUT = str(out_folder("survey") / "out")
os.makedirs(OUT, exist_ok=True)
TARGET = 116
ORGS = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis")
RELEASE_P = {"ensembl_release", "ensembl_gtf", "ensembl_ftp_release", "assembly_dot_release", "gencode_release",
             "gencode_file"}
REFERENCE_P = {"tenx_refdata", "tenx_genome_package", "tenx_genome_vpackage", "tenx_package"}
G37 = re.compile(r"hg19|GRCh37", re.I)


def jl(path):
    out = []
    with open(path) as fh:
        for line in fh:
            try:
                out.append(json.loads(line))
            except json.JSONDecodeError:
                pass
    return out


def last(rows, key):
    d = {}
    for r in rows:
        d[r[key]] = r
    return d


def rdates():
    d = json.load(open(R + "/trees/v0.2.0/idtrack/default_config/ensembl_release_dates.json"))
    return {r["release"]: (r["year"], r["month"]) for r in d["releases"]}


def months(rel, iso, rd):
    if rel not in rd or not iso:
        return None
    y, m = rd[rel]
    return (int(iso[:4]) - y) * 12 + int(iso[5:7]) - m


def fold(acc):
    return "sealed" if int(hashlib.sha256(f"idtrack-fold-2026-11-30:{acc}".encode()).hexdigest()[:8], 16) % 2 else "open"


def load_overlap(which):
    by = {}
    if which == "stored":
        for r in jl(C + "/overlap.jsonl"):
            row = {}
            for k in ("ids", "symbols"):
                if r.get(f"{k}_band"):
                    row[k] = dict(band=r[f"{k}_band"], n=r[f"{k}_n"], counts={int(a): b for a, b in r[f"{k}_counts"].items()},
                                  coding_share=r[f"{k}_coding_share"], best=r[f"{k}_best"])
            by[(r["content"], r["organism"])] = row
    else:
        for r in jl(OUT + "/redate.jsonl"):
            row = {}
            for k in ("ids", "symbols"):
                if k in r and r[k]["band"]:
                    x = r[k]
                    row[k] = dict(band=x["band"], n=x["n"], counts=dict(zip(r["releases"], x["counts"])),
                                  coding_share=x["coding_share"], best=x["best"])
            by[(r["content"], r["organism"])] = row
    return by


def list_band(d, variant):
    ids = set(d["ids"]["band"]) if "ids" in d else set()
    sym = set(d["symbols"]["band"]) if "symbols" in d else set()
    if variant == "ids_only":
        b = ids or sym
    elif ids and sym and ids & sym:
        b = ids & sym
    else:
        b = ids or sym
    return sorted(b)


def is_whole(d):
    k = "ids" if "ids" in d else "symbols"
    c = d[k]["coding_share"] if k in d else None
    return c is not None and c >= 0.9


def is_g37(d):
    return d["organism"] == "homo_sapiens" and "ids" in d and max(d["ids"]["band"]) <= 75


def boot_median(units_values, seed, b=2000):
    """units_values: list of lists (values of one unit). Percentile 95% interval of the median over unit resamples."""
    rng = np.random.default_rng(seed)
    n = len(units_values)
    lens = np.array([len(v) for v in units_values])
    flat = np.concatenate([np.array(v, dtype=float) for v in units_values])
    starts = np.concatenate([[0], np.cumsum(lens)[:-1]])
    meds = []
    for _ in range(b):
        pick = rng.integers(0, n, n)
        idx = np.concatenate([np.arange(starts[i], starts[i] + lens[i]) for i in pick])
        meds.append(np.median(flat[idx]))
    meds = np.sort(meds)
    return float(np.percentile(meds, 2.5)), float(np.percentile(meds, 97.5))


def boot_share(units_k_n, seed, b=2000):
    rng = np.random.default_rng(seed)
    k = np.array([x[0] for x in units_k_n], float)
    n = np.array([x[1] for x in units_k_n], float)
    m = len(k)
    s = []
    for _ in range(b):
        p = rng.integers(0, m, m)
        s.append(k[p].sum() / n[p].sum())
    return float(np.percentile(s, 2.5)), float(np.percentile(s, 97.5))


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return round(p, 4), round(c - h, 4), round(c + h, 4)


def wslope(pairs):
    by = collections.defaultdict(list)
    for y, a in pairs:
        by[y].append(a)
    pts = [(y, statistics.median(v), len(v)) for y, v in by.items()]
    if len({p[0] for p in pts}) < 2:
        return None
    w = sum(p[2] for p in pts)
    mx = sum(x * n for x, _, n in pts) / w
    my = sum(y * n for _, y, n in pts) / w
    return sum(n * (x - mx) * (y - my) for x, y, n in pts) / sum(n * (x - mx) ** 2 for x, _, n in pts)


def classify(st):
    pats = {e["pattern"] for rel in (st.get("releases") or {}).values() for ev in rel.values() for e in ev}
    if pats & RELEASE_P:
        return "states_release"
    if pats & REFERENCE_P:
        return "names_reference"
    return "neither"


def content_key(sha):
    with gzip.open(f"{C}/contents/{sha[:2]}/{sha}.json.gz", "rt") as fh:
        doc = json.load(fh)
    vals = doc.get("ids") or doc.get("symbols") or []
    return hashlib.sha256("\n".join(sorted(vals)).encode()).hexdigest()[:20]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dating", default="stored")
    ap.add_argument("--variant", default="base")  # base | ids_only
    ap.add_argument("--seed", type=int, default=777)
    ap.add_argument("--out", default=None)
    ap.add_argument("--keys", action="store_true", help="compute packaged references and the arbiter (slow)")
    a = ap.parse_args()
    rd = rdates()
    series = last(jl(C + "/series.jsonl"), "accession")
    stated = last(jl(C + "/stated.jsonl"), "accession")
    lists = last(jl(C + "/lists.jsonl"), "list")
    readings = jl(C + "/readings.jsonl")
    ov = load_overlap(a.dating)
    res = {}
    # ---- the frame
    res["universe"] = len(jl(R + "/experiments/survey/records/universe_2026-11-30.jsonl"))
    res["series"] = len(series)
    # ---- statements
    sts = {acc: s for acc, s in stated.items() if acc in series and s.get("stated") is not None}
    cls = {acc: classify(s) for acc, s in sts.items()}
    n = len(sts)
    k_rel = sum(v == "states_release" for v in cls.values())
    k_ref = sum(v == "names_reference" for v in cls.values())
    k_nei = sum(v == "neither" for v in cls.values())
    k_asm = sum(1 for acc, s in sts.items() if cls[acc] == "neither" and s.get("assemblies"))
    res["statements"] = dict(n=n, states_release=(k_rel,) + wilson(k_rel, n), names_reference=(k_ref,) + wilson(k_ref, n),
                             neither=(k_nei,) + wilson(k_nei, n), assembly_only=k_asm)
    # ---- forms by series
    forms = collections.defaultdict(set)
    for l in lists.values():
        if l.get("problem"):
            continue
        f = l.get("form") or ""
        ff = ("ids_and_symbols" if l.get("symbol_column") is not None else "ids_only") if f == "ensembl" else \
            "symbols_only" if f == "symbols" else "another_catalog" if f.startswith("other:") else "unread"
        forms[l["series"]].add(ff)
    so = sum(1 for v in forms.values() if "symbols_only" in v)
    res["forms"] = dict(series_read=len(forms), symbols_only=(so,) + wilson(so, len(forms)),
                        no_gene_ids=sum(1 for v in forms.values() if not v & {"ids_and_symbols", "ids_only"}))
    # ---- datings per list
    dated_all = []
    for r in readings:
        o = ov.get((r.get("content_file"), r.get("organism")))
        if not o or r["series"] not in series:
            continue
        d = dict(o, list=r["list"], series=r["series"], organism=r["organism"], content=r["content_file"])
        if not list_band(d, a.variant):
            continue
        dated_all.append(d)
    whole = [d for d in dated_all if is_whole(d) and not is_g37(d)]
    partial = [d for d in dated_all if not is_whole(d) and not is_g37(d)]
    g37 = [d for d in dated_all if is_g37(d)]
    res["lists"] = dict(read=len(lists), with_overlap_row=len(dated_all), whole=len(whole), partial=len(partial),
                        grch37=len(g37), not_dated=len(lists) - len(dated_all))
    # ---- the lists the overlap step wrote no row for, and those whose row holds no band
    # The dating by overlap writes one row per distinct content and organism whose organism has gene tables; a list is
    # dated when its row has a band. Counted apart: the lists with no row at all (by cause, from the list's own record:
    # unreadable, a catalogue other than Ensembl's, no organism, an organism the overlap records date nothing of), and
    # the lists that have a row in which no id and no symbol is found at any release (no band).
    content_of = {r["list"]: (r.get("content_file"), r.get("organism")) for r in readings}
    dated_orgs = {org for _, org in ov}
    why = collections.Counter()
    row_no_band = 0
    for name, l in lists.items():
        key = content_of.get(name)
        if key in ov:
            row_no_band += int(not list_band(dict(ov[key], organism=key[1]), a.variant))
            continue
        if l.get("problem"):
            why["unreadable"] += 1
        elif (l.get("form") or "").startswith("other:"):
            why[f"another_catalog:{l['form']}"] += 1
        elif not l.get("organism"):
            why["no_organism"] += 1
        elif l["organism"] not in dated_orgs:
            why["organism_without_tables"] += 1
        else:
            why["no_row_otherwise"] += 1
    res["lists"].update(without_overlap_row=sum(why.values()), without_overlap_row_why=dict(why.most_common()),
                        overlap_row_without_band=row_no_band)
    widths = [len(list_band(d, a.variant)) for d in whole]
    spans = [max(list_band(d, a.variant)) - min(list_band(d, a.variant)) + 1 for d in whole]
    res["widths_whole"] = dict(within_two=sum(w <= 2 for w in widths), n=len(widths), wide23=sum(w >= 23 for w in widths),
                               counts=dict(sorted(collections.Counter(widths).items())),
                               span_within_two=sum(s <= 2 for s in spans), max_width=max(widths))
    # ---- series releases
    by = collections.defaultdict(list)
    for d in whole:
        b = list_band(d, a.variant)
        by[(d["series"], d["organism"])].append((min(b), max(b)))
    srel = {}
    for key, spans_ in by.items():
        lo = max(s[0] for s in spans_)
        hi = min(s[1] for s in spans_)
        mixed = lo > hi
        srel[key] = dict(release=None if mixed else hi, oldest=None if mixed else lo, mixed=mixed,
                         release_mixed=max(s[1] for s in spans_) if mixed else None, lists=len(spans_), spans=sorted(set(spans_)))
    res["dated_series"] = len({k[0] for k in srel})
    res["dated_series_organism_rows"] = len(srel)
    res["dated_by_organism"] = dict(collections.Counter(k[1] for k in srel))
    # mixed
    multi = {}
    for (acc, org), r in srel.items():
        if r["lists"] >= 2:
            multi[acc] = r  # one per series (last organism wins, as a dict keyed by series)
    km = sum(1 for r in multi.values() if r["mixed"])
    res["mixed"] = dict(n=len(multi), k=km, share=wilson(km, len(multi)),
                        every_sample=None)
    ev = {acc: r for acc, r in multi.items() if series[acc].get("every_sample")}
    kme = sum(1 for r in ev.values() if r["mixed"])
    res["mixed"]["every_sample"] = dict(n=len(ev), k=kme, share=wilson(kme, len(ev)) if ev else None)
    mixed_pairs = collections.Counter()
    for (acc, org), r in srel.items():
        if r["mixed"]:
            mixed_pairs[(org, tuple(r["spans"]))] += 1
    res["mixed"]["top_band_sets"] = [[k[0], k[1], v] for k, v in mixed_pairs.most_common(10)]
    # ---- ages
    rows = []
    for (acc, org), r in srel.items():
        s = series[acc]
        rel = r["release_mixed"] if r["mixed"] else r["release"]
        if not s.get("pdat") or rel not in rd:
            continue
        sub = ((stated.get(acc) or {}).get("dates") or {}).get("submitted")
        rows.append(dict(series=acc, org=org, year=int(s["pdat"][:4]), subyear=int(sub[:4]) if sub else None,
                         rel=rel, mixed=r["mixed"],
                         age_pub=months(rel, s["pdat"], rd), age_sub=months(rel, sub, rd) if sub else None,
                         age_sub_oldest=months(r["oldest"], sub, rd) if (sub and r["oldest"]) else None,
                         fold=fold(acc)))
    res["age_rows"] = len(rows)

    def med(xs, what, seed=a.seed):
        v = [x[what] for x in xs if x[what] is not None]
        if not v:
            return None
        units = collections.defaultdict(list)
        for x in xs:
            if x[what] is not None:
                units[x["series"]].append(x[what])
        vs = sorted(v)
        lo, hi = boot_median(list(units.values()), seed)
        return dict(n=len(v), median=statistics.median(v), lo=lo, hi=hi, p90=vs[int(0.9 * (len(vs) - 1))],
                    p10=vs[int(0.1 * (len(vs) - 1))], negative=sum(1 for x in v if x < 0))
    res["age_sub"] = med(rows, "age_sub")
    res["age_pub"] = med(rows, "age_pub")
    res["age_sub_from_oldest"] = med(rows, "age_sub_oldest")
    res["age_sub_not_mixed"] = med([x for x in rows if not x["mixed"]], "age_sub")
    res["age_sub_by_half"] = {h: med([x for x in rows if x["fold"] == h], "age_sub") for h in ("open", "sealed")}
    res["age_sub_by_org"] = {o: med([x for x in rows if x["org"] == o], "age_sub") for o in ORGS}
    res["age_sub_by_year"] = {y: med([x for x in rows if x["year"] == y], "age_sub", a.seed + y)
                              for y in sorted({x["year"] for x in rows})}
    res["age_sub_by_subyear"] = {y: (lambda m: m and m["median"])(med([x for x in rows if x["subyear"] == y], "age_sub"))
                                 for y in sorted({x["subyear"] for x in rows if x["subyear"]})}
    pairs = [(x["year"], x["age_sub"]) for x in rows if x["age_sub"] is not None]
    slope = wslope(pairs)
    units = collections.defaultdict(list)
    for x in rows:
        if x["age_sub"] is not None:
            units[x["series"]].append((x["year"], x["age_sub"]))
    ul = list(units.values())
    rng = np.random.default_rng(a.seed)
    bs = []
    for _ in range(2000):
        p = rng.integers(0, len(ul), len(ul))
        bs.append(wslope([q for i in p for q in ul[i]]))
    res["growth"] = dict(slope=slope, lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)))
    # unweighted (each year equal) and by submission year, as sensitivities
    by_y = collections.defaultdict(list)
    for y, v in pairs:
        by_y[y].append(v)
    xs = sorted(by_y)
    res["growth_unweighted_years"] = float(np.polyfit(xs, [statistics.median(by_y[y]) for y in xs], 1)[0])
    xs15 = [y for y in xs if y >= 2019]
    res["growth_2019_on_unweighted"] = float(np.polyfit(xs15, [statistics.median(by_y[y]) for y in xs15], 1)[0])
    res["year_counts"] = {y: len(by_y[y]) for y in xs}
    # vendor lag (packages' dates against the first public date, as documented; and against submission)
    vend_rel = {"homo_sapiens": {84, 82, 93, 87, 98, 110}, "mus_musculus": {84, 93, 98, 110}}
    vdates = [("2016-11-16", "1.2.0"), ("2018-02-07", "2.1.0"), ("2018-11-19", "3.0.0"), ("2019-07-24", "3.1.0"),
              ("2020-07-07", "2020-A"), ("2024-03-13", "2024-A")]
    vrel = {"1.2.0": {"homo_sapiens": 84, "mus_musculus": 84}, "2.1.0": {"mus_musculus": 84, "homo_sapiens": 82},
            "3.0.0": {"homo_sapiens": 93, "mus_musculus": 93}, "3.1.0": {"homo_sapiens": 93, "mus_musculus": 93},
            "2020-A": {"homo_sapiens": 98, "mus_musculus": 98}, "2024-A": {"homo_sapiens": 110, "mus_musculus": 110}}
    for basis in ("pub", "sub"):
        hm = []
        for x in rows:
            day = series[x["series"]]["pdat"] if basis == "pub" else ((stated.get(x["series"]) or {}).get("dates") or {}).get("submitted")
            if not day:
                continue
            newest = [p for d, p in vdates if d <= day]
            if not newest:
                continue
            nr = vrel[newest[-1]].get(x["org"])
            if nr is None:
                continue
            hm.append(dict(x, at_new=(x["rel"] == nr), at_vendor=x["rel"] in vend_rel.get(x["org"], set())))
        nv = sum(1 for x in hm if not x["at_vendor"])
        res[f"vendor_lag_{basis}"] = dict(n=len(hm), not_vendor=(nv,) + wilson(nv, len(hm)),
                                          age_at_newest=med([x for x in hm if x["at_new"]], "age_sub"),
                                          at_newest=sum(1 for x in hm if x["at_new"]))
    # ---- validation against stated releases (whole, non-GRCh37 lists)
    checks = []
    for d in whole:
        st = stated.get(d["series"]) or {}
        if not st.get("stated"):
            continue
        rel = (st.get("releases") or {})
        rel = rel.get(d["organism"]) or rel.get("_unknown") or {}
        band = list_band(d, a.variant)
        for r, ev in rel.items():
            r = int(r)
            if r > TARGET:
                continue
            g = any(G37.search(e["text"]) for e in ev)
            held = (min(band) <= r <= max(band)) or (g and min(band) <= 75 <= max(band))
            ids = d.get("ids")
            checks.append(dict(series=d["series"], list=d["list"], stated=r, held=held, width=len(band), lo=min(band),
                               hi=max(band), content=d["content"], org=d["organism"],
                               miss_at_stated=(ids["n"] - ids["counts"].get(r, 0)) if ids else None,
                               miss_at_best=(ids["n"] - ids["counts"].get(ids["best"], 0)) if ids else None,
                               n_ids=ids["n"] if ids else None, fold=fold(d["series"])))
    k = sum(c["held"] for c in checks)
    units = collections.defaultdict(lambda: [0, 0])
    for c in checks:
        units[c["series"]][0] += c["held"]
        units[c["series"]][1] += 1
    lo, hi = boot_share(list(units.values()), a.seed)
    res["validation"] = dict(k=k, n=len(checks), share=round(k / len(checks), 4), lo=lo, hi=hi, series=len(units),
                             within_two=sum(1 for c in checks if c["held"] and c["width"] <= 2))
    for h in ("open", "sealed"):
        cs = [c for c in checks if c["fold"] == h]
        res["validation"][h] = (sum(c["held"] for c in cs), len(cs))
    bs = collections.defaultdict(list)
    for c in checks:
        bs[(c["series"], c["stated"])].append(c["held"])
    kc = sum(1 for v in bs.values() if not all(v))
    res["contradicted"] = dict(k=kc, n=len(bs), share=wilson(kc, len(bs)), series=len({s for s, _ in bs}))
    # how strong is the evidence in contradicted lists: ids missing at the stated release
    miss = [c for c in checks if not c["held"] and c["miss_at_stated"] is not None]
    mm = sorted(c["miss_at_stated"] - c["miss_at_best"] for c in miss)
    res["contradicted_strength"] = dict(lists=len(miss), excess_missing_median=statistics.median(mm) if mm else None,
                                        q10=mm[int(0.1 * (len(mm) - 1))] if mm else None,
                                        q90=mm[int(0.9 * (len(mm) - 1))] if mm else None,
                                        under_20=sum(1 for x in mm if x < 20), under_100=sum(1 for x in mm if x < 100),
                                        share_missing_median=statistics.median(
                                            [(c["miss_at_stated"] - c["miss_at_best"]) / c["n_ids"] for c in miss]) if miss else None)
    case = [c for c in checks if c["series"] == "GSE163218"]
    res["case_GSE163218"] = case
    if case and mm:
        x = case[0]["miss_at_stated"] - case[0]["miss_at_best"]
        res["case_GSE163218_rank"] = dict(excess=x, rank_share_below=sum(1 for v in mm if v < x) / len(mm))
    # stated release minus band: direction
    res["contradicted_direction"] = dict(stated_newer=sum(1 for c in checks if not c["held"] and c["stated"] > c["hi"]),
                                         stated_older=sum(1 for c in checks if not c["held"] and c["stated"] < c["lo"]))
    if a.keys:
        keyof = {}
        for sha in {d["content"] for d in whole}:
            keyof[sha] = content_key(sha)
        key_series = collections.defaultdict(set)
        for d in whole:
            key_series[keyof[d["content"]]].add(d["series"])
        shared = {k for k, s in key_series.items() if len(s) >= 3}
        pk = {d["series"] for d in whole if keyof[d["content"]] in shared}
        ds = {k[0] for k in srel}
        res["packaged"] = dict(keys=len(shared), series=len(pk & ds), of=len(ds), share=wilson(len(pk & ds), len(ds)))
        cm = [c for c in checks if not c["held"]]
        res["arbiter"] = dict(contradicted_lists=len(cm), packaged=sum(1 for c in cm if keyof[c["content"]] in shared))
    out = a.out or f"{OUT}/census_{a.dating}_{a.variant}.json"
    json.dump(res, open(out, "w"), indent=1, default=str)
    print(json.dumps({k: v for k, v in res.items() if k not in ("age_sub_by_year", "case_GSE163218")}, default=str)[:6000])


if __name__ == "__main__":
    sys.exit(main())
