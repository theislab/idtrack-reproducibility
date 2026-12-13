"""survey.idtrack_check_held recomputed: IDTrack 0.2.0's dating of the census's whole lists (by overlap's wholeness),
against the stated releases, on the sealed half (seen units left out), the open half and both; and how IDTrack's band
compares with the band by overlap, list by list.

Usage: python idt_check.py
Reads (data root): experiments/survey/records/census/{series,stated,overlap,readings}.jsonl and IDTrack 0.2.0's stored
datings experiments/survey/records/census/datings/idtrack-0.2.0/<organism>_0of1.jsonl; (repository)
src/idtrack_reproducibility/experiments/seen.tsv (the seen units of the survey).
Writes nothing; prints the counts, shares and bootstrap intervals by half, with and without the symbols' band.
"""
import collections
import hashlib
import json
import re
import sys

import numpy as np

from common import DATA, REPO

R = str(DATA)
C = R + "/experiments/survey/records/census"
REPO = str(REPO)
G37 = re.compile(r"hg19|GRCh37", re.I)
ORGS = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis")


def jl(p):
    out = []
    for line in open(p):
        try:
            out.append(json.loads(line))
        except json.JSONDecodeError:
            pass
    return out


def fold(acc):
    return "sealed" if int(hashlib.sha256(f"idtrack-fold-2026-11-30:{acc}".encode()).hexdigest()[:8], 16) % 2 else "open"


def band(d, ids_only=False):
    i = set(d.get("ids_band") or [])
    s = set(d.get("symbols_band") or [])
    if ids_only:
        return sorted(i or s)
    return sorted(i & s) if (i and s and i & s) else sorted(i or s)


def main():
    seen = {l.split("\t")[1] for l in open(REPO + "/src/idtrack_reproducibility/experiments/seen.tsv")
            if l.startswith("survey\t")}
    series = {r["accession"]: r for r in jl(C + "/series.jsonl")}
    stated = {r["accession"]: r for r in jl(C + "/stated.jsonl")}
    ov = {(r["content"], r["organism"]): r for r in jl(C + "/overlap.jsonl")}
    readings = jl(C + "/readings.jsonl")
    whole = set()
    ovband = {}
    for r in readings:
        o = ov.get((r.get("content_file"), r.get("organism")))
        if not o or r["series"] not in series:
            continue
        k = "ids" if o.get("ids_band") else "symbols"
        c = o.get(f"{k}_coding_share")
        g37 = r["organism"] == "homo_sapiens" and o.get("ids_band") and max(o["ids_band"]) <= 75
        b = band(o)
        if b and c is not None and c >= 0.9 and not g37:
            whole.add(r["list"])
            ovband[r["list"]] = b
    idt = {}
    for org in ORGS:
        for d in jl(f"{C}/datings/idtrack-0.2.0/{org}_0of1.jsonl"):
            idt[d["list"]] = d
    idt = [d for d in idt.values() if d["series"] in series and d["list"] in whole]
    print("idtrack whole lists", len(idt), "versions", collections.Counter((d.get("idtrack"), d.get("idtrack_commit")) for d in idt))
    res = {}
    for ids_only in (False, True):
        checks = []
        same = diff = 0
        for d in idt:
            b = band(d, ids_only)
            if not b:
                continue
            ob = ovband.get(d["list"])
            if ob is not None:
                if (min(ob), max(ob)) == (min(b), max(b)):
                    same += 1
                else:
                    diff += 1
            st = stated.get(d["series"]) or {}
            if not st.get("stated"):
                continue
            rel = st.get("releases") or {}
            rel = rel.get(d["organism"]) or rel.get("_unknown") or {}
            for r, ev in rel.items():
                r = int(r)
                if r > 116:
                    continue
                g = any(G37.search(e["text"]) for e in ev)
                held = min(b) <= r <= max(b) or (g and min(b) <= 75 <= max(b))
                checks.append((d["series"], held, max(b) - min(b) + 1))
        out = {}
        for h in ("open", "sealed", "both"):
            if h == "open":
                cs = [c for c in checks if fold(c[0]) == "open"]
            elif h == "sealed":
                cs = [c for c in checks if fold(c[0]) == "sealed" and c[0] not in seen]
            else:
                cs = [c for c in checks if fold(c[0]) == "open" or c[0] not in seen]
            k = sum(c[1] for c in cs)
            u = collections.defaultdict(lambda: [0, 0])
            for c in cs:
                u[c[0]][0] += c[1]
                u[c[0]][1] += 1
            arr = np.array(list(u.values()), float)
            rng = np.random.default_rng(31337)
            bs = []
            for _ in range(2000):
                p = rng.integers(0, len(arr), len(arr))
                bs.append(arr[p, 0].sum() / arr[p, 1].sum())
            within = sum(1 for c in cs if c[1] and c[2] <= 2)
            out[h] = dict(k=k, n=len(cs), share=round(k / len(cs), 4), lo=round(float(np.percentile(bs, 2.5)), 4),
                          hi=round(float(np.percentile(bs, 97.5)), 4), series=len(u), held_within_two=within)
        res["ids_only" if ids_only else "base"] = dict(halves=out, same_band_as_overlap=same, differs=diff)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    sys.exit(main())
