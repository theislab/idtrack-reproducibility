"""Recompute results/paper/halves.tsv from the open and sealed tables, by code of its own (not the repository's reader).
For each compared row of stated.tsv (kind accuracy or contest, format held): read [estimate, low, high, units] for the
open half from the published twin, and for sealed and both from the sealed twin; Wilson where a share has no spread;
difference sealed - open by MOVER (Newcombe/Zou-Donner), as the docs state; compare with the committed halves.tsv.

Usage: python halves_recompute.py   (reads the repository's results/paper/ and results/experiments/; writes
halves_mine.tsv into the output folder)"""
import csv, json, math, sys, os, re

from common import REPO, out_folder

OUT = out_folder("fold")
LABEL = "0.2.0"
rows = list(csv.DictReader(open(f"{REPO}/results/paper/stated.tsv"), delimiter="\t"))
comp = [r for r in rows if r["kind"] in ("accuracy", "contest") and json.loads(r["format"]).get("kind") == "held"]
committed = {r["key"]: r for r in csv.DictReader(open(f"{REPO}/results/paper/halves.tsv"), delimiter="\t")}

def pair_of(f):
    if f.startswith("results/experiments/sealed/"):
        exp, _, rel = f[len("results/experiments/sealed/"):].partition("/")
        for ext in (".tsv", ".json"):
            if rel.endswith("_sealed" + ext):
                rel = rel[: -len("_sealed" + ext)] + ext
        return f"results/experiments/{exp}/{rel}"
    return f

def wilson(k, n, z=1.959963984540054):
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h

def match(cell, want):
    if isinstance(want, dict):
        if "not" in want:
            v = want["not"]; v = v if isinstance(v, list) else [v]
            return cell not in [str(x) for x in v]
        if "prefix" in want: return cell.startswith(want["prefix"])
        try: x = float(cell)
        except ValueError: return False
        ok = True
        for k, v in want.items():
            ok &= {"at_least": x >= v, "at_most": x <= v, "above": x > v, "below": x < v}[k]
        return ok
    if isinstance(want, list): return cell in [str(x) for x in want]
    return cell == str(want)

_cache = {}
def table(path):
    if path not in _cache:
        with open(path, newline="") as fh:
            _cache[path] = list(csv.DictReader(fh, delimiter="\t"))
    return _cache[path]

def num(x):
    if x is None or x == "": return None
    return float(x)

def read(file, filt, columns, half):
    file = file.replace("{label}", LABEL)
    full = f"{REPO}/{file}"
    if not os.path.exists(full): return ("nofile", file)
    if file.endswith(".json"):
        doc = json.load(open(full))
        out = []
        for p in filt["keys"][:4]:
            node = doc
            for s in p:
                s = s.replace("_sealed", "_" + half) if isinstance(s, str) and s.endswith("_sealed") else s
                node = node[s]
            out.append(node)
        return [num(x) if not isinstance(x, (int, float)) else x for x in out]
    where = {k: (v.replace("{label}", LABEL) if isinstance(v, str) else v) for k, v in filt.get("where", {}).items()}
    hc = next(c for c in ("fold", "half", "scope") if c in where and str(where[c]).split("_")[0] in ("open", "sealed", "both"))
    was = str(where[hc]); where[hc] = half + was[len(was.split("_")[0]):]
    sel = [r for r in table(full) if all(k in r and match(r[k], v) for k, v in where.items())]
    if len(sel) != 1: return ("rows", len(sel))
    def part(row, c):
        if c.endswith(":low") or c.endswith(":high"):
            cell = row[c.rsplit(":", 1)[0]].strip()
            if cell == "": return None
            cell = cell.strip("()[] ")
            if "," in cell: a, b = cell.split(",")
            else:
                m = re.match(r"^(-?[0-9.eE+]+?)-(-?[0-9.eE+-]+)$", cell); a, b = m.group(1), m.group(2)
            return float(a if c.endswith(":low") else b)
        return num(row[c])
    vals = [part(sel[0], c) for c in columns[:4]]
    if filt.get("turned"):
        vals = [-vals[0] if vals[0] is not None else None, -vals[2] if vals[2] is not None else None,
                -vals[1] if vals[1] is not None else None, vals[3]]
    return vals

def mover(s, o):
    d = s[0] - o[0]
    return d, d - math.sqrt((s[0] - s[1]) ** 2 + (o[2] - o[0]) ** 2), d + math.sqrt((s[2] - s[0]) ** 2 + (o[0] - o[1]) ** 2)

out = []
for r in sorted(comp, key=lambda r: r["key"]):
    filt = json.loads(r["filter"]) if r["filter"] else {}
    cols = json.loads(r["column"]) if r["column"].startswith("[") else [r["column"]]
    share = json.loads(r["format"]).get("inner", {}).get("kind") == "percent"
    qualified = any(c in filt.get("where", {}) and "_" in str(filt["where"][c]) for c in ("fold", "half", "scope"))
    got = {}
    for h, f in (("open", pair_of(r["file"])), ("both", r["file"]), ("sealed", r["file"])):
        if qualified and h != "sealed": got[h] = None; continue
        v = read(f, filt, cols, h)
        if isinstance(v, tuple): got[h] = None; continue
        if v[0] is None: got[h] = [None, None, None, v[3]]; continue
        if share and v[0] in (0, 1) and v[1] == v[2] == v[0] and v[3] and v[3] >= 1:
            lo, hi = wilson(round(v[0] * v[3]), int(v[3])); v = [v[0], lo, hi, v[3]]
        got[h] = v
    rec = {"key": r["key"]}
    for h in ("open", "both", "sealed"):
        for i, n in enumerate(("estimate", "low", "high", "units")):
            rec[f"{h}_{n}"] = got[h][i] if got[h] else None
    o, s = got["open"], got["sealed"]
    if o and s and o[0] is not None and s[0] is not None and min(o[3], s[3]) >= 30:
        d, lo, hi = mover(s, o); rec.update(difference=d, difference_low=lo, difference_high=hi, differs=int(lo > 0 or hi < 0))
    else:
        rec.update(difference=None, difference_low=None, difference_high=None, differs=None)
    c = committed.get(r["key"])
    bad = []
    for k, v in rec.items():
        if k == "key": continue
        cv = c[k] if c else None
        if (v is None) != (cv in (None, "")): bad.append(k); continue
        if v is None: continue
        if abs(float(cv) - v) > 1.5e-6: bad.append(k)
    rec["agrees"] = "yes" if not bad else "no:" + ",".join(bad)
    out.append(rec)

cols_out = list(out[0].keys())
w = csv.DictWriter(open(OUT / "halves_mine.tsv", "w"), fieldnames=cols_out, delimiter="\t", lineterminator="\n")
w.writeheader(); [w.writerow({k: ("" if v is None else v) for k, v in r.items()}) for r in out]
n = len(out); comp_rows = [r for r in out if r["differs"] is not None]
print("rows", n, "compared", len(comp_rows), "differ", sum(r["differs"] for r in comp_rows), "expected", 0.05 * len(comp_rows))
print("disagree", [(r["key"], r["agrees"]) for r in out if r["agrees"] != "yes"])
