"""Recompute the keys of the experiment `authority_record` (the symbols task, human) from the lines, the stored routes'
and IDTrack's answers, and the committee's current file; nothing of the benchmark's package is imported.

It checks the stored fold against the salted hash of each unit, rebuilds the committee's updater and exact matching
(human) and compares them with the stored routes, then scores every route by its own outcome rule and prints and stores
the weighted shares per cell and half with a bootstrap over units (2,000 draws, seeds 1 and 2), and the paired
difference of IDTrack and the committee's updater.

Usage: python authority_recompute.py [<organism>]   (default homo_sapiens; in the group's output folder; run.py's step)

Reads, from the data root (common.DATA): experiments/authority_record/lines/symbols_<organism>.tsv.gz,
routes/symbols_<organism>.tsv.gz, answers/symbols_<organism>_idtrack-0.2.0.tsv.gz;
truth/homo_sapiens/hgnc/hgnc_complete_set.txt; truth/homo_sapiens/gtf/genes_116.tsv.gz. From the repository
(common.REPO): src/idtrack_reproducibility/experiments/seen.tsv (the declared list of seen units).
Writes part_connected_authority/out/authority_recomputed_<organism>.json in the output folder
(common.out_folder("tools")).
"""
import collections
import csv
import gzip
import hashlib
import json
import sys

import numpy as np

from common import DATA, REPO, out_folder

csv.field_size_limit(1 << 30)
D = str(DATA)
A = D + "/experiments/authority_record"
REPO = str(REPO)
OUT = str(out_folder("tools") / "part_connected_authority" / "out")
(out_folder("tools") / "part_connected_authority" / "out").mkdir(parents=True, exist_ok=True)
SALT = "idtrack-fold-2026-11-30:"
ORG = sys.argv[1] if len(sys.argv) > 1 else "homo_sapiens"


def fold(unit):
    return "sealed" if int(hashlib.sha256((SALT + unit).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"


def rd(path):
    with gzip.open(path, "rt") as fh:
        head = next(fh).rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(head, line.rstrip("\n").split("\t")))


seen = {r["unit"] for r in csv.DictReader(open(REPO + "/src/idtrack_reproducibility/experiments/seen.tsv"), delimiter="\t")
        if r["experiment"] == "authority_record"}

lines = {r["qid"]: r for r in rd(f"{A}/lines/symbols_{ORG}.tsv.gz")}
print("lines", len(lines))
# 1. the fold, recomputed from the unit
bad_fold = [q for q, r in lines.items() if fold(r["unit"]) != r["fold"]]
print("lines whose stored fold differs from sha256 of the unit:", len(bad_fold))
# a unit in both halves?
uf = collections.defaultdict(set)
for r in lines.values():
    uf[r["unit"]].add(r["fold"])
print("units in two halves:", sum(1 for v in uf.values() if len(v) > 1), "of", len(uf))

routes = collections.defaultdict(dict)
for r in rd(f"{A}/routes/symbols_{ORG}.tsv.gz"):
    routes[r["qid"]][r["route"]] = set(filter(None, r["targets"].split(",")))
ans_meta = {}
for r in rd(f"{A}/answers/symbols_{ORG}_idtrack-0.2.0.tsv.gz"):
    routes[r["qid"]][r["route"]] = set(filter(None, r["targets"].split(",")))
    ans_meta[(r["qid"], r["route"])] = r

# 2. this script's own updater and exact_symbol (human only), from the committee's current file and the target GTF
if ORG == "homo_sapiens":
    approved, prev, alias = {}, collections.defaultdict(set), collections.defaultdict(set)

    def multi(v):
        v = (v or "").strip().strip('"')
        return [x for x in v.split("|") if x] if v else []
    with open(D + "/truth/homo_sapiens/hgnc/hgnc_complete_set.txt", encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g = (r.get("ensembl_gene_id") or "").strip().strip('"')
            approved[r["symbol"].strip().strip('"')] = g
            for p in multi(r.get("prev_symbol")):
                prev[p].add(g)
            for p in multi(r.get("alias_symbol")):
                alias[p].add(g)

    def my_updater(s):
        if s in approved:
            return {approved[s]} - {""}
        for t in (prev, alias):
            v = t.get(s)
            if v:
                return (set(v) - {""}) if len(v) == 1 else set()
        return set()
    name116 = collections.defaultdict(set)
    genes116 = set()
    with gzip.open(D + "/truth/homo_sapiens/gtf/genes_116.tsv.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            genes116.add(r["gene_id"])
            if r["gene_name"]:
                name116[r["gene_name"]].add(r["gene_id"])
    du = de = 0
    ex_u = []
    for q, ln in lines.items():
        s = ln["identifier"]
        if my_updater(s) != routes[q].get("updater", set()):
            du += 1
            if len(ex_u) < 5:
                ex_u.append((q, sorted(my_updater(s)), sorted(routes[q].get("updater", set()))))
        if name116.get(s, set()) != routes[q].get("exact_symbol", set()):
            de += 1
    print("lines where the rebuilt updater differs from the stored route:", du, ex_u)
    print("lines where the rebuilt exact_symbol differs from the stored route:", de)
    tr_not = sum(1 for ln in lines.values() if ln["truth"] and ln["truth"] not in genes116)
    print("lines whose truth gene is not a gene of the target GTF:", tr_not)


def outcome(answer, truth):
    if not truth:
        return "answered" if answer else "unanswered"
    if not answer:
        return "lost"
    if truth in answer:
        return "right" if len(answer) == 1 else "tie_right"
    return "wrong"


ROUTES = ["exact_symbol", "updater", "release_aware", "idtrack_recorded", "idtrack_inferred"]
rows = []
for q, ln in lines.items():
    upd = bool(routes[q].get("updater"))
    for rt in ROUTES:
        if rt not in routes[q]:
            continue
        o = outcome(routes[q][rt], ln["truth"])
        rows.append((q, rt, o, ln["unit"], float(ln["weight"] or 1), ln["stratum"], ln["fold"], ln["date_source"], upd,
                     ln["date"]))


def boot(sel, num, B=2000, seed=1):
    """weighted share of num over sel rows; cluster bootstrap over units"""
    by = collections.defaultdict(lambda: [0.0, 0.0])
    for r in sel:
        c = by[r[3]]
        c[0] += r[4] * num(r)
        c[1] += r[4]
    m = np.array(list(by.values()))
    est = m[:, 0].sum() / m[:, 1].sum()
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(m), size=(B, len(m)))
    v = m[idx, 0].sum(1) / m[idx, 1].sum(1)
    return est, float(np.quantile(v, 0.025)), float(np.quantile(v, 0.975)), len(m)


SC = ("right", "tie_right", "wrong", "lost")
res = {}


def cell(name, pred, half):
    out = {}
    for rt in ROUTES:
        sel = [r for r in rows if r[1] == rt and r[2] in SC and pred(r) and
               ((half == "open" and r[6] == "open") or (half == "sealed" and r[6] == "sealed" and r[3] not in seen) or
                (half == "both" and (r[6] == "open" or r[3] not in seen)))]
        if not sel:
            continue
        d = dict(lines=len(sel))
        for o in SC:
            e1 = boot(sel, lambda r, o=o: float(r[2] == o), seed=1)
            e2 = boot(sel, lambda r, o=o: float(r[2] == o), seed=2)
            d[o] = [round(e1[0], 6), round(e1[1], 6), round(e1[2], 6), round(e2[1], 6), round(e2[2], 6)]
            d["units"] = e1[3]
        out[rt] = d
    res[f"{name}|{half}"] = out
    return out


def knows(r):
    return r[5] == "changed" and r[8]


def one_db(r):
    return r[5] == "changed" and r[7] == "ncbi_bioc" and not r[8]


for half in ("sealed", "open", "both"):
    for name, pred in (("committee_knows", knows), ("one_database", one_db), ("changed", lambda r: r[5] == "changed"),
                       ("knows_hgnc_archive", lambda r: knows(r) and r[7] == "hgnc_archive"),
                       ("knows_ncbi_bioc", lambda r: knows(r) and r[7] == "ncbi_bioc")):
        c = cell(name, pred, half)
        for rt, d in c.items():
            print(half, name, rt, "lines", d["lines"], "units", d["units"], "right", d["right"], "wrong", d["wrong"],
                  "tie", d["tie_right"][0], "lost", d["lost"][0])

# paired difference: idtrack_inferred minus updater on committee_knows lines
by_q = collections.defaultdict(dict)
for r in rows:
    if r[2] in SC and knows(r):
        by_q[r[0]][r[1]] = r
for half in ("sealed", "open"):
    pairs = [(v["idtrack_inferred"], v["updater"]) for v in by_q.values() if "idtrack_inferred" in v and "updater" in v
             and v["updater"][6] == half and (half == "open" or v["updater"][3] not in seen)]
    sel = [(a[0], None, None, a[3], a[4], float(a[2] == "right") - float(b[2] == "right")) for a, b in pairs]
    e1 = boot(sel, lambda r: r[5], seed=1)
    e2 = boot(sel, lambda r: r[5], seed=2)
    res[f"paired_knows|{half}"] = dict(lines=len(sel), units=e1[3], diff=[e1[0], e1[1], e1[2], e2[1], e2[2]],
                                       only_idtrack=sum(1 for a, b in pairs if a[2] == "right" and b[2] != "right"),
                                       only_updater=sum(1 for a, b in pairs if b[2] == "right" and a[2] != "right"))
    print(half, "paired idtrack_inferred - updater (committee_knows):", res[f"paired_knows|{half}"])

# lines per unit on the sealed committee_knows cell, and unit-level share (each unit one vote)
sel = [r for r in rows if r[1] == "idtrack_inferred" and r[2] in SC and knows(r) and r[6] == "sealed" and r[3] not in seen]
per = collections.defaultdict(list)
for r in sel:
    per[r[3]].append(float(r[2] == "right"))
n = np.array([len(v) for v in per.values()])
print("sealed committee_knows: lines per unit: mean %.2f median %d max %d; unit-level mean of right %.4f; units always right %.4f" % (
    n.mean(), np.median(n), n.max(), np.mean([np.mean(v) for v in per.values()]), np.mean([min(v) == 1 for v in per.values()])))
# distinct symbols
syms = {lines[r[0]]["identifier"] for r in sel}
print("distinct symbols among them:", len(syms), "lines", len(sel))
# by dedup symbol-unit (one line per symbol and unit: the latest date)
last = {}
for r in sel:
    k = (lines[r[0]]["identifier"], r[3])
    if k not in last or r[9] > last[k][9]:
        last[k] = r
print("dedup (symbol, unit), latest date: n", len(last), "right share %.4f" % np.mean([v[2] == "right" for v in last.values()]))
for rt in ("updater", "exact_symbol", "release_aware", "idtrack_recorded"):
    s2 = [r for r in rows if r[1] == rt and r[2] in SC and knows(r) and r[6] == "sealed" and r[3] not in seen]
    l2 = {}
    for r in s2:
        k = (lines[r[0]]["identifier"], r[3])
        if k not in l2 or r[9] > l2[k][9]:
            l2[k] = r
    print("  dedup", rt, len(l2), "right %.4f wrong %.4f" % (np.mean([v[2] == "right" for v in l2.values()]), np.mean([v[2] == "wrong" for v in l2.values()])))
print("  dedup idtrack_inferred wrong %.4f" % np.mean([v[2] == "wrong" for v in last.values()]))

# truth-none and unscored classes among changed sealed lines
c = collections.Counter()
for r in rows:
    if r[1] == "idtrack_inferred" and r[5] == "changed" and r[6] == "sealed" and r[3] not in seen:
        c[(lines[r[0]]["truth_cls"], r[2])] += 1
print("sealed changed lines of idtrack_inferred by truth class and outcome:")
for k, v in sorted(c.items()):
    print("   ", k, v)
# refusals / statuses among lost lines on committee_knows sealed
c = collections.Counter()
for r in sel:
    if r[2] != "right":
        m = ans_meta[(r[0], "idtrack_inferred")]
        c[(r[2], m["status"], m["match"])] += 1
print("sealed committee_knows, idtrack_inferred not right, by outcome, status, match:")
for k, v in c.most_common(25):
    print("   ", k, v)
json.dump(res, open(f"{OUT}/authority_recomputed_{ORG}.json", "w"), indent=1)
