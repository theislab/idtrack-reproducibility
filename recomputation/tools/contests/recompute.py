"""Recompute the four situations of Fig. 4g (human) and the contest of keys against shared identifiers of the
experiment `contests`, from the reference's statements (line by line), the truths' own files and the fold's salt.

Written from the words of docs/experiments/contests.md; nothing of the benchmark's package is imported. The classes
are read from the reference's statements alone; the three truths (the committees' table, the sequence truth, the
molecules of the recount) are read from their own files; the half of a unit comes from the salted hash, the seen units
from the repository's list. Each cell is counted per relation and half with Wilson's interval and a bootstrap over the
fold's units (two seeds) and over lineages; besides the classes as worded it scores a few variants of a class or a
truth (the document's words read strictly, the table's own region column, other sets of libraries).

Usage: python recompute.py   (in the group's output folder; run.py's step)

Reads, from the data root (common.DATA): experiments/contests/0.2.0/reference/homo_sapiens.tsv.gz;
experiments/sequence/products/full/homo_sapiens/{queries,sequence}.tsv.gz and answers_0.2.0.jsonl.gz;
experiments/authority_record/tables/ensembl_ids_homo_sapiens.tsv.gz; experiments/recount/truth/<library>/exon50/
<read>_116/classes.tsv; truth/homo_sapiens/gtf/genes_<release>.tsv.gz and truth/homo_sapiens/exceptions/<release>.tsv.
From the repository (common.REPO): src/idtrack_reproducibility/experiments/seen.tsv.
Writes, in part_contests/out/ of the output folder (common.out_folder("tools")): cells.tsv (one row per contest,
relation, half), units_<contest>.tsv (every class member with its truth, unit, half, seen, verdict), keys_shared.tsv
and idtrack_answers_inferred.json.
"""
import csv
import gzip
import hashlib
import json
import math
import os
import sys
from collections import Counter, defaultdict

import numpy as np

from common import DATA, REPO, out_folder

csv.field_size_limit(1 << 30)
ROOT = str(DATA)
EXP = ROOT + "/experiments"
REPO = str(REPO)
OUT = str(out_folder("tools") / "part_contests" / "out")
os.makedirs(OUT, exist_ok=True)
ORG = "homo_sapiens"
TARGET = 116
SALT = "idtrack-fold-2026-11-30:"
FRESH = ("10k_PBMC_3p_nextgem_Chromium_X", "5k_pbmc_v3", "pbmc_10k_protein_v3", "5k_pbmc_protein_v3_nextgem")
Z = 1.959963984540054


def fold(unit):
    return "sealed" if int(hashlib.sha256((SALT + unit).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"


def rows(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def stable(g):
    h, _, t = g.rpartition(".")
    return h if h and t.isdigit() else g


def wilson(k, n):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + Z * Z / n
    c = (p + Z * Z / (2 * n)) / d
    h = Z * math.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def boot(pairs, seed, reps=10000):
    """Percentile 95 % interval of right/judged, resampling clusters; pairs = [(cluster, right)]."""
    by = defaultdict(lambda: [0, 0])
    for c, r in pairs:
        by[c][0] += 1
        by[c][1] += int(r)
    m = np.array(list(by.values()), dtype=float)
    if len(m) == 0:
        return float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(m), size=(reps, len(m)))
    s = m[idx].sum(axis=1)
    sh = s[:, 1] / s[:, 0]
    return float(np.percentile(sh, 2.5)), float(np.percentile(sh, 97.5))


def split(s):
    return [x for x in s.split(";") if x] if s else []


def pairs_of(s):
    out = {}
    for x in split(s):
        k, _, v = x.rpartition(":")
        out[k] = v
    return out


# ---- the seen list ----
seen = defaultdict(set)
for r in rows(REPO + "/src/idtrack_reproducibility/experiments/seen.tsv"):
    seen[r["experiment"]].add(r["unit"])

# ---- the reference ----
print("reading the reference", flush=True)
ref = []
with gzip.open(f"{EXP}/contests/0.2.0/reference/{ORG}.tsv.gz", "rt", newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        u = dict(set=r["set"], gene_id=r["gene_id"], read=int(r["read"]), target=int(r["target"]), relation=r["relation"],
                 own=r["own_listed"] == "1", record=split(r["record"]), content=split(r["content"]),
                 place=split(r["place"]), keys=split(r["keys"]), votes={k: int(v) for k, v in pairs_of(r["votes"]).items()},
                 nearest=pairs_of(r["nearest"]), candidates=split(r["candidates"]))
        ref.append(u)
print(len(ref), "rows of the reference;", Counter(u["set"] for u in ref), flush=True)
retired_targets = {u["target"] for u in ref if u["set"] == "retired"}
assert retired_targets == {TARGET}, retired_targets

# ---- lineages (sequence experiment's units; no truth column read) ----
lineage = {}
for r in rows(f"{EXP}/sequence/products/full/{ORG}/queries.tsv.gz"):
    lineage.setdefault(r["gene_id"], r["lineage"])


# ---- the truths ----
def half_of(unit, stored):
    h = fold(unit)
    return "sealed" if (h == "sealed" or stored == "sealed") else "open"


class T:
    def __init__(self, name, experiment):
        self.name, self.experiment = name, experiment
        self.rows, self.units, self.counts = {}, {}, Counter()

    def unit_half(self, key):
        if key in self.units:
            return self.units[key]
        if self.name == "committees":
            return "", "none"
        unit = key[0] if self.name == "molecules" else lineage.get(key[0], key[0])
        return unit, fold(unit)


def committees():
    t = T("committees", "authority_record")
    for r in rows(f"{EXP}/authority_record/tables/ensembl_ids_{ORG}.tsv.gz"):
        if r["retired"] != "1":
            continue
        if r["reference_at_last"] != "1":
            t.counts["not_reference"] += 1
            continue
        rd = "d" if r["d_id"] else "a"
        unit = r[rd + "_id"]
        if not unit:
            t.counts["no_unit"] += 1
            continue
        key = (r["gene_id"], int(r["last_release"]), TARGET)
        h = half_of(unit, r.get("fold", ""))
        if r.get("fold") and r["fold"] != fold(unit):
            t.counts["fold_disagrees"] += 1
        t.units[key] = (unit, h)
        status, gene, alive = r[rd + "_status"], r[rd + "_gene"], r[rd + "_gene_alive"] == "1"
        if r[rd + "_coexist"] == "1" and r[rd + "_coexist_named"] == "1":
            t.counts["coexisting_duplicate"] += 1
        elif status == "withdrawn":
            t.rows[key] = ("none", "", rd + ":withdrawn")
        elif not gene:
            t.counts["no_gene"] += 1
        elif not alive:
            t.rows[key] = ("none", "", rd + ":dead_id")
        else:
            t.rows[key] = ("one", stable(gene), rd + ":" + status)
    return t


def regions():
    """The sequence experiment's rule of regions, from the truth store (gene tables and assembly exceptions)."""
    cache = {}

    def region(gene, rel):
        if rel not in cache:
            g = {r["gene_id"]: r for r in rows(f"{ROOT}/truth/{ORG}/gtf/genes_{rel}.tsv.gz")}
            p = f"{ROOT}/truth/{ORG}/exceptions/{rel}.tsv"
            e = list(rows(p)) if os.path.exists(p) else []
            cache[rel] = (g, e)
        g, e = cache[rel]
        row = g.get(gene)
        if row is None:
            return ""
        if row.get("region") == "patch":
            return "patch"
        for x in e:
            if x["seqname"] != row["seqname"]:
                continue
            ty = x["type"].upper()
            if ty.startswith(("HAP", "PATCH")):
                return "haplotype_or_patch"
            if ty == "PAR" and int(x["start"]) <= int(row["start"]) and int(row["end"]) <= int(x["end"]):
                return "par"
        return "primary"
    return region


def sequence(own_region_column=False):
    t = T("sequence", "sequence")
    reg = regions()
    for r in rows(f"{EXP}/sequence/products/full/{ORG}/sequence.tsv.gz"):
        if "retired" not in r["roles"].split(";") or int(r["target"]) != TARGET:
            continue
        key = (r["gene_id"], int(r["release"]), TARGET)
        if not r["lineage"]:
            continue
        h = half_of(r["lineage"], r.get("fold", ""))
        t.units[key] = (r["lineage"], h)
        where = r["region"] if own_region_column else reg(r["gene_id"], int(r["release"]))
        if where != "primary":
            t.counts["region_" + (where or "unknown")] += 1
            continue
        c = r["class"]
        if c in ("one", "dominant"):
            t.rows[key] = ("one", r["named"], c)
        elif c in ("copies", "several", "below_share"):
            t.rows[key] = ("several", "", c)
        elif c == "none":
            t.rows[key] = ("none", "", c)
        else:
            t.counts["abstains_" + c] += 1
    return t


def molecules(libraries=None):
    t = T("molecules", "recount")
    pooled = defaultdict(list)
    base = f"{EXP}/recount/truth"
    used = Counter()
    for lib in sorted(os.listdir(base)):
        if libraries is None and lib in FRESH:
            continue
        if libraries is not None and lib not in libraries:
            continue
        d = os.path.join(base, lib, "exon50")
        if not os.path.isdir(d):
            continue
        for pair in sorted(os.listdir(d)):
            a, _, b = pair.partition("_")
            p = os.path.join(d, pair, "classes.tsv")
            if not (a.isdigit() and b.isdigit() and int(b) == TARGET and os.path.exists(p)):
                continue
            rs = list(rows(p))
            if not rs or sum(1 for r in rs if r["a_gene"].startswith("ENSG")) < 0.9 * len(rs):
                continue
            used[lib] += 1
            a = int(a)
            for r in rs:
                unit = r["a_gene"]
                key = (unit, a, TARGET)
                h = half_of(unit, r.get("fold", ""))
                if key in t.units and t.units[key][1] == "sealed":
                    h = "sealed"
                t.units[key] = (unit, h)
                if not r["class"]:
                    continue
                if r["region"] != "main":
                    continue
                pooled[key].append((r["class"], r["top_gene"], lib))
    for key, s in pooled.items():
        classes = {c for c, _, _ in s}
        tops = {x for c, x, _ in s if c == "one_gene"}
        det = ";".join(sorted(f"{lib}:{c}" for c, _, lib in s))
        if classes == {"one_gene"} and len(tops) == 1:
            t.rows[key] = ("one", stable(tops.pop()), det)
        elif classes == {"nowhere"}:
            t.rows[key] = ("none", "", det)
        else:
            t.rows[key] = ("several", "", det)
    t.counts.update({"lib_" + k: v for k, v in used.items()})
    return t


# ---- the classes, from the document's words ----
def most_votes_among(u, among):
    v = {g: u["votes"].get(g, 0) for g in among}
    top = max(v.values(), default=0)
    hit = [g for g, n in v.items() if n == top and top > 0]
    return hit[0] if len(hit) == 1 else None


def cls_split(u):  # content_as_separator, as_worded
    if u["set"] != "retired" or len(u["record"]) < 2:
        return None
    c = most_votes_among(u, u["record"])
    return (c, u["record"]) if c else None


def cls_split_doc(u):  # the document's words read strictly: content (its named genes) names exactly one of the record's
    if u["set"] != "retired" or len(u["record"]) < 2:
        return None
    hit = [g for g in u["content"] if g in u["record"]]
    return (hit[0], u["record"]) if len(hit) == 1 else None


def cls_content(u):  # content_where_record_silent, class identical
    if u["set"] != "retired" or u["record"] or len(u["content"]) != 1:
        return None
    c = u["content"][0]
    return (c, []) if u["nearest"].get(c) == "identical" else None


def cls_moved(u):  # first_exception
    if u["set"] != "listed" or not u["own"] or len(u["record"]) != 1 or len(u["content"]) != 1 or u["content"] == u["record"]:
        return None
    return (u["content"][0], u["record"])


def cls_ends(u):  # identical_place
    if u["set"] != "retired" or u["record"] or u["content"] or len(u["place"]) != 1 or u["own"]:
        return None
    return (u["place"][0], [])


def score1k(answer, truth):
    a = set(answer)
    if not a:
        return 0.0, 0.0, 1.0
    r = 1.0 / len(a) if truth in a else 0.0
    return r, 1.0 - r, 0.0


def score_contest(name, classer, truth, dedupe=False, seed=1):
    """Cells per relation and half; the unit rows."""
    members = defaultdict(list)
    for u in ref:
        got = classer(u)
        if got:
            members[u["relation"]].append((u, got[0], got[1]))
    cells, unit_rows = [], []
    for rel in ("same", "chain", "none"):
        ms = members.get(rel, [])
        if dedupe:  # one unit per gene: the earliest release read at which the truth holds a row for it
            best = {}
            for m in ms:
                u = m[0]
                key = (u["gene_id"], u["read"], u["target"])
                has = key in truth.rows or truth.units.get(key, ("", ""))[1] == "sealed"
                rank = (not has, u["read"])
                if u["gene_id"] not in best or rank < best[u["gene_id"]][0]:
                    best[u["gene_id"]] = (rank, m)
            ms = [m for _, m in best.values()]
        tagged = []
        for u, side, other in ms:
            key = (u["gene_id"], u["read"], u["target"])
            unit, h = truth.unit_half(key)
            tagged.append((u, side, other, key, unit, h))
        for half in ("open", "sealed", "sealed_with_seen", "both"):
            c, judged = Counter(), []
            left = set()
            for u, side, other, key, unit, h in tagged:
                if not unit:
                    c["no_unit"] += 1
                    continue
                is_seen = h != "open" and unit in seen[truth.experiment]
                if half == "open" and h != "open":
                    continue
                if half in ("sealed", "sealed_with_seen") and h == "open":
                    continue
                if half in ("sealed", "both") and is_seen:
                    left.add(unit)
                    continue
                c["units"] += 1
                t = truth.rows.get(key)
                if t is None:
                    c["dropped_no_truth"] += 1
                    continue
                if t[0] == "several":
                    c["dropped_truth_several"] += 1
                    continue
                if t[0] == "none":
                    c["dropped_truth_none"] += 1
                    continue
                right = t[1] == side
                c["judged"] += 1
                c["right"] += int(right)
                c["other_right"] += score1k(other, t[1])[0]
                c["neither"] += int(not right and t[1] not in other)
                judged.append((u, side, other, unit, right, t, lineage.get(u["gene_id"], u["gene_id"]), is_seen, h))
            n, k = c["judged"], c["right"]
            lo, hi = wilson(k, n)
            units_n = len({j[3] for j in judged})
            ulo, uhi = boot([(j[3], j[4]) for j in judged], seed)
            ulo2, uhi2 = boot([(j[3], j[4]) for j in judged], seed + 1000)
            llo, lhi = boot([(j[6], j[4]) for j in judged], seed)
            wlo_u, whi_u = wilson(round(k / n * units_n), units_n) if n else (float("nan"),) * 2
            cells.append(dict(contest=name, relation=rel, truth=truth.name, half=half, units=c["units"],
                              no_unit=c["no_unit"], dropped_no_truth=c["dropped_no_truth"],
                              dropped_truth_several=c["dropped_truth_several"], dropped_truth_none=c["dropped_truth_none"],
                              judged=n, judged_units=units_n, left_out_seen=len(left), right=k,
                              other_right=round(c["other_right"], 2), neither=c["neither"],
                              share=round(k / n, 4) if n else "", wilson_low=round(lo, 4) if n else "",
                              wilson_high=round(hi, 4) if n else "", unit_boot_low=round(ulo, 4) if n else "",
                              unit_boot_high=round(uhi, 4) if n else "", unit_boot2_low=round(ulo2, 4) if n else "",
                              unit_boot2_high=round(uhi2, 4) if n else "", lineage_boot_low=round(llo, 4) if n else "",
                              lineage_boot_high=round(lhi, 4) if n else "",
                              lineages=len({j[6] for j in judged}),
                              max_rows_per_unit=max(Counter(j[3] for j in judged).values(), default=0)))
            if half in ("open", "sealed_with_seen"):
                for u, side, other, unit, right, t, lin, is_seen, h in judged:
                    unit_rows.append(dict(contest=name, relation=rel, half=h, seen=int(is_seen), unit=unit, lineage=lin,
                                          gene_id=u["gene_id"], read=u["read"], side=side, other=";".join(other),
                                          truth_gene=t[1], truth_detail=t[2], right=int(right),
                                          record=";".join(u["record"]), content=";".join(u["content"]),
                                          place=";".join(u["place"]), keys=";".join(u["keys"])))
    return cells, unit_rows


def write(path, rs):
    keys = []
    for r in rs:
        keys += [k for k in r if k not in keys]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rs)


if __name__ == "__main__":
    print("truths", flush=True)
    com = committees()
    print("committees", len(com.rows), dict(com.counts), Counter(h for _, h in com.units.values()), flush=True)
    seq = sequence()
    print("sequence", len(seq.rows), dict(seq.counts), Counter(h for _, h in seq.units.values()), flush=True)
    seq_own = sequence(own_region_column=True)
    print("sequence (table's own region column)", len(seq_own.rows), dict(seq_own.counts), flush=True)
    FIRST_RUN = ("500_PBMC_3p_LT_Chromium_X", "human_brain_3k", "pbmc3k", "pbmc_1k_v3")  # contests/git-8984615/truths.tsv
    mol = molecules(FIRST_RUN)
    print("molecules, the first run's libraries", len(mol.rows), dict(mol.counts), Counter(h for _, h in mol.units.values()), flush=True)
    mol5 = molecules()
    print("molecules, every library but the fresh test's", len(mol5.rows), dict(mol5.counts), flush=True)
    mol9 = molecules(tuple(sorted(os.listdir(f"{EXP}/recount/truth"))))
    print("molecules, every library", len(mol9.rows), dict(mol9.counts), flush=True)
    allc, allu = [], {}
    for name, classer, truth, dd in (("content_as_separator", cls_split, seq, False),
                                     ("content_as_separator__doc_words", cls_split_doc, seq, False),
                                     ("content_as_separator__own_region_column", cls_split, seq_own, False),
                                     ("content_where_record_silent", cls_content, com, False),
                                     ("first_exception", cls_moved, mol, True),
                                     ("first_exception__five_libraries", cls_moved, mol5, True),
                                     ("first_exception__every_library", cls_moved, mol9, True),
                                     ("identical_place", cls_ends, com, False)):
        cells, urows = score_contest(name, classer, truth, dd)
        allc += cells
        allu[name] = urows
        write(os.path.join(OUT, f"units_{name}.tsv"), urows)
    write(os.path.join(OUT, "cells.tsv"), allc)
    for c in allc:
        print({k: c[k] for k in ("contest", "relation", "half", "units", "dropped_no_truth", "dropped_truth_several",
                                 "dropped_truth_none", "judged", "judged_units", "left_out_seen", "right", "other_right",
                                 "share", "wilson_low", "wilson_high", "unit_boot_low", "unit_boot_high",
                                 "lineage_boot_low", "lineage_boot_high")}, flush=True)

    # ---- keys against the shared identifiers (by sequence; record and content silent; retired) ----
    want = {(u["gene_id"], u["read"]) for u in ref if u["set"] == "retired" and not u["record"] and not u["content"]}
    shared, every = {}, {}
    with gzip.open(f"{EXP}/sequence/products/full/{ORG}/answers_0.2.0.jsonl.gz", "rt") as f:
        for line in f:
            r = json.loads(line)
            k = (r["gene_id"], int(r["release"]))
            if not r.get("bridges_allowed"):
                continue
            best = [c for c in r.get("candidates", ()) if c.get("best")]
            every[k] = (sorted({stable(c["gene"]) for c in best}), r.get("decided_by"), r.get("status"))
            if k in want and best and any(kind in ("bridge_near", "bridge_far", "shared_identifier") for c in best
                                          for kind in c.get("kinds", ())):
                shared[k] = sorted({stable(c["gene"]) for c in best})
    json.dump({f"{k[0]}|{k[1]}": v for k, v in every.items()}, open(os.path.join(OUT, "idtrack_answers_inferred.json"), "w"))
    krows = []
    for rel in ("same", "chain"):
        for half in ("open", "sealed", "both"):
            c = Counter()
            units, left = set(), set()
            decided = Counter()
            for u in ref:
                if u["set"] != "retired" or u["record"] or u["content"] or u["relation"] != rel:
                    continue
                key = (u["gene_id"], u["read"], u["target"])
                unit, h = seq.unit_half(key)
                is_seen = h != "open" and unit in seen["sequence"]
                if (half == "open" and h != "open") or (half == "sealed" and h == "open"):
                    continue
                if half in ("sealed", "both") and is_seen:
                    left.add(unit)
                    continue
                t = seq.rows.get(key)
                if t is None or t[0] != "one":
                    continue
                c["judged"] += 1
                units.add(unit)
                sh = shared.get((u["gene_id"], u["read"]), [])
                for side, genes in (("keys", u["keys"]), ("shared", sh)):
                    r_, w_, n_ = score1k(genes, t[1])
                    c[side + "_right"] += r_
                    c[side + "_another_gene"] += w_
                    c[side + "_none"] += n_
                c["keys_one_gene"] += int(len(u["keys"]) == 1)
                c["keys_several"] += int(len(u["keys"]) > 1)
                c["place_names_one"] += int(len(u["place"]) == 1)
                c["shared_answers"] += int(bool(sh))
                c["both_answer"] += int(bool(sh) and bool(u["keys"]))
                ans = every.get((u["gene_id"], u["read"]))
                decided[str(ans[1] if ans else "no stored answer")] += 1
                if ans:
                    r_, w_, n_ = score1k(ans[0], t[1])
                    c["idtrack_any_right"] += r_
                    c["idtrack_any_another"] += w_
                    c["idtrack_any_none"] += n_
            krows.append(dict(relation=rel, half=half, judged=c["judged"], judged_units=len(units), left_out_seen=len(left),
                              **{k: round(v, 2) for k, v in c.items() if k != "judged"},
                              decided_by=json.dumps(dict(decided), sort_keys=True)))
    write(os.path.join(OUT, "keys_shared.tsv"), krows)
    for r in krows:
        print(r, flush=True)
