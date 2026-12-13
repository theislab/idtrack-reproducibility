"""Joins by gene id and by symbol recomputed for chosen human pairs from the GTF tables and Ensembl's stable-id history
alone (this script's own walk: gene tier, then transcript and translation tier), compared with the stored per-pair
counts (pairs.tsv.gz, list all, protein_coding, stratum fold:both). Primary: region primary and not a CHR_ patch
sequence, since older gene tables do not label patches. Place classes are not recomputed: a symbol match of a gene the
record carries nowhere is counted as `by_place` (the sum of the three place classes).

Usage: python joins_check.py <r1>,<r2> [<r1>,<r2> ...]

Reads, in the data root: truth/homo_sapiens/gtf/{genes,tx}_<release>.tsv.gz,
truth/homo_sapiens/core/homo_sapiens_core_116_*.{stable_id_event,mapping_session}.txt.gz,
experiments/joins/homo_sapiens/0.2.0/pairs.tsv.gz.
Writes out/joins_check.tsv in the output folder (stored_* and mine_* counts per pair and route).
"""
import glob, re, sys
from collections import defaultdict
import pandas as pd

from common import DATA, out_folder

ROOT = str(DATA)
T = f"{ROOT}/truth/homo_sapiens"
OUT = out_folder("record") / "out"
OUT.mkdir(parents=True, exist_ok=True)
G, X = {}, {}
def genes(r):
    if r not in G:
        g = pd.read_csv(f"{T}/gtf/genes_{r}.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
        G[r] = g[(g.region == "primary") & ~g.seqname.str.match(r"^(CHR_|HSCHR|HG\d)")]
    return G[r]
def tx(r):
    if r not in X:
        X[r] = pd.read_csv(f"{T}/gtf/tx_{r}.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    return X[r]
core = glob.glob(f"{T}/core/homo_sapiens_core_116_*.stable_id_event.txt.gz")[0]
ev = pd.read_csv(core, sep="\t", header=None, dtype=str, names=["old", "ov", "new", "nv", "session", "type", "score"])
se = pd.read_csv(core.replace("stable_id_event", "mapping_session"), sep="\t", header=None, dtype=str,
                 names=["session", "a", "b", "old_rel", "new_rel", "c", "d", "e"])
se["nr"] = pd.to_numeric(se.new_rel, errors="coerce")
ev = ev[(ev.old != "\\N") & (ev.new != "\\N") & (ev.old != ev.new)].merge(se[["session", "nr"]], on="session")
succ = {t: defaultdict(list) for t in ("gene", "transcript", "translation")}
for r in ev.itertuples(index=False):
    if r.type in succ:
        succ[r.type][r.old].append((r.new, r.nr))
def walk(kind, x, after, r2, listed):
    out, stack, seen = set(), [(x, after)], {x}
    while stack:
        g, aft = stack.pop()
        for y, nr in succ[kind].get(g, ()):
            if nr != nr or nr <= aft or nr > r2:
                continue
            if y in listed:
                out.add(y)
            elif y not in seen:
                seen.add(y); stack.append((y, nr - 1))
    return out
def pair(r1, r2):
    a, b = genes(r1), genes(r2)
    pc = a[a.gene_biotype == "protein_coding"]
    ids2 = set(b.gene_id)
    by_name = b[b.gene_name != ""].groupby("gene_name").gene_id.apply(set).to_dict()
    t1, t2 = tx(r1), tx(r2)
    t2p = t2[t2.region == "primary"] if "region" in t2 else t2
    tx_gene = dict(zip(t2p.transcript_id, t2p.gene_id)); pr_gene = dict(zip(t2p.protein_id, t2p.gene_id))
    pr_gene.pop("", None)
    tx_of = t1.groupby("gene_id").transcript_id.apply(list).to_dict()
    pr_of = t1[t1.protein_id != ""].groupby("gene_id").protein_id.apply(list).to_dict()
    c = defaultdict(int)
    for x, n in zip(pc.gene_id, pc.gene_name):
        c["asked"] += 1
        if x in ids2:
            part, tier = {x}, ""
        else:
            part, tier = walk("gene", x, r1, r2, ids2), ""
            if not part:
                tier = "_t2"
                for t in tx_of.get(x, ()):
                    part |= {tx_gene[y] for y in walk("transcript", t, r1, r2, tx_gene.keys())}
                for p in pr_of.get(x, ()):
                    part |= {pr_gene[y] for y in walk("translation", p, r1, r2, pr_gene.keys())}
                if not part:
                    tier = "none"
        for route, M in (("id", {x} if x in ids2 else set()), ("symbol", by_name.get(n, set()) if n else set())):
            if not M:
                k = "lost"
            elif tier == "none":
                k = "by_place"
            elif M <= part:
                k = "kept" + tier
            elif M & part:
                k = "kept_with_others" + tier
            else:
                k = "swapped" + tier
            c[(route, k)] += 1
    return c
P = pd.read_csv(f"{ROOT}/experiments/joins/homo_sapiens/0.2.0/pairs.tsv.gz", sep="\t")
P = P[(P.list == "all") & (P.stratum == "fold:both") & (P.gene_set == "protein_coding")]
rows = []
for spec in sys.argv[1:]:
    r1, r2 = map(int, spec.split(","))
    c = pair(r1, r2)
    for route in ("id", "symbol"):
        s = P[(P.r1 == r1) & (P.r2 == r2) & (P.route == route)].iloc[0]
        st = dict(asked=s.asked, kept=s.kept, kept_t2=s.kept_t2, kwo=s.kept_with_others + s.kept_with_others_t2,
                  swapped=s.swapped + s.swapped_t2, by_place=s.matched_same_place + s.swapped_by_place + s.matched_undecided)
        mi = dict(asked=c["asked"], kept=c[(route, "kept")], kept_t2=c[(route, "kept_t2")],
                  kwo=c[(route, "kept_with_others")] + c[(route, "kept_with_others_t2")],
                  swapped=c[(route, "swapped")] + c[(route, "swapped_t2")], by_place=c[(route, "by_place")])
        print(r1, r2, route, "stored", st, "mine", mi, flush=True)
        rows.append(dict(r1=r1, r2=r2, route=route, **{f"stored_{k}": v for k, v in st.items()}, **{f"mine_{k}": v for k, v in mi.items()}))
pd.DataFrame(rows).to_csv(f"{OUT}/joins_check.tsv", sep="\t", index=False)
