"""Recompute the keys of the experiment `connected` (and the rows ncbi and protein of Table 1) for one organism from
the census, IDTrack's stored answers, the makers' files of the truth store, BioMart's tables of the target and
Ensembl's core events; nothing of the benchmark's package is imported.

Usage: python connected_recompute.py <organism>   (homo_sapiens, mus_musculus; in the group's output folder; run.py's
step)

Reads, from the data root (common.DATA): experiments/connected/derived/ (census/<organism>.tsv.gz,
truth/sequence_<organism>.tsv.gz, truth/record_<organism>.tsv.gz, truth/delac_tr_hits.txt,
answers/0.2.0/<organism>.tsv.gz and controls_<organism>.tsv.gz, score/units_<organism>_idtrack-0.2.0.tsv.gz);
truth/<organism>/gtf/genes_116.tsv.gz, truth/<organism>/ncbi/ (gene2ensembl, gene_info, gene_history),
truth/<organism>/uniprot/idmapping_selected.tab.gz, truth/_shared/uniprot/ (sec_ac, delac_sp),
truth/<organism>/biomart/116/ (five tables), truth/<organism>/core/*_core_116_* (stable_id_event, mapping_session).
From the repository (common.REPO): src/idtrack_reproducibility/experiments/seen.tsv.
Writes, in part_connected_authority/out/ of the output folder (common.out_folder("tools")):
connected_recomputed_<organism>.json and connected_units_mine_<organism>.tsv.gz (one row per unit).

Taken as stored (not rebuilt): the census (IDTrack's reading of its own graph), IDTrack's answers, the sequence truth
(DIAMOND matches, derived/truth/sequence_<organism>.tsv.gz), the hits of the census in UniProt's delac_tr list.
Rebuilt here: the units, NCBI's record truth, UniProt's record truth, today's table, the release walk (own walk of
the core's gene events), the strata, the classes, the fold, the halves, the shares, the bootstraps, the controls.
"""
import collections
import csv
import gzip
import hashlib
import json
import re
import sys

import numpy as np
import pandas as pd

from common import DATA, REPO, out_folder

csv.field_size_limit(1 << 30)
ORG = sys.argv[1]
D = str(DATA)
REPO = str(REPO)
C = D + "/experiments/connected/derived"
T = D + "/truth"
OUT = str(out_folder("tools") / "part_connected_authority" / "out")
(out_folder("tools") / "part_connected_authority" / "out").mkdir(parents=True, exist_ok=True)
SALT = "idtrack-fold-2026-11-30:"
TARGET = 116
TAXON = {"homo_sapiens": "9606", "mus_musculus": "10090"}[ORG]
SEEN = {"P04637-2", "Q15086"}  # experiments/seen.tsv, experiment connected (read from the repository's file below)
SEEN = {r["unit"] for r in csv.DictReader(open(REPO + "/src/idtrack_reproducibility/experiments/seen.tsv"), delimiter="\t")
        if r["experiment"] == "connected"}


def fold(u):
    return "sealed" if int(hashlib.sha256((SALT + u).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"


def tsv(path, **kw):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, **kw)


def base(x):
    return x.split(".")[0]


def sset(t):
    return frozenset(x for x in t.split(";") if x)


def gz(path):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace")


# ------------------------------------------------------------------ units
census = tsv(f"{C}/census/{ORG}.tsv.gz")
units = census[(census.at_last_any == "False") & (census.at_last_other_assembly == "False")].copy()
print("census rows", len(census), "units", len(units), dict(units.family.value_counts()))
assert not units.duplicated(["family", "identifier"]).any()

# ------------------------------------------------------------------ GTF of the target, regions
g116 = tsv(f"{T}/{ORG}/gtf/genes_{TARGET}.tsv.gz")
region = dict(zip(g116.gene_id, g116.region))
genes116 = set(g116.gene_id)

# ------------------------------------------------------------------ NCBI's record truth
g2e = collections.defaultdict(set)
with gz(f"{T}/{ORG}/ncbi/gene2ensembl.tsv.gz") as fh:
    next(fh)
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[0] == TAXON:
            g2e[f[1]].add(base(f[2]))
living = set()
with gz(f"{T}/{ORG}/ncbi/{'Homo_sapiens' if ORG == 'homo_sapiens' else 'Mus_musculus'}.gene_info.gz") as fh:
    next(fh)
    for line in fh:
        living.add(line.split("\t", 2)[1])
hist = {}
with gz(f"{T}/{ORG}/ncbi/gene_history.tsv.gz") as fh:
    next(fh)
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[0] == TAXON:
            hist[f[2]] = f[1]


def ncbi_truth(gid):
    seen, g, status = set(), gid, None
    while g not in living:
        if g in seen or g not in hist:
            return ("absent_from_files" if status is None else "replaced_to_absent"), "undecided", ""
        seen.add(g)
        nxt = hist[g]
        if nxt == "-":
            return "withdrawn", "none", ""
        g, status = nxt, "replaced"
    genes = g2e.get(g, set())
    return (status or "current"), ("genes" if genes else "undecided"), ";".join(sorted(genes))


# ------------------------------------------------------------------ UniProt's record truth
def uniprot_truth_table(ids):
    idm, names = {}, {}
    with gz(f"{T}/{ORG}/uniprot/idmapping_selected.tab.gz") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            idm[f[0]] = {base(x.strip()) for x in f[18].split(";") if x.strip()} if len(f) > 18 else set()
            names[f[1]] = f[0]
    sec = collections.defaultdict(set)
    started = False
    with gz(f"{T}/_shared/uniprot/sec_ac.txt.gz") as fh:
        for line in fh:
            if not started:
                started = line.startswith("____")
                continue
            p = line.split()
            if len(p) == 2 and p[0] in ids:
                sec[p[0]].add(p[1])
    delsp = set()
    started = False
    with gz(f"{T}/_shared/uniprot/delac_sp.txt.gz") as fh:
        for line in fh:
            if not started:
                started = line.startswith("____")
                continue
            s = line.strip()
            if s and " " not in s:
                delsp.add(s)
    deltr = {x.strip() for x in open(f"{C}/truth/delac_tr_hits.txt") if x.strip()}
    out = {}
    for acc in ids:
        if "_" in acc and acc not in idm:
            p = names.get(acc)
            genes = idm[p] if p else set()
            out[acc] = ("entry_name_current" if p else "entry_name_not_current", "genes" if genes else "undecided", ";".join(sorted(genes)))
        elif acc in idm:
            out[acc] = ("primary", "genes" if idm[acc] else "undecided", ";".join(sorted(idm[acc])))
        elif acc in sec:
            genes = set()
            for p in sec[acc]:
                genes |= idm.get(p, set())
            out[acc] = ("secondary", "genes" if genes else "undecided", ";".join(sorted(genes)))
        elif acc in delsp or acc in deltr:
            out[acc] = ("deleted", "none", "")
        else:
            out[acc] = ("absent_from_files", "undecided", "")
    return out


seqt = tsv(f"{C}/truth/sequence_{ORG}.tsv.gz")
seq = {(f, i): (m, g) for f, i, m, g in zip(seqt.family, seqt.identifier, seqt.sequence_match, seqt.sequence_genes)}

rec = {}
u_ncbi = units[units.family == "ncbi_gene"]
for i in u_ncbi.identifier:
    rec[("ncbi_gene", i)] = ncbi_truth(i)
for fam in ("uniprot_reviewed", "uniprot_unreviewed"):
    ids = set(units[units.family == fam].identifier)
    for a, v in uniprot_truth_table(ids).items():
        rec[(fam, a)] = v
# RefSeq: the record truth as stored (not rebuilt; no stated key reads it)
stored_rec = tsv(f"{C}/truth/record_{ORG}.tsv.gz")
for f, i, st, g, a in zip(stored_rec.family, stored_rec.identifier, stored_rec.record_status, stored_rec.record_genes, stored_rec.record_answer):
    if f.startswith("refseq"):
        rec[(f, i)] = (st, a, g)
# the rebuilt record truth against the stored one, on the families rebuilt
sr = {(f, i): (st, a, g) for f, i, st, g, a in zip(stored_rec.family, stored_rec.identifier, stored_rec.record_status, stored_rec.record_genes, stored_rec.record_answer)}
diff = [(k, rec[k], sr.get(k)) for k in rec if not k[0].startswith("refseq") and rec[k] != sr.get(k)]
print("units whose rebuilt record truth differs from the stored one:", len(diff), diff[:5])

PROT = ("uniprot_reviewed", "uniprot_unreviewed", "refseq_protein", "refseq_protein_predicted")


def unit_truth(fam, ident):
    st, ans, genes = rec[(fam, ident)]
    if ans == "none":
        return st, "none", "", "record_declared_none"
    if ans == "genes":
        return st, "genes", genes, "record"
    m, sg = seq.get((fam, ident), ("", ""))
    if fam in PROT and m in ("exact", "similar") and sg:
        return st, "genes", sg, "sequence"
    if fam in PROT and m == "none" and st == "primary":
        return st, "undecided", "", "live_entry_no_translation"
    return st, "undecided", "", "none_decides"


tt = [unit_truth(f, i) for f, i in zip(units.family, units.identifier)]
units["record_status"] = [t[0] for t in tt]
units["truth_kind"] = [t[1] for t in tt]
units["truth_genes"] = [t[2] for t in tt]
units["truth_source"] = [t[3] for t in tt]
units["fold"] = [fold(x) for x in units.identifier]

# ------------------------------------------------------------------ routes
ans = tsv(f"{C}/answers/0.2.0/{ORG}.tsv.gz")
for mode in ("inferred", "recorded"):
    a = ans[ans["mode"] == mode]
    assert not a.duplicated(["family", "identifier"]).any()
    d = dict(zip(zip(a.family, a.identifier), a.best_genes))
    units[f"idtrack_{mode}"] = [d.get(k, "") for k in zip(units.family, units.identifier)]
    da = dict(zip(zip(a.family, a.identifier), a.all_genes))
    units[f"idtrack_{mode}_all"] = [da.get(k, "") for k in zip(units.family, units.identifier)]
    print(mode, "units without a stored answer:", sum(1 for k in zip(units.family, units.identifier) if k not in d))

BM = {"uniprot_reviewed": "swissprot.tsv", "uniprot_unreviewed": "sptrembl.tsv", "ncbi_gene": "entrez.tsv",
      "refseq_protein": "refseq_peptide.tsv", "refseq_protein_predicted": "refseq_peptide_predicted.tsv"}
tables = {}
for fam, name in BM.items():
    df = tsv(f"{T}/{ORG}/biomart/{TARGET}/{name}")
    t = collections.defaultdict(set)
    for g, x in zip(df.iloc[:, 0], df.iloc[:, 1]):
        if x:
            t[x.split(".")[0]].add(g)
    tables[fam] = t
units["today_table"] = [";".join(sorted(tables[f].get(i.split(".")[0], set()))) for f, i in zip(units.family, units.identifier)]

# the release walk: this script's own walk of the gene events of the target's core
core = D + f"/truth/{ORG}/core"
import os
evf = [x for x in os.listdir(core) if x.endswith(".stable_id_event.txt.gz") and f"_core_{TARGET}_" in x][0]
stem = evf[: -len(".stable_id_event.txt.gz")]
sessions = {}
with gz(f"{core}/{stem}.mapping_session.txt.gz") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        o = int(re.match(r"\d+", f[3]).group(0)) if re.match(r"\d+", f[3]) else -1
        n = int(re.match(r"\d+", f[4]).group(0)) if re.match(r"\d+", f[4]) else -1
        sessions[int(f[0])] = (o, n, f[7])
succ = collections.defaultdict(lambda: collections.defaultdict(set))
with gz(f"{core}/{evf}") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[5] != "gene" or f[0] == "\\N":
            continue
        succ[int(f[4])][f[0]].add(None if f[2] == "\\N" else f[2])
wide = [(s, v) for s, v in sessions.items() if v[1] > v[0] + 1]
print("sessions", len(sessions), "of which not from o to o+1 (crossed at their new release here):", [(s, v[0], v[1]) for s, v in wide][:20])


def eff(s):
    o, n, _ = sessions[s]
    return o + 1 if n <= o + 1 else n


order = sorted(sessions, key=lambda s: (eff(s), sessions[s][2]))


def walk(g, a, strict):
    fr = {g}
    for s in order:
        if not (a < eff(s) <= TARGET):
            continue
        nxt = set()
        for x in fr:
            m = succ[s].get(x)
            if m is None:
                nxt.add(x)
                continue
            others = m - {None}
            if strict and x in others:
                nxt.add(x)
            else:
                nxt |= others
        fr = nxt
    return {x for x in fr if x in genes116}


for strict, name in ((False, "release_walk"), (True, "release_walk_strict")):
    units[name] = [";".join(sorted(set().union(*[walk(g, int(lr), strict) for g in sset(lg)]) if lg else set()))
                   for lg, lr in zip(units.last_genes, units.last_release)]

# ------------------------------------------------------------------ strata and classes
units["stratum"] = ["old_version_of_current_accession" if (f.startswith("refseq") and t) else
                    "truth_on_alternative_loci" if (g and all(region.get(x) == "patch" for x in sset(g))) else "main"
                    for f, t, g in zip(units.family, units.today_table, units.truth_genes)]


def classify(a, kind, tg):
    a = sset(a)
    if kind == "undecided":
        return "undecided"
    if kind == "none":
        return "answered_truth_none" if a else "rightly_unanswered"
    t = sset(tg)
    if not a:
        return "wrongly_unanswered"
    if a <= t:
        return "right"
    return "tie_with_right" if a & t else "other_gene"


ROUTES = ["idtrack_inferred", "idtrack_recorded", "today_table", "release_walk", "release_walk_strict", "idtrack_inferred_all"]
for r in ROUTES:
    units[r + "_class"] = [classify(a, k, g) for a, k, g in zip(units[r], units.truth_kind, units.truth_genes)]
units["cl"] = [c if c else i for c, i in zip(units.cluster, units.identifier)]

# compare with the stored scored units (a derived record: a check of the rebuild, not the source of the numbers)
su = tsv(f"{C}/score/units_{ORG}_idtrack-0.2.0.tsv.gz")
m = units.merge(su, on=["family", "identifier"], how="outer", suffixes=("", "_st"), indicator=True)
print("units rebuilt/stored:", dict(m._merge.value_counts()))
b = m[m._merge == "both"]
for mine, theirs in (("truth_kind", "truth_kind_st"), ("truth_genes", "truth_genes_st"), ("stratum", "stratum_st"),
                     ("idtrack_inferred", "idtrack_inferred_answer"), ("today_table", "today_table_answer"),
                     ("release_walk", "release_walk_answer"), ("idtrack_inferred_class", "idtrack_inferred_class_st"),
                     ("release_walk_class", "release_walk_class_st"), ("fold", "fold_st"), ("cl", "cluster_st")):
    if mine == "cl":
        d = b[(b[mine] != b[theirs]) & (b[theirs] != "")]
    else:
        d = b[b[mine] != b[theirs]]
    print(f"  differ in {mine}: {len(d)}", d[["family", "identifier", mine, theirs]].head(3).values.tolist() if len(d) else "")


def halves(df):
    o = df[df.fold == "open"]
    s = df[(df.fold == "sealed") & ~df.identifier.isin(SEEN)]
    return {"open": o, "sealed": s, "both": pd.concat([o, s])}


def boot(flags, clusters, seed, B=2000):
    g = pd.DataFrame({"f": flags, "c": clusters}).groupby("c").f.agg(["sum", "count"])
    s, n = g["sum"].to_numpy(float), g["count"].to_numpy(float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(s), size=(B, len(s)))
    v = s[idx].sum(1) / np.maximum(n[idx].sum(1), 1)
    return float(np.quantile(v, 0.025)), float(np.quantile(v, 0.975))


res = {}


def share(df, route, cls, key):
    g = df[df.truth_kind == "genes"]
    k = int((g[route + "_class"] == cls).sum())
    n = len(g)
    f = (g[route + "_class"] == cls).to_numpy(int)
    l1, h1 = boot(f, g.cl.to_numpy(), 11) if n else (None, None)
    l2, h2 = boot(f, g.cl.to_numpy(), 12) if n else (None, None)
    res[key] = dict(k=k, n=n, share=k / n if n else None, lo=l1, hi=h1, lo2=l2, hi2=h2, clusters=int(g.cl.nunique()))
    return res[key]


def paired(df, a, b, key):
    g = df[df.truth_kind == "genes"]
    d = (g[a + "_class"] == "right").to_numpy(int) - (g[b + "_class"] == "right").to_numpy(int)
    l1, h1 = boot(d, g.cl.to_numpy(), 11)
    l2, h2 = boot(d, g.cl.to_numpy(), 12)
    res[key] = dict(diff=float(d.mean()), n=len(g), lo=l1, hi=h1, lo2=l2, hi2=h2, only_a=int((d == 1).sum()), only_b=int((d == -1).sum()))
    return res[key]


main = units[units.stratum == "main"]
for fam in ("ncbi_gene", "uniprot_unreviewed", "uniprot_reviewed"):
    for half, df in halves(main[main.family == fam]).items():
        for r in ROUTES:
            x = share(df, r, "right", f"{fam}|main|{half}|{r}|right")
            y = share(df, r, "other_gene", f"{fam}|main|{half}|{r}|other_gene")
            none = df[df.truth_kind == "none"]
            an = int((none[r + "_class"] == "answered_truth_none").sum())
            und = int((df.truth_kind == "undecided").sum())
            g = df[df.truth_kind == "genes"]
            tie = int((g[r + "_class"] == "tie_with_right").sum())
            unans = int((g[r + "_class"] == "wrongly_unanswered").sum())
            judged = int((df.truth_kind != "undecided").sum())
            res[f"{fam}|main|{half}|{r}|extra"] = dict(units=len(df), judged=judged, undecided=und, truth_none=len(none), answered_truth_none=an, tie=tie, unanswered=unans)
            print(f"{fam} main {half:6s} {r:22s} units {len(df)} judged {judged} truth_genes {x['n']} right {x['k']} ({x['share']:.4f}; {x['lo']:.4f}-{x['hi']:.4f} / {x['lo2']:.4f}-{x['hi2']:.4f}) tie {tie} other {y['k']} ({y['share']:.4f}) unanswered {unans} | truth_none {len(none)} answered {an} | undecided {und}")
        for b_ in ("release_walk", "today_table", "release_walk_strict"):
            p = paired(df, "idtrack_inferred", b_, f"{fam}|main|{half}|paired|idtrack_inferred-{b_}")
            print(f"   paired idtrack_inferred - {b_}: {p['diff']:.6f} ({p['lo']:.4f}-{p['hi']:.4f} / {p['lo2']:.4f}-{p['hi2']:.4f}) only idtrack {p['only_a']} only other {p['only_b']} n {p['n']}")

# by record status and truth source (the keys connected.ncbi_another_gene_*, ncbi_decided_*, uniprot_unreviewed_right_share)
for fam, status in (("ncbi_gene", "current"), ("ncbi_gene", "replaced"), ("uniprot_unreviewed", "primary"), ("uniprot_unreviewed", "secondary")):
    for src in ("record", "sequence"):
        sel = main[(main.family == fam) & (main.record_status == status) & (main.truth_source == src)]
        if not len(sel):
            continue
        for half, df in halves(sel).items():
            for r in ("idtrack_inferred", "release_walk", "idtrack_recorded"):
                x = share(df, r, "right", f"{fam}|{status}|{src}|{half}|{r}|right")
                y = share(df, r, "other_gene", f"{fam}|{status}|{src}|{half}|{r}|other_gene")
                print(f"{fam} {status} {src} {half:6s} {r:18s} truth_genes {x['n']} judged {len(df)} right {x['k']} ({x['share']:.4f}) other_gene {y['k']} ({y['share']:.4f}; {y['lo']:.4f}-{y['hi']:.4f} / {y['lo2']:.4f}-{y['hi2']:.4f})")

units.to_csv(f"{OUT}/connected_units_mine_{ORG}.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})

# ------------------------------------------------------------------ the negative controls
ca = tsv(f"{C}/answers/0.2.0/controls_{ORG}.tsv.gz")
tot = collections.Counter()
ident_twice = 0
for fam in BM:
    a = ca[(ca.family == fam) & (ca["mode"] == "inferred")]
    by = {}
    for i, bg in zip(a.identifier, a.best_genes):
        by.setdefault(i.split(".")[0], bg)
    for ident, genes in tables[fam].items():
        h = fold(ident)
        if h == "sealed" and ident in SEEN:
            continue
        if ident not in by:
            cls = "not_in_graph"
        else:
            cls = "identical" if sset(by[ident]) == frozenset(genes) else ("unanswered" if not by[ident] else "differs")
        tot[(fam, h, cls)] += 1
for fam in BM:
    print("controls", fam, {h: {c: tot[(fam, h, c)] for c in ("identical", "differs", "unanswered", "not_in_graph")} for h in ("open", "sealed")})
for h in ("open", "sealed"):
    res[f"controls|{h}|identical"] = sum(tot[(f, h, "identical")] for f in BM)
    res[f"controls|{h}|total"] = sum(v for (f, hh, c), v in tot.items() if hh == h)
    print("controls", h, "identical", res[f"controls|{h}|identical"], "of", res[f"controls|{h}|total"])
# identifiers in more than one family's table
allids = collections.Counter(i for fam in BM for i in tables[fam])
print("identifiers of the tables in more than one family:", sum(1 for v in allids.values() if v > 1))
json.dump(res, open(f"{OUT}/connected_recomputed_{ORG}.json", "w"), indent=1)
