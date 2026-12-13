"""Calibration of Ensembl's recorded links by sequence, recomputed: per old gene at the session that retires it, whether
its recorded successors include the gene its sequence names at the session's other side (include_exact), and whether
every successor is that gene or holds part of it (every_right). Scope within/across by the assembly names of the GTF
files of L and T.

Usage: python calib.py

Reads, in the data root: experiments/sequence/raw/release-*/gtf/<organism>/*.gtf.gz (file names only);
experiments/sequence/products/full/<organism>/{links.tsv.gz, sequence.tsv.gz, scores_0.2.0/answers.tsv};
truth/<organism>/exons/<release>.tsv.gz or experiments/sequence/derived/<organism>/exons/<release>.tsv.gz.
Writes out/calib.tsv and out/calib_lines_<organism>.tsv.gz in the output folder.
"""
import glob
import os
import re

import pandas as pd

from common import DATA, out_folder

ROOT = str(DATA)
SEQ = f"{ROOT}/experiments/sequence/products/full"
RAW = f"{ROOT}/experiments/sequence/raw"
OUT = out_folder("record") / "out"
OUT.mkdir(parents=True, exist_ok=True)
ORGS = ["homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis", "rattus_norvegicus",
        "callithrix_jacchus", "pan_troglodytes", "gorilla_gorilla", "oryctolagus_cuniculus", "microcebus_murinus",
        "danio_rerio"]
_b = {}


def assembly(org):
    m = {}
    for p in glob.glob(f"{RAW}/release-*/gtf/{org}/*.gtf.gz"):
        f = os.path.basename(p)
        g = re.match(r"^[A-Z][a-z_]+?\.(.+)\.(\d+)(\.chr|\.abinitio|\.chr_patch_hapl_scaff)?\.gtf\.gz$", f)
        if g and g.group(3) is None:
            m[g.group(2)] = g.group(1)
    return m


def bases(org, rel):
    if (org, rel) not in _b:
        _b[(org, rel)] = {}
        for p in (f"{ROOT}/truth/{org}/exons/{rel}.tsv.gz", f"{ROOT}/experiments/sequence/derived/{org}/exons/{rel}.tsv.gz"):
            if os.path.exists(p):
                e = pd.read_csv(p, sep="\t", usecols=["gene_id", "bases"], dtype={"gene_id": str})
                _b[(org, rel)] = dict(zip(e.gene_id, e.bases))
                break
    return _b[(org, rel)]


rows = []
for org in ORGS:
    asm = assembly(org)
    L = pd.read_csv(f"{SEQ}/{org}/links.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    if len(L) == 0:
        rows.append(dict(organism=org, scope="all", ids=0, note="no recorded link"))
        continue
    s = pd.read_csv(f"{SEQ}/{org}/sequence.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    s = s.drop_duplicates(["gene_id", "release", "target"]).set_index(["gene_id", "release", "target"])
    sc = pd.read_csv(f"{SEQ}/{org}/scores_0.2.0/answers.tsv", sep="\t", dtype=str, keep_default_na=False,
                     usecols=["gene_id", "release", "region"])
    REG = dict(zip(zip(sc.gene_id, sc.release), sc.region))
    per = []
    for (x, l, t), g in L.groupby(["x", "L", "T"]):
        key = (x, l, t)
        if key not in s.index:
            continue
        ev = s.loc[key]
        if REG.get((x, l), ev["region"]) != "primary":
            continue
        named = ev["named"]
        if ev["class"] not in ("one", "dominant") or not named or ";" in named:
            continue
        ys = set(g.y)
        hits = dict((h.rsplit(":", 1)[0], int(h.rsplit(":", 1)[1])) for h in ev["hits"].split(";")) if ev["hits"] else {}
        al = int(ev["aligned_bases"] or 0)
        gb = bases(org, t)

        def right(y):
            if y == named:
                return True
            b = hits.get(y, 0)
            own = gb.get(y, 0)
            return bool(b and ((al and b / al >= 0.2) or (own and b / own >= 0.2)))
        per.append(dict(x=x, L=l, T=t, lineage=ev["lineage"], scope="across" if asm.get(l) != asm.get(t) else "within",
                        include=int(named in ys), every=int(all(right(y) for y in ys)), n_succ=len(ys),
                        score=max((float(v) if v and float(v) > 0 else -1) for v in g.score)))
    p = pd.DataFrame(per)
    if len(p) == 0:
        rows.append(dict(organism=org, scope="all", ids=0, note="no judged id"))
        continue
    for sc, q in [("all", p)] + list(p.groupby("scope")):
        rows.append(dict(organism=org, scope=sc, ids=len(q), lineages=q.lineage.nunique(), include_exact=round(q.include.mean(), 4),
                         every_right=round(q.every.mean(), 4), several=int((q.n_succ > 1).sum())))
        if sc == "across":
            hi = q[q.score >= 0.9]
            lo = q[(q.score >= 0) & (q.score < 0.9)]
            rows.append(dict(organism=org, scope="across_0.9", ids=len(hi), include_exact=round(hi.include.mean(), 4),
                             lineages=hi.lineage.nunique()))
            rows.append(dict(organism=org, scope="across_below_0.9", ids=len(lo),
                             include_exact=round(lo.include.mean(), 4) if len(lo) else None, lineages=lo.lineage.nunique()))
    p.to_csv(f"{OUT}/calib_lines_{org}.tsv.gz", sep="\t", index=False)
pd.DataFrame(rows).to_csv(f"{OUT}/calib.tsv", sep="\t", index=False)
print(pd.DataFrame(rows).to_string())
