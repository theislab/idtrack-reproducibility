"""Gate 1 recomputed: per organism and pair of control releases, the instrument's sensitivity on the control's own gene
(strict: the own gene named) and specificity against the hard negatives (nearest neighbour, tandem neighbour, antisense,
nearest paralogue), judged here from the instrument's rows (class, named, hits, copy genes) and the target's merged exon
bases.

Usage: python gate1.py

Reads, in the data root: experiments/sequence/products/full/<organism>/{controls.tsv.gz, paralogs.tsv.gz,
sequence.tsv.gz}; truth/<organism>/exons/<release>.tsv.gz or experiments/sequence/derived/<organism>/exons/<release>.tsv.gz.
Writes out/gate1.tsv in the output folder.
"""
import os

import pandas as pd

from common import DATA, out_folder

ROOT = str(DATA)
SEQ = f"{ROOT}/experiments/sequence/products/full"
OUT = out_folder("record") / "out"
OUT.mkdir(parents=True, exist_ok=True)
ORGS = ["homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis", "rattus_norvegicus",
        "callithrix_jacchus", "pan_troglodytes", "gorilla_gorilla", "oryctolagus_cuniculus", "microcebus_murinus",
        "danio_rerio"]
_bases = {}


def bases(org, rel):
    if (org, rel) not in _bases:
        for p in (f"{ROOT}/truth/{org}/exons/{rel}.tsv.gz", f"{ROOT}/experiments/sequence/derived/{org}/exons/{rel}.tsv.gz"):
            if os.path.exists(p):
                e = pd.read_csv(p, sep="\t", usecols=["gene_id", "bases"], dtype={"gene_id": str})
                _bases[(org, rel)] = dict(zip(e.gene_id, e.bases))
                break
        else:
            _bases[(org, rel)] = {}
    return _bases[(org, rel)]


def judge(ev, other, gb):
    if ev["class"] in ("unaligned", "no_sequence"):
        return ev["class"]
    named = set(ev["named"].split(";")) if ev["named"] else set()
    if other in named:
        return "same"
    if other in (set(ev["copy_genes"].split(";")) if ev["copy_genes"] else set()):
        return "copy"
    hits = dict((h.rsplit(":", 1)[0], int(h.rsplit(":", 1)[1])) for h in ev["hits"].split(";")) if ev["hits"] else {}
    b = hits.get(other, 0)
    own = gb.get(other, 0)
    al = int(ev["aligned_bases"]) if ev["aligned_bases"] else 0
    if b and ((al and b / al >= 0.2) or (own and b / own >= 0.2)):
        return "part"
    return "touch" if b else ("no_gene" if ev["class"] == "none" else "elsewhere")


rows = []
for org in ORGS:
    c = pd.read_csv(f"{SEQ}/{org}/controls.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    par = pd.read_csv(f"{SEQ}/{org}/paralogs.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    par = par.sort_values("identity", key=lambda s: s.astype(float), ascending=False).drop_duplicates("gene_id")
    pmap = dict(zip(par.gene_id, par.paralog))
    s = pd.read_csv(f"{SEQ}/{org}/sequence.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    s = s[s.roles.str.contains("control")].drop_duplicates(["gene_id", "release", "target"])
    sx = s.set_index(["gene_id", "release", "target"])
    for (rel, tgt), g in c.groupby(["release", "target"]):
        gb = bases(org, tgt)
        n = ab = cp = same = right = hj = hs = hp = 0
        for r in g.itertuples(index=False):
            key = (r.gene_id, r.release, r.target)
            if key not in sx.index:
                continue
            ev = sx.loc[key]
            n += 1
            v = judge(ev, r.gene_id, gb)
            if v in ("unaligned", "no_sequence"):
                ab += 1
                continue
            if ev["multicopy"] == "1" and v == "copy":
                cp += 1
                continue
            same += v == "same"
            right += v in ("same", "part")
            negs = [r.neighbour, r.tandem, r.antisense, pmap.get(r.gene_id, "") if tgt == "116" else ""]
            for neg in negs:
                if not neg or neg == r.gene_id:
                    continue
                hv = judge(ev, neg, gb)
                hj += 1
                hs += hv == "same"
                hp += hv == "part"
        j = n - ab - cp
        rows.append(dict(organism=org, release=rel, target=tgt, n=n, abstain=ab, copies=cp, judged=j,
                         sens_same=round(same / j, 4) if j else None, sens_right=round(right / j, 4) if j else None,
                         hard_judged=hj, hard_same=hs, hard_part=hp,
                         hard_spec_right=round(1 - (hs + hp) / hj, 4) if hj else None))
pd.DataFrame(rows).to_csv(f"{OUT}/gate1.tsv", sep="\t", index=False)
print("done")
