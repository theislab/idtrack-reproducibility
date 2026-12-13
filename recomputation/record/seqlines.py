"""Independent per-line table of the sequence experiment's retired ids at the target, for one organism.

Reads only: the units (queries.tsv.gz), the instrument's per-gene rows (sequence.tsv.gz), the place instrument's rows
(place.tsv.gz), IDTrack's stored answers (answers_0.2.0.jsonl.gz), the target's gene models (merged exon bases), and,
for the record's tiers, the stored per-line `record` column of scores_0.2.0/answers.tsv (checked separately by
recordwalk.py). Judges IDTrack's answers itself (no call into the experiment's code).

Usage: python seqlines.py <organism> [<organism> ...]

Reads, in the data root: experiments/sequence/products/full/<organism>/{queries.tsv.gz, sequence.tsv.gz, place.tsv.gz,
scores_0.2.0/answers.tsv, answers_0.2.0.jsonl.gz}; truth/<organism>/exons/116.tsv.gz or
experiments/sequence/derived/<organism>/exons/116.tsv.gz.
Writes out/lines_<organism>.tsv.gz in the output folder.
"""
import gzip
import hashlib
import json
import os
import sys

import pandas as pd

from common import DATA, out_folder

ROOT = str(DATA)
SEQ = f"{ROOT}/experiments/sequence/products/full"
OUT = out_folder("record") / "out"
OUT.mkdir(parents=True, exist_ok=True)
TARGET = 116
PART = 0.2


def half(unit):
    h = hashlib.sha256(f"idtrack-fold-2026-11-30:{unit}".encode()).hexdigest()[:8]
    return "sealed" if int(h, 16) % 2 else "open"


def gene_bases(org):
    for p in (f"{ROOT}/truth/{org}/exons/{TARGET}.tsv.gz",
              f"{ROOT}/experiments/sequence/derived/{org}/exons/{TARGET}.tsv.gz"):
        if os.path.exists(p):
            e = pd.read_csv(p, sep="\t", usecols=["gene_id", "bases"], dtype={"gene_id": str})
            return dict(zip(e.gene_id, e.bases)), p
    raise SystemExit(f"no exons for {org}")


def strip(v):
    return v.split(".")[0] if v else v


def main(org):
    q = pd.read_csv(f"{SEQ}/{org}/queries.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    q = q[q.roles.str.contains("retired")]
    # a retired id is asked to the target; keep the row whose targets include the target
    q = q[q.targets.str.split(";").apply(lambda t: str(TARGET) in t) | (q.targets == str(TARGET))]
    s = pd.read_csv(f"{SEQ}/{org}/sequence.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    s = s[(s.target == str(TARGET)) & s.roles.str.contains("retired")]
    s = s.drop_duplicates(["gene_id", "release"])
    p = pd.read_csv(f"{SEQ}/{org}/place.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    p = p[p.target == str(TARGET)].drop_duplicates(["gene_id", "release"])
    sc = pd.read_csv(f"{SEQ}/{org}/scores_0.2.0/answers.tsv", sep="\t", dtype=str, keep_default_na=False,
                     usecols=["gene_id", "release", "record", "change", "region", "lineage", "fold",
                              "idtrack_verdict", "idtrack_route", "idtrack_best"])
    bases, bases_path = gene_bases(org)
    ans = {}
    with gzip.open(f"{SEQ}/{org}/answers_0.2.0.jsonl.gz", "rt") as fh:
        for line in fh:
            a = json.loads(line)
            if not a["bridges_allowed"]:
                continue
            best = [c for c in a["candidates"] if c["best"]]
            genes = sorted({strip(c["target"]) for c in best})
            routes = sorted({c["route"] for c in best})
            ans[(a["gene_id"], str(a["release"]))] = (";".join(genes), ";".join(routes), a["status"],
                                                      a.get("decided_by") or "")
    rows = []
    sd = s.set_index(["gene_id", "release"])
    pdx = p.set_index(["gene_id", "release"])
    scx = sc.set_index(["gene_id", "release"])
    for r in q.itertuples(index=False):
        key = (r.gene_id, r.release)
        ev = sd.loc[key] if key in sd.index else None
        pl = pdx.loc[key] if key in pdx.index else None
        st = scx.loc[key] if key in scx.index else None
        g, routes, status, dec = ans.get(key, ("", "", "missing", ""))
        cls = ev["class"] if ev is not None else "missing"
        named = ev["named"] if ev is not None else ""
        one = cls in ("one", "dominant") and named != "" and ";" not in named
        hits = {}
        if ev is not None and ev["hits"]:
            for h in ev["hits"].split(";"):
                gg, b = h.rsplit(":", 1)
                hits[gg] = int(b)
        aligned = int(ev["aligned_bases"]) if ev is not None and ev["aligned_bases"] else 0
        copies = set(ev["copy_genes"].split(";")) if ev is not None and ev["copy_genes"] else set()
        multicopy = ev is not None and ev["multicopy"] == "1"

        def judge(gene):
            if gene == named and one:
                return "same"
            if multicopy and gene in copies:
                return "copy"
            b = hits.get(gene, 0)
            own = bases.get(gene, 0)
            if b and ((aligned and b / aligned >= PART) or (own and b / own >= PART)):
                return "part"
            return "other"

        genes = [x for x in g.split(";") if x]
        if not genes:
            verdict = "nothing"
        elif one and genes == [named]:
            verdict = "exact"
        elif one and named in genes:
            verdict = "includes"
        else:
            vs = {judge(x) for x in genes}
            verdict = "part" if "part" in vs else ("copy" if "copy" in vs else "other_gene")
            # order: the code checks copy before part per gene; record both to compare
            verdict2 = "copy" if "copy" in vs else ("part" if "part" in vs else "other_gene")
        if genes and verdict not in ("exact", "includes"):
            pass
        pcls = pl["place_class"] if pl is not None else "missing"
        pnamed = pl["place_named"] if pl is not None else ""
        rows.append(dict(
            gene_id=r.gene_id, release=r.release, region=r.region, lineage=r.lineage, fold_given=r.fold,
            half=half(r.lineage), cls=cls, named=named, one_gene=int(one), multicopy=int(multicopy),
            answer=g, routes=routes, status=status, decided_by=dec, verdict=verdict,
            verdict_copy_first=(verdict2 if genes and verdict not in ("exact", "includes") else verdict),
            place_class=pcls, place_named=pnamed,
            place_reaches=int(one and pcls in ("one", "dominant") and pnamed == named),
            place_answers=int(pcls in ("one", "dominant") and pnamed != ""),
            record=(st["record"] if st is not None else "missing"),
            change=(st["change"] if st is not None else "missing"),
            region_scored=(st["region"] if st is not None else "missing"),
            stored_verdict=(st["idtrack_verdict"] if st is not None else "missing"),
            stored_best=(st["idtrack_best"] if st is not None else "missing"),
        ))
    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT}/lines_{org}.tsv.gz", sep="\t", index=False)
    print(org, len(out), "exons", bases_path, "missing seq", (out.cls == "missing").sum(),
          "missing answer", (out.status == "missing").sum(), "missing record", (out.record == "missing").sum(),
          "fold mismatch", (out.half != out.fold_given).sum())


if __name__ == "__main__":
    for o in sys.argv[1:]:
        main(o)
