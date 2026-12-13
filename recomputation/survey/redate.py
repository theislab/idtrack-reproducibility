"""Independent re-dating of every census content by overlap with Ensembl's gene tables (truth store), written from the
words of docs/experiments/survey.md ("The dating by overlap"), not from survey/overlap.py.

For each (content, organism) of the census readings whose organism has gene tables: count the distinct ids (and apart
the distinct symbols) present at each release 48..116; best = the release with most (earliest where tied); the band
= releases not significantly fewer than best by a one-sided exact sign test at 0.05 (exact binomial for every n);
coding share = share of the best release's protein-coding primary-assembly genes that the list holds.
Also an ids-only variant is implicitly available (ids band alone).

Usage: python redate.py
Reads (data root): experiments/survey/records/census/readings.jsonl, the contents it names
(experiments/survey/records/census/contents/<sha[:2]>/<sha>.json.gz) and truth/<organism>/gtf/genes_<release>.tsv.gz.
Writes out/redate.jsonl in the output folder (one row per content and organism).
"""
import collections
import csv
import gzip
import json
import os
import sys

import numpy as np
from scipy.stats import binom

from common import DATA, out_folder

R = str(DATA)
C = R + "/experiments/survey/records/census"
OUT = str(out_folder("survey") / "out")
ORGS = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis")
TARGET = 116


def load_tables(org):
    folder = f"{R}/truth/{org}/gtf"
    rels = sorted(int(f[6:-7]) for f in os.listdir(folder) if f.startswith("genes_") and f.endswith(".tsv.gz")
                  and int(f[6:-7]) <= TARGET)
    idx = {}
    nameidx = {}
    id_rows, name_rows = [], []
    pc_id = []  # (id index, release index)
    pc_name = []
    for j, r in enumerate(rels):
        with gzip.open(f"{folder}/genes_{r}.tsv.gz", "rt") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                g = row["gene_id"]
                i = idx.setdefault(g, len(idx))
                id_rows.append((i, j))
                pc = row["gene_biotype"] == "protein_coding" and row["region"] == "primary"
                if pc:
                    pc_id.append((i, j))
                nm = row["gene_name"]
                if nm:
                    k = nameidx.setdefault(nm, len(nameidx))
                    name_rows.append((k, j))
                    if pc:
                        pc_name.append((k, j))

    def mat(n, pairs):
        m = np.zeros((n, len(rels)), dtype=bool)
        if pairs:
            a = np.array(pairs)
            m[a[:, 0], a[:, 1]] = True
        return m
    return rels, idx, mat(len(idx), id_rows), mat(len(idx), pc_id), nameidx, mat(len(nameidx), name_rows), \
        mat(len(nameidx), pc_name)


def date(values, index, pres, pcpres):
    vals = list(dict.fromkeys(values))
    if not vals:
        return None
    rows = [index[v] for v in vals if v in index]
    nrel = pres.shape[1]
    bits = pres[rows] if rows else np.zeros((0, nrel), dtype=bool)
    counts = bits.sum(axis=0)
    best = int(np.argmax(counts))  # argmax gives the first (earliest) of ties
    band = []
    for i in range(nrel):
        fewer = int((bits[:, best] & ~bits[:, i]).sum())
        more = int((bits[:, i] & ~bits[:, best]).sum())
        n = fewer + more
        sig = fewer > more and binom.sf(fewer - 1, n, 0.5) < 0.05
        if i == best or not sig:
            band.append(i)
    pc_total = int(pcpres[:, best].sum())
    pc_found = int(pcpres[rows, best].sum()) if rows else 0
    return dict(n=len(vals), counts=[int(c) for c in counts], best=best, band=band,
                found_any=int(bits.any(axis=1).sum()) if rows else 0,
                coding_share=(pc_found / pc_total) if pc_total else None)


def main():
    os.makedirs(OUT, exist_ok=True)
    todo = collections.defaultdict(set)
    with open(f"{C}/readings.jsonl") as fh:
        for line in fh:
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            if r.get("organism") in ORGS and r.get("content_file"):
                todo[r["organism"]].add(r["content_file"])
    out = open(f"{OUT}/redate.jsonl.tmp", "w")
    for org in ORGS:
        rels, idx, ip, ipc, nidx, npres, npc = load_tables(org)
        print(org, len(rels), len(todo[org]), flush=True)
        for sha in sorted(todo[org]):
            with gzip.open(f"{C}/contents/{sha[:2]}/{sha}.json.gz", "rt") as fh:
                doc = json.load(fh)
            row = dict(content=sha, organism=org, releases=rels)
            for kind, index, pres, pcp in (("ids", idx, ip, ipc), ("symbols", nidx, npres, npc)):
                d = date(doc.get(kind) or [], index, pres, pcp)
                if d is None:
                    continue
                row[kind] = dict(n=d["n"], counts=d["counts"], best=rels[d["best"]], band=[rels[i] for i in d["band"]],
                                 found_any=d["found_any"], coding_share=d["coding_share"])
            out.write(json.dumps(row) + "\n")
    out.close()
    os.replace(f"{OUT}/redate.jsonl.tmp", f"{OUT}/redate.jsonl")
    print("done", flush=True)


if __name__ == "__main__":
    sys.exit(main())
