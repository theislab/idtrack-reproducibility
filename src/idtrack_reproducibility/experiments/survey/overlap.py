"""The dating by overlap alone: a list against each release's gene table, with no graph and no IDTrack
(docs/experiments/survey.md, "The dating by overlap").

Usage: python -m idtrack_reproducibility.experiments.survey.overlap [--frame census|arrayexpress|bulk] [--force]

For each organism of the five, the gene tables of the truth store (`<truth>/<organism>/gtf/genes_<release>.tsv.gz`,
one per release from Ensembl's GTF of the release, releases up to the target release, `target.py`) give, per release,
the set of gene ids (unversioned) and the set of gene names. A list's ids (and, apart, its symbols) are counted at
every release: the count of distinct values found in that release's table. The release with the most (`best`, the
earliest where tied) is the one the coding share is of; a release belongs to the band unless the values found at the
best and not at it outnumber those found at it and not at the best by a one-sided sign test at the level `LEVEL` (the
rule IDTrack's dating of a list states, applied here to the tables). One row per distinct content and organism
(`SCHEMA`) to `records/<frame>/overlap.jsonl`, appended (a content there is done); `--force` dates every content again
into a new file that replaces the old one when complete (the releases read are part of a row, so rows of other
releases are never kept beside new ones).

This dating is the basis of every distance, weight and stratum of the survey, each read from the band
(`experiments/bands.py`); IDTrack's dating stands beside it as a sensitivity.
"""
import argparse
import collections
import csv
import gzip
import json
import math
import os
import sys

import numpy as np

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.survey import census as CE
from idtrack_reproducibility.experiments.survey import store as S
from idtrack_reproducibility.target import TARGET

LEVEL = 0.05
MAX_RELEASE = TARGET  # the newest release whose gene table is read (target.py)
ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis")
SCHEMA = [("content", "the content's sha256 (census.put_content)"), ("organism", "the list's organism"),
          ("releases", "the releases of the organism's gene tables used"),
          ("{kind}_n", "distinct ids (kind `ids`) or symbols (`symbols`)"),
          ("{kind}_counts", "{release: distinct values found in that release's table}"),
          ("{kind}_best", "the release with most (the earliest where tied, as IDTrack ranks): the release the coding "
                          "share is of, and nothing else; the list's dating is its band"),
          ("{kind}_band", "the releases not significantly fewer than the release with most (sorted)"),
          ("{kind}_found_any", "distinct values found in some release's table"),
          ("{kind}_coding_share", "the share of the best release's protein-coding genes (primary assembly) the list holds: "
                                  "a list is whole when it holds at least `WHOLE` of them")]
WHOLE = 0.9  # a vendor's or a pipeline's whole list holds every protein-coding gene; a filter drops many


def tables(organism):
    """(releases, {id: bit mask}, {name: bit mask}) of the organism's gene tables up to MAX_RELEASE."""
    folder = os.path.join(CFG.get().truth, organism, "gtf")
    rels = sorted(int(f[6:-7]) for f in os.listdir(folder) if f.startswith("genes_") and f.endswith(".tsv.gz")
                  and int(f[6:-7]) <= MAX_RELEASE)
    ids, names = collections.defaultdict(int), collections.defaultdict(int)
    pc_ids, pc_names = collections.defaultdict(int), collections.defaultdict(int)
    for i, r in enumerate(rels):
        with gzip.open(os.path.join(folder, f"genes_{r}.tsv.gz"), "rt") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                ids[row["gene_id"]] |= 1 << i
                coding = row.get("gene_biotype") == "protein_coding" and row.get("region", "primary") == "primary"
                if coding:
                    pc_ids[row["gene_id"]] |= 1 << i
                if row.get("gene_name"):
                    names[row["gene_name"]] |= 1 << i
                    if coding:
                        pc_names[row["gene_name"]] |= 1 << i
    return rels, dict(ids), dict(names), dict(pc_ids), dict(pc_names)


def coding_share(values, pc_masks, i):
    """The share of the protein-coding genes (primary assembly) of release i that the list holds."""
    total = sum(1 for m in pc_masks.values() if (m >> i) & 1)
    found = sum(1 for v in set(values) if (pc_masks.get(v, 0) >> i) & 1)
    return round(found / total, 4) if total else None


def significantly_fewer(fewer, more):
    n = fewer + more
    if fewer <= more:
        return False
    if n <= 1000:
        p = sum(math.comb(n, k) for k in range(fewer, n + 1)) / 2 ** n
    else:  # normal approximation of the binomial tail
        z = (fewer - 0.5 - n / 2) / math.sqrt(n / 4)
        p = 0.5 * math.erfc(z / math.sqrt(2))
    return p < LEVEL


def date(values, masks, nrel):
    found = [masks.get(v, 0) for v in dict.fromkeys(values)]
    if not found:
        return None
    bits = np.array([[(m >> i) & 1 for i in range(nrel)] for m in found], dtype=bool)
    counts = bits.sum(axis=0)
    best = int(max(range(nrel), key=lambda i: (counts[i], -i)))  # the earliest where tied, as IDTrack ranks
    band = []
    for i in range(nrel):
        fewer = int((bits[:, best] & ~bits[:, i]).sum())
        more = int((bits[:, i] & ~bits[:, best]).sum())
        if i == best or not significantly_fewer(fewer, more):
            band.append(i)
    return dict(n=len(found), counts=counts, best=best, band=band, found_any=int(bits.any(axis=1).sum()))


def run(frame="census", log=print, force=False):
    rec = (lambda n: CE.rec(n)) if frame == "census" else (lambda n: os.path.join(S.records_root(), frame, n))
    out = rec("overlap.jsonl") + (".new" if force else "")
    if force and os.path.exists(out):
        os.remove(out)  # a new file left by a forced run that stopped
    done = {(r["content"], r["organism"]) for r in CE.read_rows(out)}
    todo = collections.defaultdict(set)
    for r in CE.read_rows(rec("readings.jsonl")):
        if r.get("organism") in ORGANISMS and (r["content_file"], r["organism"]) not in done:
            todo[r["organism"]].add(r["content_file"])
    for org, shas in todo.items():
        rels, ids, names, pc_ids, pc_names = tables(org)
        log(f"{org}: {len(rels)} releases, {len(shas)} contents")
        for sha in sorted(shas):
            doc = CE.get_content(sha)
            row = dict(content=sha, organism=org, releases=rels)
            for kind, masks, pcm in (("ids", ids, pc_ids), ("symbols", names, pc_names)):
                d = date(doc.get(kind) or [], masks, len(rels))
                if d is None:
                    continue
                row[f"{kind}_coding_share"] = coding_share(doc.get(kind) or [], pcm, d["best"])
                row.update({f"{kind}_n": d["n"], f"{kind}_counts": {str(rels[i]): int(c) for i, c in enumerate(d["counts"])},
                            f"{kind}_best": rels[d["best"]], f"{kind}_band": [rels[i] for i in d["band"]],
                            f"{kind}_found_any": d["found_any"]})
            CE.append(out, row)
    if force:
        if not os.path.exists(out):
            open(out, "w").close()
        os.replace(out, rec("overlap.jsonl"))
    return sum(len(v) for v in todo.values())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--frame", default="census", choices=["census", "arrayexpress", "bulk"])
    ap.add_argument("--force", action="store_true", help="date every content again, into a new file")
    a = ap.parse_args(argv)
    print(run(a.frame, force=a.force), "contents dated by overlap")
    return 0


if __name__ == "__main__":
    sys.exit(main())
