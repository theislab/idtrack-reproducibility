"""A gene-level walk of Ensembl's stable-id history (the target's core dump), by this script's own rule, to check the
record tier the sequence experiment's tables rest on: for each retired id (queries.tsv.gz, at its last release L), does
a chain of gene events in sessions after L lead to an id listed in the target's GTF? Compared with
scores_0.2.0/answers.tsv `record` (gene / transcript_or_translation / none).

Usage: python recordwalk.py <organism> [<organism> ...]

Reads, in the data root: truth/<organism>/core/<organism>_core_116_*.{stable_id_event,mapping_session}.txt.gz;
truth/<organism>/gtf/genes_116.tsv.gz (or experiments/sequence/derived/<organism>/exons/116.tsv.gz);
experiments/sequence/products/full/<organism>/{queries.tsv.gz, scores_0.2.0/answers.tsv}.
Writes out/recordwalk_<organism>.tsv in the output folder (column my_gene_tier: this walk's successor set).
"""
import glob
import sys
from collections import defaultdict

import pandas as pd

from common import DATA, out_folder

ROOT = str(DATA)
SEQ = f"{ROOT}/experiments/sequence/products/full"
OUT = out_folder("record") / "out"
OUT.mkdir(parents=True, exist_ok=True)
TARGET = 116


def main(org):
    core = glob.glob(f"{ROOT}/truth/{org}/core/{org}_core_{TARGET}_*.stable_id_event.txt.gz")[0]
    ms = core.replace("stable_id_event", "mapping_session")
    ev = pd.read_csv(core, sep="\t", header=None, dtype=str,
                     names=["old", "ov", "new", "nv", "session", "type", "score"])
    se = pd.read_csv(ms, sep="\t", header=None, dtype=str,
                     names=["session", "old_db", "new_db", "old_rel", "new_rel", "old_asm", "new_asm", "created"])
    se["new_rel_i"] = pd.to_numeric(se.new_rel, errors="coerce")
    se["old_rel_i"] = pd.to_numeric(se.old_rel, errors="coerce")
    ev = ev[(ev.type == "gene") & (ev.old != "\\N") & (ev.new != "\\N") & (ev.old != ev.new)]
    ev = ev.merge(se[["session", "old_rel_i", "new_rel_i"]], on="session", how="left")
    succ = defaultdict(list)
    for r in ev.itertuples(index=False):
        succ[r.old].append((r.new, r.old_rel_i, r.new_rel_i))
    gt = pd.read_csv(glob.glob(f"{ROOT}/truth/{org}/gtf/genes_{TARGET}.tsv.gz")[0]
                     if glob.glob(f"{ROOT}/truth/{org}/gtf/genes_{TARGET}.tsv.gz") else
                     f"{ROOT}/experiments/sequence/derived/{org}/exons/{TARGET}.tsv.gz", sep="\t", usecols=["gene_id"])
    at_target = set(gt.gene_id)
    q = pd.read_csv(f"{SEQ}/{org}/queries.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    q = q[q.roles.str.contains("retired")]
    last = {}
    for r in q.itertuples(index=False):
        last[r.gene_id] = max(last.get(r.gene_id, 0), int(r.release))

    def reaches(g, after, seen):
        out = set()
        for y, orel, nrel in succ.get(g, ()):
            if nrel != nrel or nrel <= after:  # a session before or at the id's last listing
                continue
            if y in at_target:
                out.add(y)
            elif y not in seen:
                seen.add(y)
                out |= reaches(y, max(nrel - 1, last.get(y, nrel - 1)), seen)
        return out

    sc = pd.read_csv(f"{SEQ}/{org}/scores_0.2.0/answers.tsv", sep="\t", dtype=str, keep_default_na=False,
                     usecols=["gene_id", "release", "record", "region", "walk"])
    rows = []
    for r in sc.itertuples(index=False):
        got = reaches(r.gene_id, int(r.release), {r.gene_id})
        rows.append((r.gene_id, r.release, r.region, r.record, ";".join(sorted(got)), r.walk))
    d = pd.DataFrame(rows, columns=["gene_id", "release", "region", "record", "my_gene_tier", "walk"])
    d.to_csv(f"{OUT}/recordwalk_{org}.tsv", sep="\t", index=False)
    p = d[d.region == "primary"]
    mine = p.my_gene_tier != ""
    print(org, "primary", len(p))
    print(pd.crosstab(p.record, mine.map({True: "walk_reaches", False: "walk_none"})))
    same = (p.my_gene_tier == p.walk.str.replace(",", ";")).sum()
    print("this walk's successor set equal to the stored walk's genes", same, "of", len(p))


if __name__ == "__main__":
    for o in sys.argv[1:]:
        main(o)
