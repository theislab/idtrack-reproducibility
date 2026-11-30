"""The cis and trans calls of the task `pqtl` by each route (a table of the task's own, for one version of IDTrack).

    python -m idtrack_reproducibility.experiments.crossmodal.pqtl.calls <label>

A row is `cis` when its sentinel variant lies within 1 Mb of the transcription start, on GRCh37 (Ensembl 75's gene
table), of a gene the route answers, else `trans`; `no_gene` where the route answers none, `no_place` where none of
its genes is a gene of 75. Per route (the scored lines of `scores/<label>/pqtl/lines.tsv.gz`; IDTrack's on the open
half only; every other route on all rows and on the open half), against the truth's call: the same call, another call, no call. Writes `scores/<label>/pqtl/calls.tsv`.
"""
import sys

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C

TASK, ORG, WINDOW = "pqtl", "homo_sapiens", 1_000_000


def tss75():
    g = C.ensembl_genes(ORG, 75, primary=False)
    return {gid: (c, int(s) if st == "+" else int(e)) for gid, c, s, e, st in
            zip(g["gene_id"], g["seqname"], g["start"], g["end"], g["strand"])}


def call(genes, chrom, pos, places):
    if not genes:
        return "no_gene"
    pl = [places[x] for x in genes if x in places]
    if not pl:
        return "no_place"
    return "cis" if any(c == chrom and abs(t - pos) <= WINDOW for c, t in pl) else "trans"


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        sys.exit(__doc__)
    label = argv[0]
    rows = C.read_tsv(C.tables(TASK, "rows.tsv.gz")).set_index("row")
    units = C.read_tsv(C.tables(TASK, "units.tsv.gz")).set_index("row")
    lines = C.read_tsv(C.scores(label, TASK, "lines.tsv.gz"))
    lines = lines[lines["class"] != "sealed"]
    places = tss75()
    truth = {r: call(C.split(t), rows.loc[r, "chrom"], int(float(rows.loc[r, "pos"])), places)
             for r, t in zip(units.index, units["truth"]) if units.loc[r, "truth_status"] == "decided"}
    out = []
    halves = [("all", lines[~lines["role"].str.startswith("idtrack")]), ("open", lines[lines["fold"] == "open"])]
    for half, ld in halves:
        out += _count(ld, half, truth, rows, places)
    C.write_tsv(pd.DataFrame(out), C.scores(label, TASK, "calls.tsv"))
    print(pd.DataFrame(out).to_string())


def _count(lines, half, truth, rows, places):
    out = []
    for (route, role), d in lines.groupby(["route", "role"]):
        c = {"same": 0, "other": 0, "no_call": 0}
        n = 0
        for r, a in zip(d["row"], d["answer"]):
            if r not in truth or truth[r] not in ("cis", "trans"):
                continue
            n += 1
            got = call(C.split(a), rows.loc[r, "chrom"], int(float(rows.loc[r, "pos"])), places)
            c["same" if got == truth[r] else "no_call" if got in ("no_gene", "no_place") else "other"] += 1
        cis = sum(1 for r in d["row"] if truth.get(r) == "cis")
        lost_cis = sum(1 for r, a in zip(d["row"], d["answer"]) if truth.get(r) == "cis" and
                       call(C.split(a), rows.loc[r, "chrom"], int(float(rows.loc[r, "pos"])), places) != "cis")
        out.append(dict(route=route, role=role, half=half, rows=n, same=c["same"], other=c["other"], no_call=c["no_call"],
                        cis_by_truth=cis, cis_not_called=lost_cis))
    return out


if __name__ == "__main__":
    main()
