"""The cis and trans calls of the task `pqtl` by each route (a table of the task's own, for one version of IDTrack).

    python -m idtrack_reproducibility.experiments.crossmodal.pqtl.calls <label>

A row is `cis` when its sentinel variant lies within 1 Mb of the transcription start, on GRCh37 (Ensembl 75's gene
table), of a gene the route answers, else `trans`; `no_gene` where the route answers none, `no_place` where none of
its genes is a gene of 75. Per route and half (the scored lines of `scores/<label>/pqtl/lines.tsv.gz`; the open half,
the sealed half without the units seen and both, `fold.halves`, with `judged_units` and `left_out_seen`), against the
truth's call: the same call, another call, no call. Writes `scores/<label>/pqtl/calls.tsv`, and the rows of IDTrack's
readings on the sealed half and on both into its sealed twin `calls_sealed.tsv` (`common.write_halves`)."""
import sys

import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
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
    lines = C.read_tsv(C.scores(label, TASK, "lines.tsv.gz")).reset_index(drop=True)
    places = tss75()
    truth = {r: call(C.split(t), rows.loc[r, "chrom"], int(float(rows.loc[r, "pos"])), places)
             for r, t in zip(units.index, units["truth"]) if units.loc[r, "truth_status"] == "decided"}
    out = pd.DataFrame(calls(lines, truth, rows, places))
    pub, _ = C.write_halves(out, C.scores(label, TASK, "calls.tsv"), out["role"].isin(C.IDT_ROLES).to_numpy(),
                            organisms=[ORG] * len(out))
    print(pub[pub["half"] == "open"].to_string())


def calls(lines, truth, rows, places):
    """The rows of the table: per route and half (`common.half_masks`)."""
    masks, left = C.half_masks(lines)
    out = []
    for half in FO.HALVES:
        for d in _count(lines[masks[half]], half, truth, rows, places):
            cell = (lines["route"] == d["route"]).to_numpy()
            d["left_out_seen"] = 0 if half == "open" else C.left_out(lines, cell, left)
            out.append(d)
    return out


def _count(lines, half, truth, rows, places):
    out = []
    for (route, role), d in lines.groupby(["route", "role"]):
        c = {"same": 0, "other": 0, "no_call": 0}
        n, judged = 0, set()
        for r, a, u in zip(d["row"], d["answer"], d["unit"]):
            if r not in truth or truth[r] not in ("cis", "trans"):
                continue
            n += 1
            judged.add(u)
            got = call(C.split(a), rows.loc[r, "chrom"], int(float(rows.loc[r, "pos"])), places)
            c["same" if got == truth[r] else "no_call" if got in ("no_gene", "no_place") else "other"] += 1
        cis = sum(1 for r in d["row"] if truth.get(r) == "cis")
        lost_cis = sum(1 for r, a in zip(d["row"], d["answer"]) if truth.get(r) == "cis"
                       and call(C.split(a), rows.loc[r, "chrom"], int(float(rows.loc[r, "pos"])), places) != "cis")
        out.append(dict(route=route, role=role, half=half, rows=n, same=c["same"], other=c["other"],
                        no_call=c["no_call"], cis_by_truth=cis, cis_not_called=lost_cis, judged_units=len(judged)))
    return out


if __name__ == "__main__":
    main()
