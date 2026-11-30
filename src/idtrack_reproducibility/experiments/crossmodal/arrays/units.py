"""The units of the task `arrays` and their truth by the probes' own sequences.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.arrays.units

Per chosen platform (`fetch.choose`): GEO's annotation file gives each probe set its gene symbol and NCBI gene id
(`///` separates several); the AFFX controls are left out. A unit is a probe set with exactly one gene id; the probe
sets with several labels or none are counted in `tables/arrays/kinds.tsv` with the kinds of the platform's own probe
ids and of the labels. The truth (`labels.truth_from_groups`): the gene holding at least half of the probe set's
probes in the platform's orientation (`seqmatch.genes_of_groups`); one gene decides; several or none are undecided
(`truth_class`). Writes `tables/arrays/units.tsv.gz` (`common.UNIT_COLUMNS` and `truth_class`, `probes`,
`annotation_date`, `gene_biotype`).
"""
import collections

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.arrays import fetch as F
from idtrack_reproducibility.experiments.crossmodal.arrays import labels as L
from idtrack_reproducibility.experiments.crossmodal.arrays import seqmatch as M

TASK = "arrays"


def platform_units(c, ncbi, near, biotype):
    gpl, organism = c["gpl"], c["organism"]
    a, date = F.annotation(gpl)
    a = a[~a["ID"].str.startswith("AFFX")]
    probes = C.read_tsv(F.probes_path(gpl))
    size = probes.groupby("probe_set").size().to_dict()
    hits = C.read_tsv(C.tables(TASK, f"hits_{gpl}.tsv.gz"))
    hits["primary"] = hits["primary"] == "True"
    group = dict(zip(probes["probe"], probes["probe_set"]))
    genes_of, strand = M.genes_of_groups(hits, group, size, share=0.5, oriented=True)
    truth = L.truth_from_groups(a["ID"], genes_of)
    labels = ["none" if not g else ("several" if "///" in g or "///" in s else "one")
              for s, g in zip(a["Gene symbol"], a["Gene ID"])]
    kinds = [dict(task=TASK, table=gpl, what="probe_set_id_kind", value=k, count=v)
             for k, v in collections.Counter(C.kind(x) for x in a["ID"]).items()]
    kinds += [dict(task=TASK, table=gpl, what="label", value=k, count=v)
              for k, v in collections.Counter(labels).items()]
    kinds += [dict(task=TASK, table=gpl, what=f"truth_{lab}", value=truth[i][2], count=1)
              for i, lab in zip(a["ID"], labels)]
    kinds += [dict(task=TASK, table=gpl, what="orientation", value=strand, count=1)]
    u = a[[x == "one" for x in labels]]
    rows = []
    for pid, sym, gid in zip(u["ID"], u["Gene symbol"], u["Gene ID"]):
        t, st, cls = truth[pid]
        tg = next(iter(t)) if t else ""
        rows.append(dict(task=TASK, table=gpl, row=pid, unit=gid, fold=C.fold_of(gid), cluster=gpl, organism=organism,
                         target_release=str(C.TARGET), id=gid, id_db="ncbi_gene", id_kind=C.kind(gid),
                         id_status=ncbi.follow(gid)[1], name=sym, truth=C.join(t), truth_status=st,
                         truth_by="sequence", near=C.join(near.get(tg, ())) if tg else "", truth_class=cls,
                         probes=size.get(pid, 0), annotation_date=date, gene_biotype=biotype.get(tg, "")))
    return pd.DataFrame(rows), kinds


def main():
    units, kinds = [], []
    for organism in F.ORGANISMS:
        chosen, _ = F.choose(organism)
        ncbi = C.Ncbi(organism)
        near = L.near_table(organism)
        g = C.ensembl_genes(organism, C.TARGET)
        biotype = dict(zip(g["gene_id"], g["gene_biotype"]))
        for c in chosen:
            u, k = platform_units(c, ncbi, near, biotype)
            units.append(u)
            kinds += k
            print(c["gpl"], len(u), "units", dict(collections.Counter(u["truth_class"])))
    C.write_tsv(pd.concat(units, ignore_index=True), C.tables(TASK, "units.tsv.gz"), C.UNIT_COLUMNS)
    k = pd.DataFrame(kinds).groupby(["task", "table", "what", "value"], as_index=False)["count"].sum()
    C.write_tsv(k, C.tables(TASK, "kinds.tsv"))


if __name__ == "__main__":
    main()
