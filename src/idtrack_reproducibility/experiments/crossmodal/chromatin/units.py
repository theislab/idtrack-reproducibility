"""The units of the task `chromatin` and their truth by place.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.chromatin.units

A unit is a gene of the chromatin tool's gene annotation (`tables/chromatin/annotation_<organism>.tsv`, one table per
organism); its identifier is the annotation's NCBI gene id (the fold's unit), its name the annotation's symbol; its
cluster is the annotation. The target genes are the genes of the RNA reference a same-cell study counts against (the
`Gene Expression` features of 10x's public multiome dataset of the organism: GRCh38-2020-A and mm10-2020-A, whose ids
are Ensembl 98's), written to `tables/chromatin/rna_<organism>.tsv` (id, name).

**The truth by place** (no identifier table): the annotation gene's span against the spans of the RNA reference's
genes in Ensembl 98's gene table (the same assembly: GRCh38, GRCm38), on the same chromosome and strand. A reference
gene overlaps when the overlap is at least half of the shorter of the two spans (`MIN_OVERLAP`); the truth is the
overlapping gene of the largest Jaccard index (overlap over union) when that index is at least `MIN_JACCARD` and no
other overlapping gene comes within `MARGIN` of it; the overlapping genes are `near`. A gene with overlapping genes
none of which passes is `undecided`; a gene that no reference gene touches on its strand at all is `none` (the
reference holds no gene there: the right answer of a join is no partner).
"""
import collections
import os

import h5py
import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.chromatin import export as E
from idtrack_reproducibility.experiments.crossmodal.chromatin import fetch as F

TASK = "chromatin"
TARGET = 98  # the release of the RNA references' genes (GENCODE v32 and vM23)
MIN_OVERLAP, MIN_JACCARD, MARGIN = 0.5, 0.5, 0.05


def rna_table(organism):
    return C.tables(TASK, f"rna_{organism}.tsv")


def rna_genes(organism):
    """The RNA reference's genes (id, name) from the dataset's filtered matrix."""
    with h5py.File(C.raw(TASK, F.dataset_path(organism, "filtered_feature_bc_matrix.h5"))) as f:
        ft = f["matrix/features/feature_type"][:]
        keep = ft == b"Gene Expression"
        ids = [x.decode() for x in f["matrix/features/id"][:][keep]]
        names = [x.decode() for x in f["matrix/features/name"][:][keep]]
    return pd.DataFrame({"id": ids, "name": names})


def place_truth(ann, ref):
    """{annotation row index: (status, truth, near)} by the rule of the module's docstring. `ann`: seqnames ('chr'
    prefix allowed), start, end, strand; `ref`: gene_id, seqname, start, end, strand (1-based inclusive spans)."""
    out = {}
    ref = ref.assign(seqname=ref["seqname"].astype(str))
    by = {k: g for k, g in ref.groupby(["seqname", "strand"])}
    for i, r in ann.iterrows():
        ch = str(r["seqnames"])
        ch = ch[3:] if ch.startswith("chr") else ch
        ch = "MT" if ch == "M" else ch
        g = by.get((ch, r["strand"]))
        s, e = int(r["start"]), int(r["end"])
        if g is None:
            out[i] = ("none", "", "")
            continue
        st, en, ids = g["start"].to_numpy(int), g["end"].to_numpy(int), g["gene_id"].to_numpy()
        m = (st <= e) & (en >= s)
        if not m.any():
            out[i] = ("none", "", "")
            continue
        ov = np.minimum(en[m], e) - np.maximum(st[m], s) + 1
        la, lb = e - s + 1, en[m] - st[m] + 1
        ok = ov >= MIN_OVERLAP * np.minimum(la, lb)
        near = C.join(ids[m][ok])
        if not ok.any():
            out[i] = ("undecided", "", C.join(ids[m]))
            continue
        jac = np.where(ok, ov / (la + lb - ov), -1.0)
        o = np.argsort(-jac, kind="stable")
        best = jac[o[0]]
        second = jac[o[1]] if len(o) > 1 else -1.0
        if best >= MIN_JACCARD and second < best - MARGIN:
            out[i] = ("decided", ids[m][o[0]], near)
        else:
            out[i] = ("undecided", "", near)
    return out


def units_of(organism):
    ann = C.read_tsv(E.table(organism))
    rna = rna_genes(organism)
    C.write_tsv(rna, rna_table(organism))
    g98 = C.ensembl_genes(organism, TARGET, primary=False)
    ref = g98[g98["gene_id"].isin(set(rna["id"]))][["gene_id", "seqname", "start", "end", "strand"]]
    truth = place_truth(ann, ref)
    ncbi = C.Ncbi(organism)
    table = F.ANNOTATIONS[organism]
    rows = []
    for i, r in ann.iterrows():
        st, t, near = truth[i]
        gid = r["gene_id"]
        rows.append(dict(task=TASK, table=table, row=str(i), unit=gid, fold=C.fold_of(gid), cluster=table,
                         organism=organism, target_release=str(TARGET), id=gid, id_db="ncbi_gene",
                         id_kind=C.kind(gid), id_status=ncbi.follow(gid)[1] if gid else "unknown",
                         name=r["symbol"], truth=t, truth_status=st, truth_by="place", near=near,
                         chrom=r["seqnames"], start=r["start"], end=r["end"], strand=r["strand"],
                         ncbi_type=ncbi.type.get(ncbi.follow(gid)[0] or gid, "")))
    return pd.DataFrame(rows)


def main(argv=None):
    u = pd.concat([units_of(o) for o in F.ANNOTATIONS], ignore_index=True)
    C.write_tsv(u, C.tables(TASK, "units.tsv.gz"), C.UNIT_COLUMNS)
    for (t, s), n in collections.Counter(zip(u["table"], u["truth_status"])).items():
        print(t, s, n)


if __name__ == "__main__":
    main()
