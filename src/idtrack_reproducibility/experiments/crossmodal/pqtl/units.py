"""The units of the task `pqtl` and their truth by the target's own sequence.

    python -m idtrack_reproducibility.experiments.crossmodal.pqtl.units

Reads Supplementary Table 4 of the study (`pqtl/xlsx.py`): one row per protein QTL (`Locus ID`), its aptamer
(`SOMAmer ID`, whose label part, the text before its three numeric fields with `.` read as `-`, is the platform's gene
label), its target accessions; a row is a locus and an aptamer (`<Locus ID>:<SOMAmer ID>`) (`UniProt`), its sentinel variant's place on GRCh37 and the study's own call. Writes
`tables/pqtl/rows.tsv.gz` (every row, with `targets`: the number of target accessions) and
`tables/pqtl/units.tsv.gz`: the rows of one target accession (`common.UNIT_COLUMNS`; the fold's unit the accession,
the cluster the row: one table, so every interval is over rows), the truth by the accession's sequence
(`proteomes/sequence.py`).
"""
import re

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.pqtl import fetch as F
from idtrack_reproducibility.experiments.crossmodal.pqtl import xlsx
from idtrack_reproducibility.experiments.crossmodal.proteomes import groups as G
from idtrack_reproducibility.experiments.crossmodal.proteomes import sequence as SQ

TASK, ORG, TABLE = "pqtl", "homo_sapiens", "sun2018_st4"
SHEET = "ST4 - pQTL summary"


def read_rows():
    rows = xlsx.sheet_rows(C.raw(TASK, F.PATH), SHEET)
    head_i = next(i for i, r in enumerate(rows) if r[:2] == ["Locus ID", "SOMAmer ID"])
    head = rows[head_i]
    out = [dict(zip(head, r)) for r in rows[head_i + 1:] if r and re.match(r"^\d+_\d+", r[0])]
    df = pd.DataFrame(out)
    df["label"] = df["SOMAmer ID"].str.replace(r"\.\d+\.\d+\.\d+$", "", regex=True).str.replace(".", "-", regex=False)
    df["accessions"] = [";".join(x for x in re.split(r"[,;]", a.replace(" ", "")) if x) for a in df["UniProt"]]
    df["targets"] = [len(a.split(";")) if a else 0 for a in df["accessions"]]
    df["row"] = df["Locus ID"] + ":" + df["SOMAmer ID"]
    return df.rename(columns={"Locus ID": "locus", "SOMAmer ID": "aptamer", "Chr": "chrom", "Pos": "pos",
                              "cis/ trans": "study_call"})


def main(argv=None):
    df = read_rows()
    C.write_tsv(df[["row", "locus", "aptamer", "label", "accessions", "targets", "chrom", "pos", "study_call"]],
                C.tables(TASK, "rows.tsv.gz"))
    u = df[df["targets"] == 1].copy()
    wanted = {SQ.entry(a) for a in u["accessions"]}
    up = SQ.Uniprot(ORG, wanted, SQ.uniprot_current_file(TASK, ORG), G.unisave_dirs())
    trans = SQ.Translations(SQ.translations_file(TASK, ORG), ORG)
    seqs, how = {}, {}
    for a in sorted(set(u["accessions"])):
        s, h = up.sequence(a)
        how[a] = h
        if s:
            seqs[a] = s
    truth = SQ.truth_of(seqs, trans, C.tables(TASK, "diamond", ORG), "targets")
    kinds = [truth.get(a, ("no_sequence", frozenset(), frozenset())) for a in u["accessions"]]
    out = pd.DataFrame(dict(
        task=TASK, table=TABLE, row=u["row"].values, unit=u["accessions"].values, cluster=u["row"].values,
        organism=ORG, target_release=str(C.TARGET), id=u["accessions"].values, id_db="uniprot",
        id_kind=[C.kind(a) for a in u["accessions"]], id_status=[up.status(a) for a in u["accessions"]],
        name=u["label"].values, truth=[C.join(k[1]) for k in kinds],
        truth_status=["decided" if k[1] else "undecided" for k in kinds], truth_by="sequence", near="",
        truth_kind=[k[0] for k in kinds], seq_source=[how[a] for a in u["accessions"]],
        aptamer=u["aptamer"].values))
    out["fold"] = [C.fold_of(x) for x in out["unit"]]
    C.write_tsv(out, C.tables(TASK, "units.tsv.gz"), C.UNIT_COLUMNS)
    print(len(df), "rows;", len(out), "units of one target;", out["truth_status"].value_counts().to_dict())


if __name__ == "__main__":
    main()
