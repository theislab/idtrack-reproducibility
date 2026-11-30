"""The units of the task `proteomes` and their truth by the leading protein's own sequence.

    python -m idtrack_reproducibility.experiments.crossmodal.proteomes.units [--threads <n>]

One unit per protein group of every table of `tables/proteomes/deposits.tsv` (`groups.read_groups`): the table is
`<deposit>:<file>`, the row the group's place in it, the fold's unit the leading accession as written, the cluster
the deposit. The truth (`sequence.truth_of`) of the leading accession's sequence (`sequence.Uniprot.sequence`):
`decided` with the genes it names; `none` where UniProt deleted the entry and no gene holds its last version;
`undecided` otherwise. Writes `tables/proteomes/units.tsv.gz` (`common.UNIT_COLUMNS`, with `members`, `year`,
`seq_source`, `truth_kind`). DIAMOND's database and hits are kept in `tables/proteomes/diamond/<organism>/`.
"""
import argparse
import os

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.proteomes import groups as G
from idtrack_reproducibility.experiments.crossmodal.proteomes import sequence as SQ

TASK = "proteomes"
UNIPROT_KINDS = ("uniprot", "uniprot_isoform", "uniprot_header")


def id_db(kind):
    return "uniprot" if kind in UNIPROT_KINDS else "ipi" if kind == "ipi" else \
        "ensembl" if kind.startswith("ensembl") else "other"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args(argv)
    deps = G.deposits()
    year = dict(zip(deps["deposit"], deps["year"]))
    rows = []
    for org, dep, tab, path in G.tables(deps):
        for i, (lead, name, members) in enumerate(G.read_groups(path)):
            rows.append(dict(organism=org, deposit=dep, table=f"{dep}:{os.path.basename(tab)}", row=str(i),
                             lead=lead, name=name, members=";".join(members)))
    df = pd.DataFrame(rows)
    out = []
    for org, d in df.groupby("organism"):
        wanted = {SQ.entry(m) for ms in d["members"] for m in ms.split(";")}
        up = SQ.Uniprot(org, wanted, SQ.uniprot_current_file(TASK, org), G.unisave_dirs())
        trans = SQ.Translations(SQ.translations_file(TASK, org), org)
        seqs, how = {}, {}
        for lead in sorted(set(d["lead"])):
            s, h = up.sequence(lead)
            how[lead] = h
            if s:
                seqs[lead] = s
        truth = SQ.truth_of(seqs, trans, C.tables(TASK, "diamond", org), "leads", threads=a.threads)
        d = d.copy()
        d["id_kind"] = [C.kind(x) for x in d["lead"]]
        d["id_db"] = [id_db(k) for k in d["id_kind"]]
        d["id_status"] = [up.status(x) if k in UNIPROT_KINDS else "unknown" for x, k in zip(d["lead"], d["id_kind"])]
        d["seq_source"] = d["lead"].map(how)
        kinds = [truth.get(x, ("no_sequence", frozenset(), frozenset())) for x in d["lead"]]
        d["truth_kind"] = [k[0] for k in kinds]
        d["truth"] = [C.join(k[1]) for k in kinds]
        d["truth_status"] = ["decided" if k[1] else
                             "none" if (h == "unisave_last_version" and k[0] == "no_gene") else "undecided"
                             for k, h in zip(kinds, d["seq_source"])]
        out.append(d)
    u = pd.concat(out, ignore_index=True)
    u["task"], u["target_release"], u["truth_by"], u["near"] = TASK, str(C.TARGET), "sequence", ""
    u["unit"], u["id"], u["cluster"] = u["lead"], u["lead"], u["deposit"]
    u["fold"] = [C.fold_of(x) for x in u["unit"]]
    u["year"] = u["deposit"].map(year)
    C.write_tsv(u.drop(columns=["lead"]), C.tables(TASK, "units.tsv.gz"), C.UNIT_COLUMNS)
    print(len(u), "units;", u.groupby(["organism", "truth_status"]).size().to_dict())


if __name__ == "__main__":
    main()
