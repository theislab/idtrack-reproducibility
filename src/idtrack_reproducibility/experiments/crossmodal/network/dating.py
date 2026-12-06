"""The dating of each table of the task `network`, checked sequence for sequence (for one version of IDTrack).

    python -m idtrack_reproducibility.experiments.crossmodal.network.dating <label>

For each table: the release or range IDTrack finds for the table's own protein ids (`answers/<label>/network__dating_*
.tsv`, the reading `idtrack_dated`), its band and margin (the table's dating, published whole in `scores/<label>/
dating.tsv`); Ensembl's translations of one release, the range's newest (`release_checked`; a file of translations is
of one release; fetched once into `raw/network/ensembl/`); the table's proteins whose id is a translation of that
release, and those whose translation there is the network's own sequence; the same at the target release. The check
judges IDTrack's dating protein by protein, so its counts are written for the open half, the sealed half and both
(`fold.halves` over the table's proteins, their units and halves from `tables/network/units.tsv.gz`; column `half`),
each row with its judged units (the proteins with a sequence) and the units left out as seen (`left_out_seen`). Writes
`scores/<label>/network/dating.tsv`, the open half, and its sealed twin `dating_sealed.tsv`, the sealed half and both
(and every half of an organism on which nothing was developed; `common.write_halves`).
"""
import glob
import sys

import pandas as pd

from idtrack_reproducibility.experiments import bands as B
from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.network import units as U
from idtrack_reproducibility.experiments.crossmodal.proteomes import sequence as SQ

TASK = "network"


def check(seqs, tr):
    """(ids, identical): the proteins of `seqs` ({id: sequence}) whose id is a translation of `tr` ({id: sequence}),
    and those whose translation there is the protein's own sequence."""
    return sum(1 for p in seqs if p in tr), sum(1 for p, s in seqs.items() if tr.get(p) == s)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        sys.exit(__doc__)
    label = argv[0]
    dating = pd.concat([C.read_tsv(p) for p in sorted(glob.glob(C.answers(label, f"{TASK}__dating_*.tsv")))
                        if len(C.read_tsv(p))], ignore_index=True)
    tabs = C.read_tsv(C.tables(TASK, "tables.tsv"))
    units = C.read_tsv(C.tables(TASK, "units.tsv.gz"))
    out, cache = [], {}
    for v, org in zip(tabs["version"], tabs["organism"]):
        table = f"v{v}:{org}"
        d = dating[(dating["table"] == table) & (dating["reading"] == "idtrack_dated")]
        if d.empty:
            continue
        d = d.iloc[0]
        seqs = {C.base(p): SQ.norm(s) for p, s in U.sequences(v, org).items()}
        mine = units[units["table"] == table].drop_duplicates("row")
        mine = mine[mine["row"].map(C.base).isin(seqs)].reset_index(drop=True)
        masks, left = C.half_masks(mine)
        checked = B.newest(d["release"])  # the range's newest release: translations are of one release
        for key, rel in (("found", checked), ("target", str(C.TARGET))):
            if rel and (org, int(rel)) not in cache:
                path = SQ.translations_file(TASK, org, int(rel)) or SQ.fetch_translations(TASK, org, int(rel))
                cache[(org, int(rel))] = SQ.protein_sequences(path) if path else {}
        for half, m in masks.items():
            part = {C.base(p): seqs[C.base(p)] for p in mine.loc[m, "row"]}
            row = dict(table=table, version=v, organism=org, half=half, proteins=len(part), band=d["band"],
                       margin=d["margin"], release=d["release"], release_checked=checked,
                       judged_units=int(mine.loc[m, "unit"].nunique()),
                       left_out_seen=0 if half == "open" else int(mine.loc[left, "unit"].nunique()))
            for key, rel in (("found", checked), ("target", str(C.TARGET))):
                if rel:
                    row[f"ids_at_{key}"], row[f"identical_at_{key}"] = check(part, cache[(org, int(rel))])
            out.append(row)
        print(table, flush=True)
    df = pd.DataFrame(out)
    C.write_halves(df, C.scores(label, TASK, "dating.tsv"), [True] * len(df),
                   organisms=list(df["organism"]) if len(df) else None)


if __name__ == "__main__":
    main()
