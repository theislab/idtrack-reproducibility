"""The dating of each table of the task `network`, checked sequence for sequence (for one version of IDTrack).

    python -m idtrack_reproducibility.experiments.crossmodal.network.dating <label>

For each table: the release or range IDTrack finds for the table's own protein ids (`answers/<label>/network__dating_*
.tsv`, the reading `idtrack_dated`), its band and margin; Ensembl's translations of one release, the range's newest
(`release_checked`; a file of translations is of one release; fetched once into `raw/network/ensembl/`); the table's
proteins whose id is a translation of that release, and those whose translation there is the network's own sequence;
the same at the target release. Writes `scores/<label>/network/dating.tsv`, published as a measure of the tables
over both halves of the fold with IDTrack's dating as the instrument (`steps.INSTRUMENT`): a table is dated from all
its ids, and its proteins are counted whatever their half.
"""
import glob
import sys

import pandas as pd

from idtrack_reproducibility.experiments import bands as B
from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.network import units as U
from idtrack_reproducibility.experiments.crossmodal.proteomes import sequence as SQ

TASK = "network"


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        sys.exit(__doc__)
    label = argv[0]
    dating = pd.concat([C.read_tsv(p) for p in sorted(glob.glob(C.answers(label, f"{TASK}__dating_*.tsv")))
                        if len(C.read_tsv(p))], ignore_index=True)
    tabs = C.read_tsv(C.tables(TASK, "tables.tsv"))
    out, cache = [], {}
    for v, org in zip(tabs["version"], tabs["organism"]):
        table = f"v{v}:{org}"
        d = dating[(dating["table"] == table) & (dating["reading"] == "idtrack_dated")]
        if d.empty:
            continue
        d = d.iloc[0]
        seqs = {C.base(p): SQ.norm(s) for p, s in U.sequences(v, org).items()}
        checked = B.newest(d["release"])  # the range's newest release: translations are of one release
        row = dict(table=table, version=v, organism=org, proteins=len(seqs), band=d["band"], margin=d["margin"],
                   release=d["release"], release_checked=checked)
        for key, rel in (("found", checked), ("target", str(C.TARGET))):
            if not rel:
                continue
            rel = int(rel)
            if (org, rel) not in cache:
                path = SQ.translations_file(TASK, org, rel) or SQ.fetch_translations(TASK, org, rel)
                cache[(org, rel)] = SQ.protein_sequences(path) if path else {}
            tr = cache[(org, rel)]
            row[f"ids_at_{key}"] = sum(1 for p in seqs if p in tr)
            row[f"identical_at_{key}"] = sum(1 for p, s in seqs.items() if tr.get(p) == s)
        out.append(row)
        print(row, flush=True)
    C.write_tsv(pd.DataFrame(out), C.scores(label, TASK, "dating.tsv"))


if __name__ == "__main__":
    main()
