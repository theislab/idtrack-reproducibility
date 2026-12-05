"""The units of the task `network` and their truth by the network's own sequences.

    python -m idtrack_reproducibility.experiments.crossmodal.network.units [--threads <n>]

One unit per protein of every table (`tables/network/tables.tsv`: a version and an organism): the table is
`v<version>:<organism>`, the row and the fold's unit the protein id (the network's name without its taxon prefix),
the cluster the table; `id` the network's name as written, `name` its preferred name; `id_status`, for an Ensembl
protein id: `live` (a translation of the target), else from the target release's record of retired ids
(`stable_id_event`): `replaced` (a later id is recorded for it) or `withdrawn` (none is), `unknown` for an id Ensembl's
record does not hold. The truth (`proteomes/sequence.py`) of the network's sequence of the protein. Writes
`tables/network/units.tsv.gz` (with `version`); DIAMOND's files in `tables/network/diamond/<organism>/`.
"""
import argparse
import glob
import gzip

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.network import fetch as F
from idtrack_reproducibility.experiments.crossmodal.proteomes import sequence as SQ

TASK = "network"


def info(v, org):
    """{protein id: preferred name} of a table."""
    out = {}
    with C.open_text(C.raw(TASK, F.path(v, org, "info"))) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out[f[0].split(".", 1)[1]] = f[1]
    return out


def sequences(v, org):
    with C.open_text(C.raw(TASK, F.path(v, org, "sequences"))) as fh:
        return {h.split()[0].split(".", 1)[1]: s for h, s in SQ.read_fasta(fh)}


def retired(org):
    """{retired stable id: `replaced` or `withdrawn`} from the target release's record of the organism."""
    p = glob.glob(C.truth(org, "core", f"{org}_core_{C.TARGET}_*.stable_id_event.txt.gz"))
    out = {}
    if not p:
        return out
    with gzip.open(p[0], "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            old, new = f[0], f[2]
            if old in ("\\N", "") or old == new:
                continue
            if new not in ("\\N", ""):
                out[old] = "replaced"
            else:
                out.setdefault(old, "withdrawn")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args(argv)
    tabs = C.read_tsv(C.tables(TASK, "tables.tsv"))
    out = []
    for org, t in tabs.groupby("organism"):
        trans = SQ.Translations(SQ.translations_file(TASK, org), org)
        ret = retired(org)
        per, seqs = [], {}
        for v in t["version"]:
            names, sq = info(v, org), sequences(v, org)
            for p, n in names.items():
                key = SQ.digest(sq.get(p, ""))
                seqs[key] = sq.get(p, "")
                per.append(dict(version=v, row=p, name=n, seq=key))
        truth = SQ.truth_of(seqs, trans, C.tables(TASK, "diamond", org), "proteins", threads=a.threads)
        d = pd.DataFrame(per)
        tax = C.TAXON[org]
        d["organism"], d["table"] = org, [f"v{v}:{org}" for v in d["version"]]
        d["id"] = [f"{tax}.{p}" for p in d["row"]]
        d["id_db"] = ["ensembl_protein" if C.kind(p) == "ensembl_protein" else C.kind(p) for p in d["row"]]
        d["id_kind"] = [C.kind(x) for x in d["id"]]
        d["id_status"] = ["live" if C.base(p) in trans.tr else ret.get(C.base(p), "unknown") for p in d["row"]]
        k = [truth.get(s, ("no_sequence", frozenset(), frozenset())) for s in d["seq"]]
        d["truth_kind"], d["truth"] = [x[0] for x in k], [C.join(x[1]) for x in k]
        d["truth_status"] = ["decided" if x[1] else "undecided" for x in k]
        out.append(d.drop(columns=["seq"]))
        print(org, len(d), d.groupby("version")["truth_status"].value_counts().to_dict(), flush=True)
    u = pd.concat(out, ignore_index=True)
    u["task"], u["target_release"], u["truth_by"], u["near"] = TASK, str(C.TARGET), "sequence", ""
    u["unit"], u["cluster"] = u["row"], u["table"]
    u["fold"] = [C.fold_of(x) for x in u["unit"]]
    C.write_tsv(u, C.tables(TASK, "units.tsv.gz"), C.UNIT_COLUMNS)
    print(len(u), "units")


if __name__ == "__main__":
    main()
