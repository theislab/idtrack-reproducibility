"""Retired gene ids judged by their molecules across the change of assembly (docs/experiments/recount.md, "Retired ids
by molecules").

    python -m idtrack_reproducibility.experiments.recount.retired --organism <organism> --label <label>
        --answers <the sequence experiment's answers.tsv of the organism> [--threshold 20]

For every library of the organism counted on both sides of its change of assembly, the pair from the older assembly's
last release to 115 (human 75 to 115, mouse 102 to 115). The units: the gene ids of the older release that 115 no
longer lists and that hold molecules in the library at the older release. Each unit's line of the sequence
experiment's per-id table (`answers.tsv`; its last release, the record's tier `record`: `gene`, `transcript_or_
translation` or `none`; the gene its transcripts align to at 115, `seq_named`; the gene at its place carried by
Ensembl's chain file, `place_rule`; the record's successors, `walk` and `tier2`) is read; its IDTrack answers are
not: IDTrack's answer is this experiment's own (`routes/<organism>/<a>_115/idtrack_<label>.tsv`), read on the open
half only.

Per unit, the share of its molecules (in the called cells of the older alignment) that 115 assigns to (a) the gene at
its place (`place_rule`), (b) the gene its sequence names (`seq_named`), (c) IDTrack's single answer (open half),
(d) no gene (none, or not aligned on the newer assembly), and to several genes; for the units whose record names a
successor, the share its recorded successors receive. A unit is judged when it holds at least `--threshold`
molecules (20, the experiment's floor for a gene, fixed before any of these units was looked at). Writes
`retired/<label>/<organism>_units.tsv` (one row per library and unit, with its fold; the IDTrack columns empty on the
sealed half) and `retired/<label>/<organism>_summary.tsv` (per library and group of units: the counts of units with
molecules and judged, and the molecule-weighted shares over the judged units; IDTrack's on the open half).
"""
import argparse
import os

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.recount import layout as LY
from idtrack_reproducibility.experiments.recount import run as RN
from idtrack_reproducibility.experiments.recount import sources as S

COLUMNS = ("gene_id", "release", "record", "seq_class", "seq_named", "place_rule", "walk", "tier2")  # no IDTrack column
NO_GENE = ("none", "unaligned")


def _genes(v):
    return [x for x in str(v).split(";") if x and x != "nan"]


def share(t, genes):
    """The molecules a unit's truth rows (`b`, `molecules`) give to exactly these genes (b's single-gene molecules)."""
    return int(t.loc[t["b"].isin(genes), "molecules"].sum()) if genes else 0


def last_old_release(organism):
    """The last release of the organism's older assembly (human 75, mouse 102)."""
    old = [x for x in S.assemblies(organism) if max(S.RELEASES[(organism, x)]) < S.TARGET][0]
    return max(S.RELEASES[(organism, old)])


def units(library, organism, label, answers, threshold):
    a = last_old_release(organism)
    td = RN.truth_dir(library, a, S.TARGET, "exon50")
    t = pd.read_parquet(os.path.join(td, "table.parquet"))
    gb, _ = RN.genes(organism, S.assembly_of(organism, S.TARGET), S.TARGET)
    alive = set(gb["gene_id"])
    t = t[~t["a_gene"].isin(alive)]
    ans = answers.sort_values("release").groupby("gene_id").tail(1).set_index("gene_id")
    idt = pd.read_csv(os.path.join(RN.routes_dir(organism, a, S.TARGET), f"idtrack_{label}.tsv"), sep="\t",
                      dtype=str, keep_default_na=False).set_index("a_gene")["answers"]
    rows = []
    for g, x in t.groupby("a_gene"):
        n = int(x["molecules"].sum())
        r = ans.loc[g] if g in ans.index else None
        fold = FO.fold(g)
        place = _genes(r["place_rule"]) if r is not None else []
        seq = _genes(r["seq_named"]) if r is not None else []
        rec = (_genes(r["walk"]) + _genes(r["tier2"])) if r is not None else []
        it = _genes(idt.get(g, "")) if fold == "open" else None
        row = dict(library=library, a=a, b=S.TARGET, gene_id=g, fold=fold, molecules=n, judged=n >= threshold,
                   in_sequence_table=r is not None, last_release=r["release"] if r is not None else "",
                   record=r["record"] if r is not None else "", seq_class=r["seq_class"] if r is not None else "",
                   place_gene=";".join(place), sequence_gene=";".join(seq), recorded=";".join(rec),
                   to_place=share(x, place) if len(place) == 1 else 0,
                   to_sequence=share(x, seq) if len(seq) == 1 else 0,
                   to_recorded=share(x, rec),
                   to_no_gene=int(x.loc[x["b"].isin(NO_GENE), "molecules"].sum()),
                   to_several=int(x.loc[x["b"] == "several", "molecules"].sum()),
                   top_gene=x[~x["b"].isin(NO_GENE + ("several",))].sort_values("molecules").tail(1)["b"].tolist()[:1],
                   idtrack_answer=";".join(it) if it is not None else "",
                   to_idtrack=(share(x, it) if it is not None and len(it) == 1 else 0) if it is not None else None)
        row["top_gene"] = row["top_gene"][0] if row["top_gene"] else ""
        rows.append(row)
    return pd.DataFrame(rows)


def summary(u):
    out = []
    groups = {"record_ends": lambda x: x["record"] == "none",
              "recorded_successor": lambda x: x["record"].isin(["gene", "transcript_or_translation"]),
              "not_in_sequence_table": lambda x: ~x["in_sequence_table"].astype(bool)}
    for lib, x in u.groupby("library"):
        for name, m in groups.items():
            y = x[m(x)]
            j = y[y["judged"]]
            mol = j["molecules"].sum()
            row = dict(library=lib, group=name, units_with_molecules=int(len(y)), units_judged=int(len(j)),
                       molecules_judged=int(mol))
            for k in ("to_place", "to_sequence", "to_recorded", "to_no_gene", "to_several"):
                row[k.replace("to_", "share_")] = float(j[k].sum() / mol) if mol else np.nan
            jo = j[j["fold"] == "open"]
            mo = jo["molecules"].sum()
            row["units_judged_open"] = int(len(jo))
            row["share_idtrack_open"] = float(jo["to_idtrack"].sum() / mo) if mo else np.nan
            row["share_place_open"] = float(jo["to_place"].sum() / mo) if mo else np.nan
            row["share_sequence_open"] = float(jo["to_sequence"].sum() / mo) if mo else np.nan
            for k in ("to_place", "to_sequence"):
                per = (j[k] / j["molecules"])
                row[k.replace("to_", "units_half_")] = int((per >= 0.5).sum())
            out.append(row)
    return pd.DataFrame(out)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.recount.retired")
    ap.add_argument("--organism", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--answers", required=True, help="the sequence experiment's per-id table of the organism")
    ap.add_argument("--threshold", type=int, default=20)
    a = ap.parse_args(argv)
    answers = pd.read_csv(a.answers, sep="\t", dtype=str, keep_default_na=False, usecols=list(COLUMNS))
    answers["release"] = answers["release"].astype(int)
    libs = [x for x, v in S.LIBRARIES.items() if v["organism"] == a.organism]
    old = last_old_release(a.organism)
    u = pd.concat([units(x, a.organism, a.label, answers, a.threshold) for x in libs
                   if os.path.exists(os.path.join(RN.truth_dir(x, old, S.TARGET, "exon50"), "table.parquet"))],
                  ignore_index=True)
    out = LY.path("retired", a.label)
    os.makedirs(out, exist_ok=True)
    u.to_csv(os.path.join(out, f"{a.organism}_units.tsv"), sep="\t", index=False)
    summary(u).to_csv(os.path.join(out, f"{a.organism}_summary.tsv"), sep="\t", index=False)
    print(os.path.join(out, f"{a.organism}_summary.tsv"))


if __name__ == "__main__":
    main()
