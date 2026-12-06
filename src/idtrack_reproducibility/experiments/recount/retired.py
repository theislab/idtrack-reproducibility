"""Retired gene ids judged by their molecules across the change of assembly (docs/experiments/recount.md, "Retired ids
by molecules").

    python -m idtrack_reproducibility.experiments.recount.retired --organism <organism> --label <label>
        --answers <the sequence experiment's answers.tsv of the organism> [--threshold 20]

For every library of the organism counted on both sides of its change of assembly, the pair from the older assembly's
last release to the target release (human from 75, mouse from 102). The units: the gene ids of the older release that
the target no longer lists and that hold molecules in the library at the older release. Each unit's line of the
sequence experiment's per-id table (`answers.tsv`; its last release, the record's tier `record`: `gene`,
`transcript_or_translation` or `none`; the gene its transcripts align to at the target, `seq_named`; the gene at its
place carried by Ensembl's chain file, `place_rule`; the record's successors, `walk` and `tier2`) is read; its IDTrack
answers are not: IDTrack's answer is this experiment's own (`routes/<organism>/<a>_<target>/idtrack_<label>.tsv`), read
for every unit.

For each route (the gene at the unit's place, `place_rule`, the place instrument's gene for its classes `one` and
`dominant`, read from `--place`: the old model's exons carried by the chain, overlapping one gene of the target by exon
bases on the strand or dominated by one; the gene the sequence names, `seq_named`; IDTrack's answer) reach and
rightness are counted apart: the units where the route names exactly one gene; the units where that gene is the
molecules' top gene (the gene of the target that receives most of the unit's single-gene molecules; a tie goes to the
smallest gene id, the ceiling's rule, `score.oracle`, never to the order of the rows); the units where it receives at
least half of the unit's molecules; and the share of the judged units' molecules the routes' genes receive (zero where
a route names no gene), beside the shares of no gene (none, or not aligned on the newer assembly) and of several genes,
and for the units whose record names a successor, the share its recorded successors receive. A unit is judged when it
holds at least `--threshold` molecules (20, the experiment's floor for a gene, fixed before any of these units was
looked at).

Every summary is written for the open half, the sealed half and both (`fold`; `fold.halves`: the sealed half leaves
out the units on the list of what was seen, and each row counts its judged units, `judged_units`, and the units it
left out, `left_out_seen`). Writes `retired/<label>/<organism>_units_<half>.tsv` (one row per library and unit; the
sealed file marks the units seen, `seen`), `<organism>_summary_<half>.tsv` (per library and group) and
`<organism>_by_place_class_<half>.tsv` (the same per place class): the `open` files hold the open half, the `sealed`
files the sealed half and both. Every route is in every file, IDTrack's included; a row states the routes side by
side on the same units, so the rows of the sealed half and of both lie in the sealed files, unpublished until the fold
is opened.
"""
import argparse
import os

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.recount import layout as LY
from idtrack_reproducibility.experiments.recount import run as RN
from idtrack_reproducibility.experiments.recount import score as SC
from idtrack_reproducibility.experiments.recount import sources as S

COLUMNS = ("gene_id", "release", "record", "seq_class", "seq_named", "place_rule", "walk", "tier2")  # no IDTrack column
EXPERIMENT = "recount"  # the fold's list of what was seen (`fold.seen`) is read for this experiment's units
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


def units(library, organism, label, answers, threshold, place_classes=None):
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
        pclass = place_classes.get((g, int(r["release"])), "") if (place_classes is not None and r is not None) else ""
        seq = _genes(r["seq_named"]) if r is not None else []
        rec = (_genes(r["walk"]) + _genes(r["tier2"])) if r is not None else []
        it = _genes(idt.get(g, ""))
        top = SC.oracle(x).get(g, [])
        row = dict(library=library, a=a, b=S.TARGET, gene_id=g, fold=fold, molecules=n, judged=n >= threshold,
                   in_sequence_table=r is not None, last_release=r["release"] if r is not None else "",
                   record=r["record"] if r is not None else "", seq_class=r["seq_class"] if r is not None else "",
                   place_class=pclass, place_gene=";".join(place), sequence_gene=";".join(seq), recorded=";".join(rec),
                   to_place=share(x, place) if len(place) == 1 else 0,
                   to_sequence=share(x, seq) if len(seq) == 1 else 0,
                   to_recorded=share(x, rec),
                   to_no_gene=int(x.loc[x["b"].isin(NO_GENE), "molecules"].sum()),
                   to_several=int(x.loc[x["b"] == "several", "molecules"].sum()),
                   top_gene=top[0] if top else "",
                   idtrack_answer=";".join(it), to_idtrack=share(x, it) if len(it) == 1 else 0)
        rows.append(row)
    return pd.DataFrame(rows)


ROUTES = (("place", "place_gene", "to_place"), ("sequence", "sequence_gene", "to_sequence"),
          ("idtrack", "idtrack_answer", "to_idtrack"))
GROUPS = {"record_ends": lambda x: x["record"] == "none",
          "recorded_successor": lambda x: x["record"].isin(["gene", "transcript_or_translation"])}


def judge(u, routes=ROUTES):
    """Per unit and route: whether the route names exactly one gene, whether that gene is the molecules' top gene
    (the gene of the target that receives most of the unit's single-gene molecules), whether it receives at least half
    of the unit's molecules."""
    u = u.copy()
    for name, gcol, mcol in routes:
        genes = u[gcol].fillna("").astype(str)
        one = (genes != "") & ~genes.str.contains(";", regex=False)
        u[f"{name}_names"] = one
        u[f"{name}_top"] = one & (genes == u["top_gene"].fillna("").astype(str)) & (u["top_gene"].fillna("") != "")
        u[f"{name}_half"] = one & (pd.to_numeric(u[mcol], errors="coerce").fillna(0) >= 0.5 * u["molecules"])
    return u


def summary(u, routes=ROUTES, by=("library", "group")):
    """Per library and group of judged units (and per `by`), for each half (`fold`: open, sealed, both;
    `fold.halves`): reach (units where a route names one gene), rightness (units where that gene is the molecules' top
    gene; where it receives at least half), and the shares of molecules the routes' genes, no gene and several genes
    receive; the units judged (`judged_units`) and those left out as seen (`left_out_seen`)."""
    out = []
    u = judge(u, routes)
    for name, m in GROUPS.items():
        y = u[m(u) & u["judged"].astype(bool)].assign(group=name)
        for key, cell in y.groupby(list(by)):
            ids, folds = cell["gene_id"].tolist(), cell["fold"].tolist()
            for half, i, left in FO.halves(range(len(cell)), EXPERIMENT, lambda k: ids[k], lambda k: folds[k]):
                j = cell.iloc[list(i)]
                row = dict(zip(by, key if isinstance(key, tuple) else (key,)), fold=half, **_counts(j, routes),
                           judged_units=FO.judged_units(j["gene_id"], str), left_out_seen=left)
                out.append(row)
    return pd.DataFrame(out)


def _counts(j, routes):
    """The counts and shares of one cell's judged units."""
    mol = j["molecules"].sum()
    row = dict(units_judged=int(len(j)), molecules_judged=int(mol))
    for r, _, mcol in routes:
        row[f"{r}_names"] = int(j[f"{r}_names"].sum())
        row[f"{r}_top"] = int(j[f"{r}_top"].sum())
        row[f"{r}_half"] = int(j[f"{r}_half"].sum())
        row[f"{r}_share_molecules"] = (float(pd.to_numeric(j[mcol], errors="coerce").fillna(0).sum() / mol)
                                       if mol else np.nan)
    for k in ("to_recorded", "to_no_gene", "to_several"):
        row[k.replace("to_", "share_")] = float(j[k].sum() / mol) if mol else np.nan
    return row


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.recount.retired")
    ap.add_argument("--organism", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--answers", required=True, help="the sequence experiment's per-id table of the organism")
    ap.add_argument("--place", required=True, help="the sequence experiment's place table of the organism (its classes)")
    ap.add_argument("--threshold", type=int, default=20)
    a = ap.parse_args(argv)
    answers = pd.read_csv(a.answers, sep="\t", dtype=str, keep_default_na=False, usecols=list(COLUMNS))
    answers["release"] = answers["release"].astype(int)
    libs = [x for x, v in S.LIBRARIES.items() if v["organism"] == a.organism]
    pl = pd.read_csv(a.place, sep="\t", dtype=str, keep_default_na=False, usecols=["gene_id", "release", "target",
                                                                                    "place_class"])
    pl = pl[pl["target"] == str(S.TARGET)]
    classes = {(g, int(r)): c for g, r, c in zip(pl["gene_id"], pl["release"], pl["place_class"])}
    old = last_old_release(a.organism)
    u = pd.concat([units(x, a.organism, a.label, answers, a.threshold, classes) for x in libs
                   if os.path.exists(os.path.join(RN.truth_dir(x, old, S.TARGET, "exon50"), "table.parquet"))],
                  ignore_index=True)
    out = LY.path("retired", a.label)
    os.makedirs(out, exist_ok=True)
    # every route on every half; the open files hold the open half, the sealed files the halves held out
    # (`fold.held_out`: the sealed half and both, and the open half too of an organism nothing was developed on)
    u["seen"] = u["gene_id"].isin(FO.seen(EXPERIMENT)) & (u["fold"] != "open")
    for name, s in (("summary", summary(u)), ("by_place_class", summary(u, by=("library", "group", "place_class"))),
                    ("units", u)):
        h = s["fold"].map(lambda x: FO.held_out(x, a.organism)).astype(bool) if len(s) else pd.Series(dtype=bool)
        s[~h].drop(columns=["seen"], errors="ignore").to_csv(os.path.join(out, f"{a.organism}_{name}_open.tsv"),
                                                             sep="\t", index=False)
        s[h].to_csv(os.path.join(out, f"{a.organism}_{name}_sealed.tsv"), sep="\t", index=False)
    print(out)


if __name__ == "__main__":
    main()
