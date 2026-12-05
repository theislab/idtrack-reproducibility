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
on the open half only.

For each route (the gene at the unit's place, `place_rule`, the place instrument's gene for its classes `one` and
`dominant`, read from `--place`: the old model's exons carried by the chain, overlapping one gene of the target by exon
bases on the strand or dominated by one; the gene the sequence names, `seq_named`; IDTrack's answer) reach and
rightness are counted apart: the units where the route names exactly one gene; the units where that gene is the
molecules' top gene (the gene of the target that receives most of the unit's single-gene molecules); the units where it
receives at least half of the unit's molecules; and the share of the judged units' molecules the routes' genes receive
(zero where a route names no gene), beside the shares of no gene (none, or not aligned on the newer assembly) and of
several genes, and for the units whose record names a successor, the share its recorded successors receive. A unit is
judged when it holds at least `--threshold` molecules (20, the experiment's floor for a gene, fixed before any of these
units was looked at).

Writes, per fold, `retired/<label>/<organism>_units_<fold>.tsv` (one row per library and unit),
`<organism>_summary_<fold>.tsv` (per library and group) and `<organism>_by_place_class_<fold>.tsv` (the same per
place class). The open half holds every route; the sealed half's files hold place and sequence only and are written
for the judgement after the package is frozen, never read into a report (place is a rule of the engine).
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
        it = _genes(idt.get(g, "")) if fold == "open" else None
        row = dict(library=library, a=a, b=S.TARGET, gene_id=g, fold=fold, molecules=n, judged=n >= threshold,
                   in_sequence_table=r is not None, last_release=r["release"] if r is not None else "",
                   record=r["record"] if r is not None else "", seq_class=r["seq_class"] if r is not None else "",
                   place_class=pclass, place_gene=";".join(place), sequence_gene=";".join(seq), recorded=";".join(rec),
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
    """Per library and group of judged units (and per `by`): reach (units where a route names one gene), rightness
    (units where that gene is the molecules' top gene; where it receives at least half), and the shares of molecules
    the routes' genes, no gene and several genes receive."""
    out = []
    u = judge(u, routes)
    for name, m in GROUPS.items():
        y = u[m(u) & u["judged"].astype(bool)].assign(group=name)
        for key, j in y.groupby(list(by)):
            mol = j["molecules"].sum()
            row = dict(zip(by, key if isinstance(key, tuple) else (key,)), units_judged=int(len(j)),
                       molecules_judged=int(mol))
            for r, _, mcol in routes:
                row[f"{r}_names"] = int(j[f"{r}_names"].sum())
                row[f"{r}_top"] = int(j[f"{r}_top"].sum())
                row[f"{r}_half"] = int(j[f"{r}_half"].sum())
                row[f"{r}_share_molecules"] = float(pd.to_numeric(j[mcol], errors="coerce").fillna(0).sum() / mol) if mol else np.nan
            for k in ("to_recorded", "to_no_gene", "to_several"):
                row[k.replace("to_", "share_")] = float(j[k].sum() / mol) if mol else np.nan
            out.append(row)
    return pd.DataFrame(out)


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
    # the open half: every route, IDTrack's included; the sealed half: place and sequence only, written, not read
    for fold in ("open", "sealed"):
        f = u[u["fold"] == fold]
        routes = ROUTES if fold == "open" else ROUTES[:2]
        if fold == "sealed":
            f = f.drop(columns=["idtrack_answer", "to_idtrack"])
        f.to_csv(os.path.join(out, f"{a.organism}_units_{fold}.tsv"), sep="\t", index=False)
        summary(f, routes).to_csv(os.path.join(out, f"{a.organism}_summary_{fold}.tsv"), sep="\t", index=False)
        summary(f, routes, by=("library", "group", "place_class")).to_csv(
            os.path.join(out, f"{a.organism}_by_place_class_{fold}.tsv"), sep="\t", index=False)
    print(out)


if __name__ == "__main__":
    main()
