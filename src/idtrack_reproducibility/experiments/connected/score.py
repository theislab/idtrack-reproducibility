"""The classes of Figure 6a: every route's answer for every unit against the truth, with intervals.

**The truth of a unit** (its primary truth named in ``truth_kind``):

- UniProt: a deleted entry's right answer is none (the maker's declaration; its last sequence is read second); a
  secondary accession or an entry name has its primary's genes by UniProt's record; a primary whose record names no
  Ensembl gene is decided by its sequence (the genes of the last release whose translation it is); a live entry
  whose protein no translation encodes is undecided (its gene may remain with another model).
- NCBI gene ids: a withdrawn GeneID's right answer is none; a current or replaced one has the genes NCBI's
  ``gene2ensembl`` pairs its current GeneID with; otherwise undecided.
- RefSeq protein accessions (curated ``NP_`` and predicted ``XP_`` apart): an accession removed from RefSeq has none
  (the maker's declaration; sequence second); a current one has its GeneID's genes.
- Where no truth decides, the unit is ``undecided``: a counted class, never left out.

**One rule scores one answer** (a set of genes of the last release, possibly empty) against a truth of genes or none:
right when the answer is not empty and every answered gene is in the truth (a tie is right only if all its genes
are); ``tie_with_right`` when a tie holds a gene of the truth and another (counted wrong); ``other_gene`` when no
answered gene is in the truth; ``answered_truth_none``; ``rightly_unanswered``; ``wrongly_unanswered``.

**Routes**, each stored per unit under one schema (``derived/score/answers_<organism>.tsv.gz``): ``today_table``
(Ensembl's cross-references of the last release: the units are, by their definition, attached there to no gene; the
BioMart tables of that release in the truth folder are read to check it); ``release_walk`` (the release-aware
baseline: the genes the identifier's own last release attached it to, then Ensembl's record of gene events walked
to the last release, the harness's walk); ``idtrack_recorded`` (inferred links off, ``inference=False``) and ``idtrack_inferred``
(the default). The database's own service is shown as reach beside them: for UniProt and NCBI its answer is the
record itself, which is the truth, so it is not scored against it.

**Every summary is written for the open half, the sealed half and both** (``fold.halves``; column ``fold``), each cell
with its judged units (units whose truth decides) and the units left out of the sealed half as seen
(``seen_left_out``); every row held out (``fold.held_out``), of every route, lies in each summary's sealed twin
(``<name>_sealed.tsv``), the open half's rows in the published file (``experiments/sealed_twin.py``): the units are
the census's, drawn from IDTrack's graph, so a summary's file holds the open half alone and no row over both halves.
The truths' own crossing (record against sequence, ``crossing_<organism>.tsv``), which uses no answer of IDTrack,
counts the census's units on both halves, with the graph as the instrument. Intervals: Wilson for shares; a
bootstrap over the clusters (the gene the identifier was last attached to; 1,000 draws, seed 20261130, one stream per
half).

    python -m idtrack_reproducibility.experiments.connected.score <organism> <idtrack version>
"""
import math
import os
import sys

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as ST
from idtrack_reproducibility.experiments.connected import common as C

CLASSES = ("right", "tie_with_right", "other_gene", "answered_truth_none", "rightly_unanswered", "wrongly_unanswered",
           "undecided")
BOOT = 1000
SEED = 20261130
EXPERIMENT = "connected"
# The sources each route reads (`experiments/composed.py`; IDTrack's routes are IDTrack's by name): Ensembl's
# cross-references of the last release, and the release-aware walk of Ensembl's record: one source each, none composed.
ROUTE_SOURCES = {"today_table": ("ensembl",), "release_walk": ("ensembl",)}


def wilson(k, n, z=1.959964):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)


def classify(answer, truth_kind, truth_genes):
    a = C.split_set(answer)
    if truth_kind == "undecided":
        return "undecided"
    if truth_kind == "none":
        return "answered_truth_none" if a else "rightly_unanswered"
    t = C.split_set(truth_genes)
    if not a:
        return "wrongly_unanswered"
    if a <= t:
        return "right"
    return "tie_with_right" if a & t else "other_gene"


def unit_truth(r):
    """(truth_kind, truth_genes, truth_source) of one unit (see the module's text)."""
    fam, st = r.family, r.record_status
    if r.record_answer == "none":
        return "none", "", "record_declared_none"
    if r.record_answer == "genes":
        return "genes", r.record_genes, "record"
    if fam in C.PROTEIN_FAMILIES and r.sequence_match in ("exact", "similar") and r.sequence_genes:
        return "genes", r.sequence_genes, "sequence"
    if fam in C.PROTEIN_FAMILIES and r.sequence_match == "none" and st == "primary":
        # a live entry whose protein no translation of the last release encodes: its gene may still be there with
        # another model, or gone; neither the record nor the sequence decides
        return "undecided", "", "live_entry_no_translation"
    return "undecided", "", "none_decides"


def biomart_table(organism, family):
    name = {"uniprot_reviewed": "swissprot.tsv", "uniprot_unreviewed": "sptrembl.tsv", "ncbi_gene": "entrez.tsv",
            "refseq_protein": "refseq_peptide.tsv", "refseq_protein_predicted": "refseq_peptide_predicted.tsv"}[family]
    path = C.truth_file(organism, "biomart", str(C.LAST_RELEASE), name)
    df = C.read_tsv(path)
    col = df.columns[1]
    out = {}
    for g, x in zip(df.iloc[:, 0], df[col]):
        if x:
            out.setdefault(x.split(".")[0], set()).add(g)
    return out


def release_walk(units, organism):
    from idtrack_reproducibility.harness.make_queries import Truth

    T = Truth(organism, C.LAST_RELEASE)
    out = []
    for r in units.itertuples():
        genes = set()
        for g in C.split_set(r.last_genes):
            genes |= T.walk_fwd(g, int(r.last_release), C.LAST_RELEASE, strict=False)
        out.append(C.join_set(genes))
    return out


def bootstrap_share(flags, clusters, rng):
    """95 % interval of the share of True in flags, resampling clusters with replacement."""
    df = pd.DataFrame({"f": flags.astype(int), "c": clusters})
    g = df.groupby("c").f.agg(["sum", "count"])
    s, n = g["sum"].to_numpy(), g["count"].to_numpy()
    if len(s) == 0:
        return (float("nan"), float("nan"))
    idx = rng.integers(0, len(s), size=(BOOT, len(s)))
    shares = s[idx].sum(1) / np.maximum(n[idx].sum(1), 1)
    return (float(np.quantile(shares, 0.025)), float(np.quantile(shares, 0.975)))


def era(release):
    """The era of an identifier's last attachment: the assembly and decade of Ensembl's releases. A unit is attached
    to no gene at the last release read (``common.LAST_RELEASE``, the target), so its last attachment is at most the
    release before it, and the last era's label ends there."""
    if release <= 54:
        return "48-54 (NCBI36)"
    if release <= 75:
        return "55-75 (GRCh37 or the old mouse assemblies)"
    if release <= 100:
        return "76-100"
    return f"101-{C.LAST_RELEASE - 1}"


def summarise(units, routes, organism, by=("family", "stratum")):
    """Per group, half (``fold.halves``) and route: among units whose truth is a gene, the shares right, tie with the
    right gene, another gene and unanswered; among units whose truth is none, the share answered; Wilson intervals and
    a bootstrap over the clusters for the two headline shares; the judged units and the units left out as seen."""
    rngs = {h: np.random.default_rng(SEED) for h in FO.HALVES}
    rows = []
    for key, whole in units.groupby(list(by)):
        for half, part, left in ST.frame_halves(whole, EXPERIMENT, "identifier", "fold"):
            rng = rngs[half]
            genes = part[part.truth_kind == "genes"]
            none = part[part.truth_kind == "none"]
            judged = ST.judged(part[part.truth_kind != "undecided"], "identifier")
            clusters_g = genes.cluster.where(genes.cluster != "", genes.identifier).to_numpy()
            for route in routes:
                cg, cn = genes[f"{route}_class"], none[f"{route}_class"]
                row = dict(zip(by, key if isinstance(key, tuple) else (key,)))
                row.update(organism=organism, route=route, fold=half, units=len(part), judged_units=judged,
                           seen_left_out=left, undecided=int((part.truth_kind == "undecided").sum()),
                           truth_genes=len(genes), truth_none=len(none))
                for c in ("right", "tie_with_right", "other_gene", "wrongly_unanswered"):
                    k = int((cg == c).sum())
                    lo, hi = wilson(k, len(genes))
                    row[c] = k
                    row[f"{c}_share"] = k / len(genes) if len(genes) else float("nan")
                    row[f"{c}_wilson"] = f"{lo:.4f}-{hi:.4f}"
                for c in ("right", "other_gene"):
                    lo, hi = bootstrap_share((cg == c).to_numpy(), clusters_g, rng)
                    row[f"{c}_bootstrap"] = f"{lo:.4f}-{hi:.4f}"
                k = int((cn == "answered_truth_none").sum())
                lo, hi = wilson(k, len(none))
                row["answered_truth_none"] = k
                row["answered_truth_none_share"] = k / len(none) if len(none) else float("nan")
                row["answered_truth_none_wilson"] = f"{lo:.4f}-{hi:.4f}"
                rows.append(row)
    return pd.DataFrame(rows)


def write_halves(df, path):
    """The published file and its sealed twin of a summary (``experiments/sealed_twin.py``); the published rows. Every
    route's held-out rows lie in the twin: the baselines' too, since their units are the census's (the module's
    text)."""
    return ST.write_pair(df, path, True, C.write_tsv, half="fold", organism="organism")


def second_readings(units, routes, organism):
    """The second truths, on the primary assembly, for the three halves (``fold.halves``): for an entry its maker
    declared gone (deleted, removed) whose last sequence was read, the genes of that sequence (or none); for an NCBI
    gene id with a current GeneID, the genes at its place (``place``). Each route's answer is scored against them by
    the one rule."""
    o = units[units.stratum == "main"]
    rows = []
    sets = []
    d = o[(o.truth_kind == "none") & o.family.isin(C.PROTEIN_FAMILIES) & (o.sequence_match != "")]
    sets.append(("sequence_of_declared_none", d, "sequence_genes"))
    if "place_genes" in o.columns:
        n = o[(o.family == "ncbi_gene") & (o.place_genes != "") & (o.truth_kind == "genes")]
        sets.append(("place_of_ncbi_gene", n, "place_genes"))
    for name, whole, truth_col in sets:
        for fam, fam_part in whole.groupby("family"):
            for half, sub, left in ST.frame_halves(fam_part, EXPERIMENT, "identifier", "fold"):
                t = sub[truth_col]
                for route in routes:
                    cls = pd.Series([classify(a, "genes" if g else "none", g)
                                     for a, g in zip(sub[f"{route}_answer"], t)], dtype=object)
                    n_gene = int((t != "").sum())
                    row = dict(second_truth=name, family=fam, organism=organism, route=route, fold=half,
                               units=len(sub), judged_units=ST.judged(sub, "identifier"), seen_left_out=left,
                               truth_genes=n_gene, truth_none=len(sub) - n_gene)
                    for c in ("right", "tie_with_right", "other_gene", "wrongly_unanswered", "answered_truth_none"):
                        row[c] = int((cls == c).sum())
                    row["right_share"] = row["right"] / n_gene if n_gene else float("nan")
                    lo, hi = wilson(row["right"], n_gene)
                    row["right_wilson"] = f"{lo:.4f}-{hi:.4f}"
                    row["other_gene_share"] = row["other_gene"] / n_gene if n_gene else float("nan")
                    row["answered_truth_none_share"] = (row["answered_truth_none"] / (len(sub) - n_gene)
                                                        if len(sub) > n_gene else float("nan"))
                    rows.append(row)
    return pd.DataFrame(rows)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    organism, version = argv[0], argv[1]
    seqp = os.path.join(C.derived_dir("truth"), f"sequence_{organism}.tsv.gz")
    units = C.read_tsv(seqp)
    census = C.read_tsv(os.path.join(C.derived_dir("census"), f"{organism}.tsv.gz"))
    units = units.merge(census[["family", "identifier", "last_genes"]], on=["family", "identifier"], how="left")
    placep = os.path.join(C.derived_dir("truth"), f"place_{organism}.tsv.gz")
    if os.path.exists(placep):
        place = C.read_tsv(placep)[["identifier", "place_genes", "ncbi_span"]]
        place["family"] = "ncbi_gene"
        units = units.merge(place, on=["family", "identifier"], how="left").fillna("")
    tk = [unit_truth(r) for r in units.itertuples()]
    units["truth_kind"] = [t[0] for t in tk]
    units["truth_genes"] = [t[1] for t in tk]
    units["truth_source"] = [t[2] for t in tk]
    units["fold"] = [FO.fold(x) for x in units.identifier]
    # routes
    ans = C.read_tsv(os.path.join(C.derived_dir("answers"), version, f"{organism}.tsv.gz"))
    routes = {}
    key = list(zip(units.family, units.identifier))
    for mode in ("recorded", "inferred"):
        a = ans[ans["mode"] == mode]
        found = {k: (g, s, b) for k, g, s, b in zip(zip(a.family, a.identifier), a.best_genes, a.status,
                                                     a.best_bridges)}
        got = [found.get(k, ("", "", "")) for k in key]
        routes[f"idtrack_{mode}"] = [x[0] for x in got]
        units[f"idtrack_{mode}_status"] = [x[1] for x in got]
        units[f"idtrack_{mode}_bridges"] = [x[2] for x in got]
    today = []
    tables = {f: biomart_table(organism, f) for f in C.FAMILIES}
    for r in units.itertuples():
        today.append(C.join_set(tables[r.family].get(r.identifier.split(".")[0], set())))
    routes["today_table"] = today
    routes["release_walk"] = release_walk(units, organism)
    long_rows = []
    for route, answers in routes.items():
        units[f"{route}_answer"] = answers
        units[f"{route}_class"] = [classify(a, k, g) for a, k, g in zip(answers, units.truth_kind, units.truth_genes)]
        for r, a, cl in zip(units.itertuples(), answers, units[f"{route}_class"]):
            long_rows.append((organism, r.family, r.identifier, r.fold, route, a, cl))
    sd = C.derived_dir("score")
    C.write_tsv(pd.DataFrame(long_rows, columns=["organism", "family", "identifier", "fold", "route", "answer_genes",
                                                 "class"]), os.path.join(sd, f"answers_{organism}_idtrack-{version}.tsv.gz"))
    # strata: an old version of a RefSeq accession whose accession (without version) the last release's table
    # holds is apart (today's table reaches it once the version is dropped); so is a unit whose true genes all lie on
    # patches or haplotypes (headline numbers are on the primary assembly); the era of the last attachment
    region = dict(zip(*(lambda g: (g.gene_id, g.region))(C.read_tsv(
        C.truth_file(organism, "gtf", f"genes_{C.LAST_RELEASE}.tsv.gz"), usecols=["gene_id", "region"]))))
    units["stratum"] = [
        "old_version_of_current_accession" if (f in C.REFSEQ_FAMILIES and t) else
        "truth_on_alternative_loci" if (g and all(region.get(x) == "patch" for x in C.split_set(g))) else "main"
        for f, t, g in zip(units.family, units.today_table_answer, units.truth_genes)]
    units["era"] = [era(int(x)) for x in units.last_release]
    C.write_tsv(units, os.path.join(sd, f"units_{organism}_idtrack-{version}.tsv.gz"))
    summary = write_halves(summarise(units, list(routes), organism),
                           os.path.join(sd, f"summary_{organism}_idtrack-{version}.tsv"))
    main_units = units[units.stratum == "main"]
    by_era = write_halves(summarise(main_units, ["idtrack_inferred", "release_walk"], organism, by=("family", "era")),
                          os.path.join(sd, f"summary_by_era_{organism}_idtrack-{version}.tsv"))
    write_halves(summarise(main_units, ["idtrack_inferred", "idtrack_recorded", "release_walk"], organism,
                           by=("family", "record_status", "truth_source")),
                 os.path.join(sd, f"summary_by_record_{organism}_idtrack-{version}.tsv"))
    # the truths crossed (no answer of IDTrack; the census's units on both halves, the graph as the instrument)
    cross = units[units.family.isin(C.PROTEIN_FAMILIES)].copy()
    cross["seq_vs_record"] = [
        "no_sequence" if not m else (
            "record_none_sequence_gene" if ra == "none" and sg else
            "record_none_sequence_none" if ra == "none" else
            "record_undecided" if ra == "undecided" else
            "agree" if C.split_set(sg) & C.split_set(rg) else
            "sequence_none" if m == "none" else "disagree")
        for m, ra, rg, sg in zip(cross.sequence_match, cross.record_answer, cross.record_genes, cross.sequence_genes)]
    crossing = cross.groupby(["family", "record_status", "seq_vs_record"]).size().rename("units").reset_index()
    C.write_tsv(crossing, os.path.join(sd, f"crossing_{organism}.tsv"))
    second = write_halves(second_readings(units, list(routes), organism),
                          os.path.join(sd, f"second_reading_{organism}_idtrack-{version}.tsv"))
    # printed: the open half only (no outcome of IDTrack on a held-out half is printed)
    pd.set_option("display.width", 250)
    print(second[second.fold == "open"].to_string(index=False))
    cols = ["family", "stratum", "route", "units", "undecided", "truth_genes", "right_share", "right_bootstrap",
            "other_gene_share", "other_gene_bootstrap", "tie_with_right", "wrongly_unanswered", "truth_none",
            "answered_truth_none_share"]
    print(summary[summary.fold == "open"][cols].to_string(index=False))
    print(by_era[by_era.fold == "open"][["family", "era", "route", "units", "truth_genes", "right_share",
                                         "other_gene_share", "truth_none", "answered_truth_none_share"]]
          .to_string(index=False))
    print(crossing.to_string(index=False))


if __name__ == "__main__":
    main()
