"""Links judged by sequence: the rebuilt links, the record's and IDTrack's, read against the sequence experiment's
table of retired genes (`experiments.sequence`, its `sequence.tsv.gz`: each retired gene's transcripts aligned to the
genome of the next release, the gene they name and the genes they touch).

A pair (retired gene, gene of the next release) is `same` (the gene the sequence names), `copy` (a gene holding an
equal copy of a multi-copy gene), `part` (not named, but holding at least a fifth of the aligned bases or having a
fifth of its own exonic bases covered: a split or a merge), `touch` (some bases), `elsewhere` (none of the aligned
bases), or the sequence's abstention (`unaligned`, `no_sequence`, `not_judged` where the table has no row for the
gene at that step). Right by sequence is `same` or `part`. Within an assembly the alignment lands on the same gene
models that the rules by place read, so agreement there is not independent of place; across a change of assembly
it is.

Each route is judged at the step's new release where the table holds the retired gene with that target, else at the
target release (the table's target for every retired gene): a route's genes are then carried there by the record (the
harness's corrected walk) and IDTrack's answer is the one it gives for the target release. Writes
`products/<organism>/scores/judged.tsv` (every link of the cascade, of the record's two tiers, of each rule and of
IDTrack's answers, on both halves, with its lineage's unit and fold, its verdict and the release judged at),
`judged_summary.tsv` and `judged_rates.tsv`: per half (`fold.halves` over the lineages; column `fold`), stratum
(`primary` for genes on chromosomes and unplaced scaffolds, `patch` for patches and haplotypes; `_within` or `_across`
a change of assembly), tier of the record and route: the links, those judged (every verdict but the sequence's
abstention), right (`same` or `part`), exact (`same`), `copy`, wrong (`touch` or `elsewhere`), the share right of
those judged with its 95 % interval by the bootstrap over the lineage units (`boot`: the interval of docs/fold.md,
point 1; a lineage unit holds a link of every rule, tier and step that reaches it) and Wilson's over the links beside
it (`wilson`), as in the scored tables, the judged units and the lineages left out as seen. The rows of IDTrack's route
on the sealed half and both, with those of every route compared with it, lie in the sealed twins
`judged_summary_sealed.tsv` and `judged_rates_sealed.tsv`.

    python -m idtrack_reproducibility.experiments.rebuild.judge --organism homo_sapiens --sequence <sequence.tsv.gz>
"""
import argparse
import csv
import gzip
import json
import math
import os

from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments import sealed_twin as SV
from idtrack_reproducibility.experiments import unit_bootstrap as UB
from idtrack_reproducibility.experiments.rebuild import record as RC
from idtrack_reproducibility.experiments.rebuild import score as SC
from idtrack_reproducibility.experiments.rebuild import step as ST

PART = 0.2
# The sources each judged route reads (`experiments/composed.py`; IDTrack's route is IDTrack's by name): every rule of
# `rules.py`, alone or in their cascade, reads the two releases' gene models of Ensembl's annotation, and the record's
# tiers Ensembl's record: one source each. No route here is composed.
ROUTE_SOURCES = {r: ("ensembl",) for r in ("cascade", "record_tier1", "record_tier2", "a_coordinates",
                                           "b_transcript_set", "b_one_transcript", "b_transcript_ids", "c_overlap_1to1",
                                           "d_overlap_nm", "e_ensembl_published", "span", "portal")}


def read_sequence(path):
    out = {}
    with gzip.open(path, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[(r["gene_id"], int(r["release"]), int(r["target"]))] = r
    return out


def verdict(row, y, y_bases):
    if row is None:
        return "not_judged"
    if row["class"] in ("unaligned", "no_sequence"):
        return row["class"]
    hits = {}
    for h in (row.get("hits") or "").split(";"):
        if ":" in h:
            g, n = h.rsplit(":", 1)
            hits[g] = int(n)
    if y == row.get("named"):
        return "same"
    if y in set((row.get("copy_genes") or "").split(";")) - {""}:
        return "copy"
    n = hits.get(y, 0)
    aligned = int(row.get("aligned_bases") or 0)
    if n and ((aligned and n >= PART * aligned) or (y_bases and n >= PART * y_bases)):
        return "part"
    return "touch" if n else "elsewhere"


def wilson(k, n, z=1.959964):
    if n == 0:
        return ""
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return f"({round(max(0.0, c - h), 3)}, {round(min(1.0, c + h), 3)})"


JUDGED = ("same", "part", "copy", "touch", "elsewhere")
DRAWS, SEED = 1000, 20261130  # the bootstrap over the lineage units of the share right's interval (`boot`)
VERDICTS = ("copy", "elsewhere", "no_sequence", "not_judged", "part", "same", "touch", "unaligned")
"""Every verdict of a link (`verdict`), in the order of the summary's columns."""


def boot(g):
    """The 95 % interval of a cell's share right of the links judged, by the bootstrap over the lineage units
    (docs/fold.md, point 1; `unit_bootstrap.share_intervals`, `DRAWS` draws, seed `SEED`, every judged link of a unit
    drawn with it: a lineage unit holds a link of every rule, tier and step that reaches it), written as `wilson` is:
    `(low, high)`, empty where the cell judges no link."""
    j = g[g["verdict"].isin(JUDGED)]
    if not len(j):
        return ""
    lo, hi = UB.share_intervals(j["unit"].astype(str), {"right": j["verdict"].isin(["same", "part"]).to_numpy()},
                                n=DRAWS, seed=SEED)["right"]
    return f"({round(lo, 3)}, {round(hi, 3)})"


def rates(df):
    """The share right by sequence per half (`fold.halves` over the lineages), stratum, tier and route (module
    docstring), from the judged links. A half has a row of a cell where it holds a link of the cell or leaves a lineage
    of it out as seen: which rows of a half exist never depends on the links of another."""
    import pandas as pd

    d = df.assign(stratum=df["seq_kind"].map(lambda k: "primary" if k in ("chromosome", "scaffold") else "patch")
                  + df["assembly_change"].map(lambda a: "_across" if a else "_within"))
    out = []
    for (s, t, r), cell in d.groupby(["stratum", "tier", "route"]):
        for half, g, left in SV.frame_halves(cell, "rebuild", "unit", "fold"):
            if not len(g) and not left:
                continue
            v = g["verdict"]
            judged = int(v.isin(JUDGED).sum())
            right = int(v.isin(["same", "part"]).sum())
            out.append(dict(stratum=s, tier=t, route=r, fold=half, links=len(g), judged=judged, right=right,
                            exact=int((v == "same").sum()), copy=int((v == "copy").sum()),
                            wrong=int(v.isin(["touch", "elsewhere"]).sum()),
                            right_share=round(right / judged, 3) if judged else "", wilson=wilson(right, judged),
                            boot=boot(g),
                            judged_units=SV.judged(g[v.isin(JUDGED)], "unit"), seen_left_out=left))
    return pd.DataFrame(out)


def summary(df):
    """The links by verdict per half (`fold.halves` over the lineages), whether judged at the step, change of assembly,
    kind of sequence, tier and route. The verdict columns are every verdict (`VERDICTS`), counted as integers, in every
    half: which columns a half holds never depends on the links of another."""
    import pandas as pd

    keys = ["judged_at_step", "assembly_change", "seq_kind", "tier", "route"]
    parts = []
    for half, part, left in SV.frame_halves(df, "rebuild", "unit", "fold"):
        if len(part):
            c = part.groupby(keys + ["verdict"]).size().unstack("verdict", fill_value=0)
            c = c.reindex(columns=list(VERDICTS), fill_value=0).astype(int)
            c.columns.name = None
            parts.append(c.reset_index().assign(fold=half, seen_left_out=left))
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()


def write_halves(table, path, organism):
    """The published file and its sealed twin (`experiments/sealed_twin.py`): a row of a sealed route (IDTrack's; none
    here is composed, `ROUTE_SOURCES`) rests on its answers."""
    sealed = table["route"].map(lambda r: CO.sealed(ROUTE_SOURCES, r)).astype(bool)
    return SV.write_pair(table, path, sealed, lambda t, p: t.to_csv(p, sep="\t", index=False),
                         half="fold", organism=organism)


def run(organism, sequence, version):
    import pandas as pd

    seq = read_sequence(sequence)
    T = SC.load(organism)
    q, links = T["questions"], T["links"]
    by = {}
    for rule, s, x, y in zip(links["rule"], links["session"], links["gene_id"], links["linked"]):
        by.setdefault((rule, s, x), set()).add(y)
    ans = {}
    p = os.path.join(ST.products(organism), f"answers_{version}.jsonl.gz")
    if os.path.exists(p):
        with gzip.open(p, "rt") as fh:
            for line in fh:
                r = json.loads(line)
                if r["bridges_allowed"]:
                    ans[(r["session"], r["gene_id"], r["to_release"])] = {g.split(".")[0] for g in r.get("best", [])}
    rec = RC.Record(organism)
    cache = {}

    def walk(y, a0):
        if (y, a0) not in cache:
            cache[(y, a0)] = rec.truth.walk_fwd(y, a0, RC.SNAPSHOT, strict=True, living=True, resurrect=True)
        return cache[(y, a0)]

    sizes = {}
    rows = []
    for r in q.itertuples(index=False):
        s, x, a0 = int(r.session), r.gene_id, int(r.new_release)
        at = a0 if (x, int(r.old_release), a0) in seq else RC.SNAPSHOT
        row = seq.get((x, int(r.old_release), at))
        if at not in sizes:
            from idtrack_reproducibility.experiments.rebuild import models as MD
            from idtrack_reproducibility.experiments.rebuild import rules as RU

            g, t = MD.load(organism, at)
            foot = {}
            for gid, ex in zip(t["gene_id"], t["exons"]):
                foot.setdefault(gid, []).extend(tuple(map(int, e.split("-"))) for e in ex.split(",") if e)
            sizes[at] = {gid: RU.bases(RU.Gene(gid, "", "", 0, 0, "", {"t": tuple(v)}).footprint()) for gid, v in foot.items()}
        routes = {"cascade": by.get((r.cascade, s, x), set()) if isinstance(r.cascade, str) and r.cascade else set(),
                  "record_tier1": SC.split_ids(r.tier1), "record_tier2": SC.split_ids(r.tier2)}
        for rule in ("a_coordinates", "c_overlap_1to1", "d_overlap_nm", "e_ensembl_published", "portal"):
            routes[rule] = by.get((rule, s, x), set())
        if at != a0:
            routes = {k: set().union(*(walk(y, a0) for y in v)) if v else set() for k, v in routes.items()}
        if (s, x, at) in ans:
            routes["idtrack"] = ans[(s, x, at)]
        for route, ys in routes.items():
            for y in sorted(ys):
                rows.append(dict(session=s, gene_id=x, unit=r.unit, fold=r.fold, old_release=int(r.old_release),
                                 new_release=a0, judged_at=at,
                                 assembly_change=bool(r.assembly_change), seq_kind=r.seq_kind,
                                 tier="tier1" if r.tier1 else "tier2_only" if r.tier2 else "none",
                                 route=route, linked=y, sequence_class=row["class"] if row else "",
                                 verdict=verdict(row, y, sizes[at].get(y, 0))))
    df = pd.DataFrame(rows)
    if len(df):
        df["judged_at_step"] = df["judged_at"] == df["new_release"]
    out = os.path.join(ST.products(organism), "scores")
    os.makedirs(out, exist_ok=True)
    df.to_csv(os.path.join(out, "judged.tsv"), sep="\t", index=False)
    if len(df):
        summ = write_halves(summary(df), os.path.join(out, "judged_summary.tsv"), organism)
        write_halves(rates(df), os.path.join(out, "judged_rates.tsv"), organism)
        print(summ[summ["fold"] == "open"].to_string())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--sequence", required=True, help="the sequence experiment's sequence.tsv.gz of the organism")
    ap.add_argument("--version", required=True,
                    help="the run's label of IDTrack whose answers are read: the label `answers` named its file by")
    a = ap.parse_args(argv)
    run(a.organism, a.sequence, a.version)


if __name__ == "__main__":
    main()
