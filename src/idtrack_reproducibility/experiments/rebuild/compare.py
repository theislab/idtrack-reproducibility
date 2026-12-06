"""The rebuilt links beside IDTrack's inferred links, on the retired ids without a gene-level successor.

For each such id (`answers.py`), at the step's new release: the genes of the rules' cascade, of the record's tier 2 and
of each rule alone, against IDTrack's best genes with bridges allowed (its inferred links; with inferred links off
(`inference=False`) it answers from the record alone). A pair's class: `both_none`, `only_rule`, `only_idtrack`,
`same`, `overlap`, `differ`. At the target release the rule's genes are carried by the record (the harness's corrected
walk: strict, with living and returned ids) and compared with IDTrack's answer at the target release in the same
classes. The named checks (the known harms the plan names, chosen before looking) are printed with every route's
answer.

Writes `products/<organism>/scores/compare_<version>.tsv` (one row per id and rule, both halves, with the lineage's
unit and fold), `compare_<version>_summary.tsv` (per half, `fold.halves` over the lineages; column `fold`: the counts
of each class, the judged units and the lineages left out as seen), whose sealed half and both lie in its sealed twin
`compare_<version>_summary_sealed.tsv`, and `named_checks_<version>.tsv` (the named checks of the open half).

    python -m idtrack_reproducibility.experiments.rebuild.compare --organism homo_sapiens --version <IDTrack's version>

`--version` is the run's label of IDTrack whose answers are read (`answers_<version>.jsonl.gz`, named by `answers.py`
by the same label: the installed IDTrack's version under a run of record).
"""
import argparse
import gzip
import json
import os

from idtrack_reproducibility.experiments import sealed_twin as SV
from idtrack_reproducibility.experiments.rebuild import record as RC
from idtrack_reproducibility.experiments.rebuild import score as SC
from idtrack_reproducibility.experiments.rebuild import step as ST

# The cases the plan names as known harms or misses of IDTrack's inferred link (EXPERIMENTS.md and its sources),
# with the step at which each id is retired; printed as checks, never used by a rule.
NAMED = {"homo_sapiens": ["ENSG00000248671", "ENSG00000272446", "ENSG00000199004"]}
CLASSES = ("both_none", "differ", "only_idtrack", "only_rule", "overlap", "same")
"""Every class of a pair (`klass`), in the order of the summary's columns."""
ROUTES = ["cascade", "record_tier2", "a_coordinates", "b_one_transcript", "c_overlap_1to1", "d_overlap_nm",
          "e_ensembl_published", "portal"]


def base(g):
    return g.split(".")[0] if g.startswith("ENS") else g


def klass(rule, ids):
    if not rule and not ids:
        return "both_none"
    if rule and not ids:
        return "only_rule"
    if ids and not rule:
        return "only_idtrack"
    if rule == ids:
        return "same"
    return "overlap" if rule & ids else "differ"


def run(organism, version):
    import pandas as pd

    d = ST.products(organism)
    ans = {}
    with gzip.open(os.path.join(d, f"answers_{version}.jsonl.gz"), "rt") as fh:
        for line in fh:
            r = json.loads(line)
            ans[(r["session"], r["gene_id"], r["to_release"], r["bridges_allowed"])] = r
    T = SC.load(organism)
    q = T["questions"]
    q = q[q["tier1"].fillna("") == ""].copy()
    links = T["links"]
    by = {}
    for rule, s, x, y in zip(links["rule"], links["session"], links["gene_id"], links["linked"]):
        by.setdefault((rule, s, x), set()).add(y)
    rec = RC.Record(organism)
    rows = []
    for r in q.itertuples(index=False):
        s, x, a0 = int(r.session), r.gene_id, int(r.new_release)
        routes = {rule: by.get((rule, s, x), set()) for rule in ROUTES if rule not in ("cascade", "record_tier2")}
        routes["cascade"] = by.get((r.cascade, s, x), set()) if isinstance(r.cascade, str) and r.cascade else set()
        routes["record_tier2"] = SC.split_ids(r.tier2)
        for to in sorted({a0, RC.SNAPSHOT}):
            a = ans.get((s, x, to, True), {})
            b = ans.get((s, x, to, False), {})
            ids = {base(g) for g in a.get("best", [])}
            ids_rec = {base(g) for g in b.get("best", [])}
            bridged = bool(a.get("bridges_taken"))
            for rule, genes in routes.items():
                g = genes if to == a0 else set().union(*(rec.truth.walk_fwd(y, a0, RC.SNAPSHOT, strict=True,
                                                                         living=True, resurrect=True)
                                                        for y in genes)) if genes else set()
                rows.append(dict(session=s, gene_id=x, unit=r.unit, fold=r.fold, old_release=int(r.old_release),
                                 new_release=a0, to_release=to,
                                 seq_kind=r.seq_kind, assembly_change=bool(r.assembly_change), tier=("tier2_only" if r.tier2 else "none"),
                                 biotype=r.biotype, rule=rule, rule_genes=";".join(sorted(g)),
                                 idtrack=";".join(sorted(ids)), idtrack_status=a.get("status", a.get("error", "")),
                                 idtrack_bridged=bridged, idtrack_record_only=";".join(sorted(ids_rec)),
                                 cls=klass(g, ids)))
    df = pd.DataFrame(rows)
    out = os.path.join(d, "scores")
    os.makedirs(out, exist_ok=True)
    df.to_csv(os.path.join(out, f"compare_{version}.tsv"), sep="\t", index=False)
    df["stratum"] = df.apply(lambda r: ("primary" if r["seq_kind"] != "patch_or_haplotype" else "patch_or_haplotype")
                             + ("_across" if r["assembly_change"] else "_within"), axis=1)
    df["target"] = df.apply(lambda r: "step" if r["to_release"] == r["new_release"] else "target", axis=1)
    summ = summary(df, organism)
    published = SV.write_pair(summ, os.path.join(out, f"compare_{version}_summary.tsv"), True,
                              lambda t, p: t.to_csv(p, sep="\t", index=False), half="fold", organism=organism)
    named = df[df["gene_id"].isin(NAMED.get(organism, [])) & (df["fold"] == "open")]
    named.to_csv(os.path.join(out, f"named_checks_{version}.tsv"), sep="\t", index=False)
    print(published[(published["fold"] == "open") & (published["target"] == "step")
                    & (published["stratum"] == "primary_within")].to_string())
    print(named[named["rule"].isin(["cascade", "record_tier2", "a_coordinates", "portal"])].to_string())


def summary(df, organism):
    """Per half (`fold.halves` over the lineages), target, stratum, tier and rule: the ids of each class, the judged
    units and the lineages left out as seen. The class columns are every class (`CLASSES`), counted as integers, in
    every half: which columns a half holds never depends on the rows of another."""
    import pandas as pd

    keys = ["target", "stratum", "tier", "rule"]
    parts = []
    for half, part, left in SV.frame_halves(df, "rebuild", "unit", "fold"):
        if not len(part):
            continue
        c = part.groupby(keys + ["cls"]).size().unstack("cls", fill_value=0).reindex(columns=list(CLASSES),
                                                                                    fill_value=0).astype(int)
        c.columns.name = None
        c["judged_units"] = part.groupby(keys)["unit"].nunique()
        parts.append(c.reset_index().assign(organism=organism, fold=half, seen_left_out=left))
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--version", required=True,
                    help="the run's label of IDTrack whose answers are read: the label `answers` named its file by")
    a = ap.parse_args(argv)
    run(a.organism, a.version)


if __name__ == "__main__":
    main()
