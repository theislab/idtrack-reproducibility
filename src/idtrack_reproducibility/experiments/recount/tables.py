"""The report's tables of the recount experiment, made from the stored scores of every library and pair (`tables/`).

- `routes.tsv`: per library, rule, pair, route and half (`fold`: open, sealed, both), outside the pseudoautosomal
  regions: the molecule-weighted shares placed right and on another gene, the genes detected in a tenth of cells by
  verdict, the cluster markers by verdict, and the paired difference in the share placed right against the
  release-aware baseline on three tiers and against the two-line recipe (HGNChelper), with the 95 % interval of the
  bootstrap over genes, and the genes judged and left out as seen (`judged_units`, `left_out_seen`); IDTrack's
  routes and the composed ones (`score.sealed`: the two-line recipe among them) on the sealed half and on both lie in
  its sealed twin `routes_sealed.tsv`, and a route's difference against a composed baseline on those halves is in the
  scores' sealed twins alone;
- `pairs.tsv`: per library, rule and pair: the molecules by fate, the genes judged and their classes, the genes whose
  id the later release keeps while their molecules moved, the evaluable ids at issue (judged genes whose id is absent
  at b, or whose symbol differs at b), and on the open half those whose id is absent;
- `kept_id_moved_open.tsv`: every gene of that class (an id kept at b while its molecules moved to another id) in
  every library and pair, open half: the kept id, the id the molecules moved to, the molecules under each, and each
  route's verdict; `kept_id_moved_evidence_sealed_half.tsv`: the sealed half's genes with the molecules' evidence
  alone (no route's answer), never read into the report and declared sealed: the step reads IDTrack's answers, and
  which genes it lists can carry them;
- `named.tsv`: by one rule, the genes behind each route's largest shortfall from the ceiling (molecules the ceiling
  places right and the route does not), the three most counted per library, pair against the target and route;
- `par.tsv`: the pseudoautosomal genes' rows of the scores (IDTrack's on the sealed half and on both in
  `par_sealed.tsv`, with the composed routes');
- `vendor.tsv`: the checks against the vendor's files, per library;
- `costs.tsv`: the costs, per library (`run.cost`), published as a file of costs (`steps.COSTS`) and left out of the
  report: a cost of a step is no measure of the units;
- `report.md`: the published tables, as one page (neither a sealed twin nor the costs enter it).

The tables are of one version of IDTrack's answers (`--label`) and lie in `tables/<label>/`.
"""
import json
import os

import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.recount import layout as LY
from idtrack_reproducibility.experiments.recount import run as RN
from idtrack_reproducibility.experiments.recount import score as SC
from idtrack_reproducibility.experiments.recount import sources as S

BASES = ("release_aware_tiers", "hybrid_hgnchelper")
NAMED_ROUTES = ("exact_symbol", "exact_id", "hybrid_exact_symbol", "hybrid_hgnchelper", "release_aware_tiers",
                "overlap")
TOP = 3
OUT_OF_REPORT = ("costs",)  # tables written beside the others and left out of the report: the steps' costs


def _names(org, release):
    g, _ = RN.genes(org, S.assembly_of(org, release), release)
    return g.set_index("gene_id")["gene_name"]


def _label(g, names):
    if not isinstance(g, str) or not g:
        return ""
    return ";".join(f"{names.get(x, '') or x} ({x})" if names.get(x, "") else x for x in g.split(";"))


def markdown(t):
    def cell(v):
        if isinstance(v, float):
            return f"{v:.5f}"
        return str(v).replace("|", "/")
    lines = ["| " + " | ".join(t.columns) + " |", "|" + " --- |" * len(t.columns)]
    lines += ["| " + " | ".join(cell(v) for v in r) + " |" for r in t.itertuples(index=False)]
    return "\n".join(lines)


TRUTH_COLUMNS = ("library", "rule", "a", "b", "across_assemblies", "a_gene", "gene", "top_gene", "successor",
                 "molecules", "successor_molecules", "own_id_molecules", "top_share", "own_id_share", "cell_fraction",
                 "a_biotype", "top_biotype", "region", "fold")


def _with_twin(path):
    """A summary of the scores and its sealed twin (`score.write_twins`) read as one table."""
    twin = path[:-4] + "_sealed.tsv"
    parts = [pd.read_csv(p, sep="\t") for p in (path, twin) if os.path.exists(p) and os.path.getsize(p) > 1]
    return pd.concat(parts, ignore_index=True)


def write(out=None, label=None):
    if not label:
        raise SystemExit("tables: give --label (the version of IDTrack's answers the scores hold)")
    out = out or LY.path("tables", label)
    sfx = f"_{label}"
    os.makedirs(out, exist_ok=True)
    routes, pairs, kept, named, par = [], [], [], [], []
    for lib, spec in S.LIBRARIES.items():
        org = spec["organism"]
        for rule in ("exon50", "genebody50"):
            for a, b in S.pairs(org):
                td = RN.truth_dir(lib, a, b, rule)
                if not all(os.path.exists(os.path.join(td, f)) for f in (f"scores{sfx}.tsv", f"paired{sfx}.tsv")):
                    continue
                cross = S.assembly_of(org, a) != S.assembly_of(org, b)
                key = dict(library=lib, rule=rule, a=a, b=b, across_assemblies=cross)
                s = json.load(open(os.path.join(td, "summary.json")))
                sc, pp = (_with_twin(os.path.join(td, f"{x}{sfx}.tsv")) for x in ("scores", "paired"))
                cl = pd.read_csv(os.path.join(td, "classes.tsv"), sep="\t", keep_default_na=False)
                na, nb = _names(org, a), _names(org, b)
                main = sc[sc["part"] == "main"]
                mk = sc[sc["part"] == "markers"].set_index(["fold", "route"])
                for r in main.itertuples():
                    row = dict(key, fold=r.fold, route=r.route, right=r.right_share,
                               another_gene=r.another_gene_share, detected=r.detected_genes,
                               detected_right=r.detected_right, detected_lost=r.detected_lost,
                               detected_misplaced=r.detected_misplaced, detected_no_gene_at_b=r.detected_no_gene_at_b,
                               judged_units=r.judged_units, left_out_seen=r.left_out_seen)
                    if (r.fold, r.route) in mk.index:
                        m = mk.loc[(r.fold, r.route)]
                        row.update(markers=int(m["genes"]), markers_right=int(m["verdict_right"]),
                                   markers_lost=int(m["verdict_lost"]), markers_misplaced=int(m["verdict_misplaced"]))
                    for base in BASES:
                        if SC.sealed(base) and not SC.sealed(r.route) and FO.held_out(r.fold, org):
                            continue  # a pair with a sealed baseline on a held-out half: in the scores' twin alone
                        x = pp[(pp["fold"] == r.fold) & (pp["route"] == r.route) & (pp["baseline"] == base) &
                               (pp["endpoint"] == "right")]
                        if len(x):
                            row[f"vs_{base}"] = float(x["difference"].iloc[0])
                            row[f"vs_{base}_low"] = float(x["low"].iloc[0])
                            row[f"vs_{base}_high"] = float(x["high"].iloc[0])
                    routes.append(row)
                j = cl[cl["class"] != ""]
                sym_a = j["a_gene"].map(na)
                sym_b = j["a_gene"].map(nb)
                absent = j["a_id_at_b"].astype(str) != "True"
                at_issue = absent | (sym_a != sym_b)
                pairs.append(dict(key, molecules=s["molecules_a_one"], **{f"fate_{k}": v for k, v in
                                                                      s["fate_share"].items()},
                                  cells=s["cells"], genes_judged=s["genes_a_judged"],
                                  **{f"class_{k}": v for k, v in s["classes"].items()},
                                  kept_id_moved=s.get("kept_id_moved"), detected=s["genes_detected_in_a_tenth_of_cells"],
                                  at_issue=int(at_issue.sum()), absent_at_b=int(absent.sum()),
                                  absent_at_b_open=int((absent & (j["fold"] == "open")).sum())))
                p_ = sc[sc["part"] == "par"]
                for r in p_.itertuples():
                    par.append(dict(key, fold=r.fold, route=r.route, genes=r.genes, molecules=r.molecules,
                                    right=r.right_share, another_gene=r.another_gene_share))
                kp = os.path.join(td, f"kept_id_moved{sfx}.tsv")
                if os.path.exists(kp):
                    k = pd.read_csv(kp, sep="\t")
                    if len(k):
                        k.insert(0, "gene", k["a_gene"].map(lambda g: _label(g, na)))
                        k.insert(1, "successor", k["top_gene"].map(lambda g: _label(g, nb)))
                        for c, v in reversed(list(key.items())):
                            k.insert(0, c, v)
                        kept.append(k)
                if b != S.TARGET and not cross:
                    continue
                orc = pd.read_csv(os.path.join(td, "genes_oracle.tsv"), sep="\t", keep_default_na=False)
                orc = orc.set_index("a_gene")["right"]
                for route in NAMED_ROUTES + tuple(x for x in sc["route"].unique() if x.startswith("idtrack")):
                    gp = os.path.join(td, f"genes_{route}.tsv")
                    if not os.path.exists(gp):
                        continue
                    d = pd.read_csv(gp, sep="\t", keep_default_na=False).set_index("a_gene")
                    d["shortfall"] = orc.reindex(d.index) - d["right"]
                    d = d[(d["shortfall"] > 0) & (d.get("region", "main") != "PAR")]
                    for rank, (g, r) in enumerate(d.sort_values("shortfall", ascending=False).head(TOP).iterrows(), 1):
                        named.append(dict(key, route=route, rank=rank, gene=_label(g, na), molecules=r["molecules"],
                                          shortfall=r["shortfall"], answer=_label(r["answers"], nb),
                                          ceiling_gene=_label(r.get("top_gene", ""), nb), cls=r.get("class", ""),
                                          fold=r.get("fold", "")))
    kept = pd.concat(kept) if kept else pd.DataFrame(columns=["fold"])
    tabs = dict(routes=pd.DataFrame(routes), pairs=pd.DataFrame(pairs), named=pd.DataFrame(named),
                par=pd.DataFrame(par), kept_id_moved_open=kept[kept["fold"] == "open"])
    # the sealed half's genes of the class: the molecules' evidence alone (no route's answer); nothing of it enters
    # the report, and the routes' verdicts on them lie in the scores' sealed files
    sealed = kept[kept["fold"] == "sealed"]
    sealed[[c for c in TRUTH_COLUMNS if c in sealed]].to_csv(
        os.path.join(out, "kept_id_moved_evidence_sealed_half.tsv"), sep="\t", index=False)
    vend, costs = [], []
    for lib in S.LIBRARIES:
        vp = LY.path("vendor", f"{lib}.json")
        if os.path.exists(vp):
            v = json.load(open(vp))
            both = v["both_same_gene"] + v["both_other_gene"]
            vend.append(dict(library=lib, vendor_cells=v["vendor_cells"], molecules_in_cells=v["vendor_molecules_in_cells"],
                             same_gene_share=v["both_same_gene"] / both if both else None,
                             pearson_log1p=v["pearson_log1p"], spearman=v["spearman"],
                             within_1_5=v["genes_within_factor_1_5_(vendor_at_least_20)"],
                             most_below=", ".join(f"{x.get('name') or x['gene']} {int(x['vendor'])}/{int(x['ours'])}"
                                                  for x in v["most_below_vendor"][:6])))
        cp = LY.path("costs", f"{lib}.tsv")
        if os.path.exists(cp):
            c = pd.read_csv(cp, sep="\t")
            c.insert(0, "library", lib)
            costs.append(c)
    tabs["vendor"] = pd.DataFrame(vend)
    tabs["costs"] = pd.concat(costs) if costs else pd.DataFrame()
    for name in ("routes", "par"):  # the sealed routes' rows of the halves held out go to the sealed twin
        t = tabs[name]
        h = SC.held(t, [S.LIBRARIES[x]["organism"] for x in t["library"]] if len(t) else None)
        tabs[name][h].to_csv(os.path.join(out, f"{name}_sealed.tsv"), sep="\t", index=False)
        tabs[name] = tabs[name][~h]
    for name, t in tabs.items():
        t.to_csv(os.path.join(out, f"{name}.tsv"), sep="\t", index=False)
    with open(os.path.join(out, "report.md"), "w") as fh:
        for name, t in tabs.items():
            if name in OUT_OF_REPORT:
                continue
            fh.write(f"## {name}\n\n")
            fh.write(markdown(t) if len(t) else "(none)")
            fh.write("\n\n")
    return out
