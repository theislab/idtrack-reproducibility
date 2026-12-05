"""The feature space by route as datasets are added, and what is among the lost (docs/experiments/integration.md,
"The feature space" and "What is among the lost").

Usage: python -m idtrack_reproducibility.experiments.integration.space --label <IDTrack's version>
           [--orders 20] [--markers <PanglaoDB's markers file>]

Routes: `name`, `id`, `hybrid`, `release_aware` (step `rows`) and `idtrack`, `idtrack_names`,
`idtrack_names_selfdated` (steps `answers`, `answers_names`, `answers_names_selfdated`: a row of status `converted`
or `converted_no_final_id` is its gene; `tie` (`ambiguous` before IDTrack 0.2.0, read through `words.status`)
several; anything else no key). The declared endpoint of the names
arm (`ENDPOINT`): per pair of datasets, one route's named protein-coding genes lost and keys joining two genes minus
another's, the mean over pairs with the bootstrap over datasets (`summary.json`, `paired`). For datasets 1..k of
an order, a route's shared features are the keys every dataset holds; a key's rows (one or more per dataset) are
`right` when every row's truth is one gene and it is the same gene (and, for a route whose key is a gene of the
target, that gene), `wrong` when two rows' truths are different genes (a row joined to another gene),
`undecided` otherwise (a row whose truth is several genes or none). The truth's shared space is the genes every
dataset 1..k holds a row of (truth `one`); a route `loses` a gene of it that none of its right features carries. Of
the genes some dataset 1..k holds and another does not, `left_out_by_filter` are those whose id the other dataset's
release lists (its depositor's list left it out), the others are not genes of that release by their id. Molecules: per
dataset, the share of its subsample's molecules on rows of right features (and of all shared features, and of the
truth's shared genes). Orders: by dated release (ties by the order of trial), and `--orders` seeded random orders.
Pairs: every pair of datasets, each route's counts. At all datasets: every gene a route loses or joins wrongly, with
whether it is a cell-type marker (PanglaoDB's human markers of blood and the immune system, read by their names at the
target release) and among the highly variable genes of the truth's space (step `hvg`).

Writes `<experiments>/integration/scored_<label>/`: `space.tsv`, `pairs.tsv`, `lost.tsv`, `wrong_keys.tsv` (every key
that joins two genes at all datasets, with the record's tiers of its rows), `summary.json`.
"""
import argparse
import collections
import csv
import gzip
import itertools
import json
import os
import random
import statistics

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments.integration import layout as L
from idtrack_reproducibility.experiments.record import history as HI
from idtrack_reproducibility.experiments.survey import overlap as OV
from idtrack_reproducibility.target import TARGET

ROUTES = ("name", "id", "hybrid", "release_aware", "idtrack", "idtrack_names", "idtrack_names_selfdated")
GENE_KEYED = ("hybrid", "release_aware", "idtrack", "idtrack_names", "idtrack_names_selfdated")
# IDTrack's routes: the answers' folder (step `answers`) and the row's value the query must equal
IDTRACK_ROUTES = {"idtrack": ("idtrack_{label}", "gene_id"), "idtrack_names": ("idtrack_names_{label}", "name"),
                  "idtrack_names_selfdated": ("idtrack_names_selfdated_{label}", "name")}
# The declared endpoint of the names arm: per pair of datasets, this route minus that route
ENDPOINT = (("idtrack_names", "name"), ("idtrack_names_selfdated", "name"),
            ("idtrack_names", "idtrack_names_selfdated"))
ONE = ("converted", "converted_no_final_id")
SEVERAL = ("tie",)
MARKER_ORGANS = ("Blood", "Immune system")


def key_of(a):
    """The key a row of the harmonizer's report gives: its gene where converted to one gene, `several` for a tie (the
    harmonizer's status `tie`; `ambiguous` before IDTrack 0.2.0, read as today's word by `words.status`), else `-`."""
    if a["status"] in ONE and a["gene"]:
        return a["gene"]
    return "several" if W.status(a["status"]) in SEVERAL else "-"


def read_rows(acc, label):
    with gzip.open(L.derived("rows", f"{acc}.tsv.gz"), "rt") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for route, (folder, column) in IDTRACK_ROUTES.items():
        with gzip.open(L.derived("answers", folder.format(label=label), f"{acc}.tsv.gz"), "rt") as fh:
            ans = list(csv.DictReader(fh, delimiter="\t"))
        if len(ans) != len(rows) or any(a["query"] != r[column] for a, r in zip(ans, rows)):
            raise SystemExit(f"{acc}: IDTrack's report ({route}) does not follow the dataset's rows")
        for r, a in zip(rows, ans):
            r[route] = key_of(a)
            r[f"{route}_status"] = a["status"]
    for r in rows:
        r["molecules"] = float(r["molecules"])
    return rows


class Dataset:
    def __init__(self, acc, rows, release):
        self.acc, self.rows, self.release = acc, rows, release
        self.total = sum(r["molecules"] for r in rows) or 1.0
        self.keys = {}
        for rt in ROUTES:
            k = collections.defaultdict(list)
            for i, r in enumerate(rows):
                if r[rt] not in ("-", "several", ""):
                    k[r[rt]].append(i)
            self.keys[rt] = k
        self.truth = collections.defaultdict(list)
        for i, r in enumerate(rows):
            if r["truth"] == "one":
                self.truth[r["gene"]].append(i)


def judge(key, ds, rt, tiers=None):
    """`right`, `wrong` or `undecided` of a shared key, with the truth's genes of its rows (`tiers`, a set, receives
    the record's tiers of those rows; `tiers` also receives `extra` when a right key carries further rows whose truth
    is several genes or none, merged into it). Right: every row of one gene names the same gene (for a key that is a
    gene of the target, that gene) and every dataset holds such a row; wrong: rows of one gene name two genes."""
    genes, extra, every = set(), False, True
    for d in ds:
        has = False
        for i in d.keys[rt][key]:
            r = d.rows[i]
            if r["truth"] == "one":
                genes.add(r["gene"])
                has = True
                if tiers is not None:
                    tiers.add(r["tier"])
            else:
                extra = True
        every &= has
    if len(genes) > 1:
        return "wrong", genes
    if not every:
        return "undecided", genes
    g = next(iter(genes))
    if rt in GENE_KEYED and key != g:
        return "wrong", genes | {key}
    if extra and tiers is not None:
        tiers.add("extra")
    return "right", genes


def step(ds, ids_at, rels_index, coding=frozenset()):
    """The counts of one prefix of datasets, every route; `coding` the named protein-coding genes of the target (the
    columns `*_pc`)."""
    S = set.intersection(*(set(d.truth) for d in ds))
    union = set().union(*(d.truth for d in ds))
    filt = sum(1 for g in union - S if any(g not in d.truth and (ids_at.get(g, 0) >> rels_index[d.release]) & 1 for d in ds))
    out = []
    truth_mol = [sum(d.rows[i]["molecules"] for g in S for i in d.truth[g]) / d.total for d in ds]
    for rt in ROUTES:
        common = set.intersection(*(set(d.keys[rt]) for d in ds))
        c = collections.Counter()
        right_genes, wrong_genes, wrong_keys = set(), set(), []
        mol_right = [0.0] * len(ds)
        mol_shared = [0.0] * len(ds)
        for key in sorted(common, key=str):  # in a fixed order: the wrong keys' rows and the sums never follow a set's
            tiers = set()
            v, genes = judge(key, ds, rt, tiers)
            c[v] += 1
            if v == "right" and genes & coding:
                c["right_pc"] += 1
            if v == "right" and "extra" in tiers:
                c["right_with_undecided_rows"] += 1
            if v == "wrong":
                c["wrong_pc"] += bool(genes & coding)
                c["wrong_subgene"] += "subgene" in tiers
            for j, d in enumerate(ds):
                m = sum(d.rows[i]["molecules"] for i in d.keys[rt][key])
                mol_shared[j] += m
                if v == "right":
                    mol_right[j] += m
            if v == "right":
                right_genes |= genes
            elif v == "wrong":
                wrong_genes |= genes
                wrong_keys.append(dict(key=key, genes=sorted(genes), tiers=sorted(tiers - {"extra"})))
        mr = [m / d.total for m, d in zip(mol_right, ds)]
        ms = [m / d.total for m, d in zip(mol_shared, ds)]
        out.append(dict(route=rt, k=len(ds), shared=len(common), right=c["right"], wrong=c["wrong"],
                        undecided=c["undecided"], truth_shared=len(S), right_genes=len(S & right_genes),
                        lost=len(S - right_genes),
                        wrong_subgene=c["wrong_subgene"], right_with_undecided_rows=c["right_with_undecided_rows"], truth_shared_pc=len(S & coding), right_pc=c["right_pc"],
                        wrong_pc=c["wrong_pc"], lost_pc=len((S & coding) - right_genes),
                        union=len(union), left_out_by_filter=filt, not_at_release=len(union - S) - filt,
                        mol_right_mean=round(statistics.fmean(mr), 6), mol_right_min=round(min(mr), 6),
                        mol_shared_mean=round(statistics.fmean(ms), 6), truth_mol_mean=round(statistics.fmean(truth_mol), 6),
                        _lost=S - right_genes, _wrong=wrong_genes, _S=S, _wrong_keys=wrong_keys))
    return out


def markers(path, names_T):
    """{gene at the target: [cell types]} from PanglaoDB's file: human rows of `MARKER_ORGANS`, by name at the target."""
    out, unmatched = collections.defaultdict(set), set()
    if not path or not os.path.exists(path):
        return out, unmatched
    with gzip.open(path, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if "Hs" not in (r.get("species") or "") or r.get("organ") not in MARKER_ORGANS:
                continue
            g = names_T.get(r["official gene symbol"])
            if g and len(g) == 1:
                out[next(iter(g))].add(r["cell type"])
            else:
                unmatched.add(r["official gene symbol"])
    return out, unmatched


def bootstrap_mean(values_by_pair, members, b=2000, seed=0):
    """Mean over pairs and its 95 % interval by a bootstrap over datasets (a pair enters as often as both members)."""
    rng = random.Random(seed)
    ds = sorted(members)
    est = statistics.fmean(values_by_pair.values()) if values_by_pair else float("nan")
    means = []
    for _ in range(b):
        pick = collections.Counter(rng.choice(ds) for _ in ds)
        vals = []
        for (x, y), v in values_by_pair.items():
            w = pick[x] * pick[y]
            vals.extend([v] * w)
        if vals:
            means.append(statistics.fmean(vals))
    means.sort()
    return dict(mean=round(est, 3), lo=round(means[int(0.025 * len(means))], 3) if means else None,
                hi=round(means[int(0.975 * len(means)) - 1], 3) if means else None, pairs=len(values_by_pair))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--label", required=True)
    ap.add_argument("--orders", type=int, default=20)
    ap.add_argument("--markers", default=None, help="PanglaoDB's markers file (the vocabularies experiment's store)")
    a = ap.parse_args(argv)
    design = L.design()
    seed = design["choice"]["seed"]
    with open(L.derived("datasets", "datasets.tsv")) as fh:
        metas = list(csv.DictReader(fh, delimiter="\t"))
    metas.sort(key=lambda m: (int(m["release"]), int(m["rank"])))
    ds = [Dataset(m["series"], read_rows(m["series"], a.label), int(m["release"])) for m in metas]
    rels, ids_at, _, _, _ = OV.tables(design["frame"]["organism"])
    rels_index = {r: i for i, r in enumerate(rels)}
    T = TARGET
    names_T, name_of, coding = collections.defaultdict(set), {}, set()
    with gzip.open(os.path.join(CFG.get().truth, design["frame"]["organism"], "gtf", f"genes_{T}.tsv.gz"), "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("gene_name"):
                names_T[r["gene_name"]].add(r["gene_id"])
                name_of[r["gene_id"]] = r["gene_name"]
                if r.get("gene_biotype") == "protein_coding" and HI.name_class(r["gene_name"], r["gene_id"]) == "named":
                    coding.add(r["gene_id"])
    mk, mk_unmatched = markers(a.markers, names_T)
    hvg = set()
    if os.path.exists(L.derived("hvg.tsv")):
        with open(L.derived("hvg.tsv")) as fh:
            hvg = {r["gene"] for r in csv.DictReader(fh, delimiter="\t")}
    out_dir = os.path.join(L.root(), f"scored_{a.label}")
    os.makedirs(out_dir, exist_ok=True)
    orders = [("release", ds)]
    rng = random.Random(seed)
    for i in range(a.orders):
        o = ds[:]
        rng.shuffle(o)
        orders.append((f"random_{i}", o))
    space, last = [], None
    for name, o in orders:
        for k in range(1, len(o) + 1):
            for r in step(o[:k], ids_at, rels_index, coding):
                row = {kk: v for kk, v in r.items() if not kk.startswith("_")}
                row.update(order=name, added=o[k - 1].acc, added_release=o[k - 1].release)
                space.append(row)
                if name == "release" and k == len(o):
                    last = last or {}
                    last[r["route"]] = r
    cols = ["order", "k", "added", "added_release", "route", "shared", "right", "wrong", "undecided", "truth_shared",
            "right_genes", "lost", "right_with_undecided_rows", "wrong_subgene", "truth_shared_pc", "right_pc", "wrong_pc", "lost_pc", "union", "left_out_by_filter", "not_at_release", "mol_right_mean", "mol_right_min",
            "mol_shared_mean", "truth_mol_mean"]
    with open(os.path.join(out_dir, "space.tsv"), "w") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(space)
    # pairs
    pairs, by_route = [], collections.defaultdict(dict)
    for x, y in itertools.combinations(ds, 2):
        for r in step([x, y], ids_at, rels_index, coding):
            row = {kk: v for kk, v in r.items() if not kk.startswith("_")}
            row.update(a=x.acc, b=y.acc, release_a=x.release, release_b=y.release, distance=abs(x.release - y.release))
            pairs.append(row)
            by_route[r["route"]][(x.acc, y.acc)] = r
    pcols = ["a", "b", "release_a", "release_b", "distance"] + cols[4:]
    with open(os.path.join(out_dir, "pairs.tsv"), "w") as fh:
        w = csv.DictWriter(fh, pcols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(pairs)
    members = {d.acc for d in ds}
    pair_summary = {}
    for rt, prs in by_route.items():
        pair_summary[rt] = {m: bootstrap_mean({p: v[m] for p, v in prs.items()}, members, design["downstream"]["bootstrap"], seed)
                            for m in ("lost", "wrong", "right", "lost_pc", "wrong_pc", "mol_right_mean")}
        pair_summary[rt]["pairs_with_lost_ge"] = {n: sum(1 for v in prs.values() if v["lost"] >= n) for n in (1, 10, 100)}
        pair_summary[rt]["pairs_with_wrong_ge"] = {n: sum(1 for v in prs.values() if v["wrong"] >= n) for n in (1, 10, 100)}
        pair_summary[rt]["pairs_with_lost_pc_ge"] = {n: sum(1 for v in prs.values() if v["lost_pc"] >= n) for n in (1, 10, 100)}
        pair_summary[rt]["pairs_with_wrong_pc_ge"] = {n: sum(1 for v in prs.values() if v["wrong_pc"] >= n) for n in (1, 10, 100)}
    # the declared endpoint of the names arm: per pair, one route minus another, a bootstrap over datasets
    paired = {}
    for x, y in ENDPOINT:
        if x in by_route and y in by_route:
            paired[f"{x}_minus_{y}"] = {m: bootstrap_mean({p: by_route[x][p][m] - by_route[y][p][m] for p in by_route[x]},
                                                          members, design["downstream"]["bootstrap"], seed)
                                        for m in ("lost_pc", "wrong", "wrong_pc", "lost")}
    with open(os.path.join(out_dir, "wrong_keys.tsv"), "w") as fh:
        fh.write("route\tkey\tgenes\tnames\ttiers\n")
        for rt, r in (last or {}).items():
            for w in r["_wrong_keys"]:
                fh.write(f"{rt}\t{w['key']}\t{';'.join(w['genes'])}\t{';'.join(name_of.get(g, '') for g in w['genes'])}"
                         f"\t{';'.join(w['tiers'])}\n")
    # what is among the lost, at all datasets
    lost_rows = []
    mol_of = collections.Counter()
    for d in ds:
        for g, ii in d.truth.items():
            mol_of[g] += sum(d.rows[i]["molecules"] for i in ii)
    among = {}
    S_all = last["name"]["truth_shared"] if last else 0
    for rt, r in (last or {}).items():
        for kind, genes in (("lost", r["_lost"]), ("wrong", r["_wrong"])):
            for g in sorted(genes):
                lost_rows.append(dict(route=rt, kind=kind, gene=g, name=name_of.get(g, ""), named_pc=int(g in coding),
                                      marker=int(g in mk),
                                      cell_types=";".join(sorted(mk.get(g, ()))), hvg=int(g in hvg),
                                      molecules=int(mol_of.get(g, 0))))
        lg, wg = r["_lost"], r["_wrong"]
        among[rt] = dict(lost=len(lg), lost_named_pc=sum(g in coding for g in lg), lost_markers=sum(g in mk for g in lg),
                         lost_hvg=sum(g in hvg for g in lg), wrong=len(wg), wrong_named_pc=sum(g in coding for g in wg),
                         wrong_markers=sum(g in mk for g in wg), wrong_hvg=sum(g in hvg for g in wg),
                         markers_in_truth_space=sum(1 for g in mk if g in r["_S"]),
                         hvg_in_truth_space=sum(1 for g in hvg if g in r["_S"]))
    with open(os.path.join(out_dir, "lost.tsv"), "w") as fh:
        lc = ["route", "kind", "gene", "name", "named_pc", "marker", "cell_types", "hvg", "molecules"]
        w = csv.DictWriter(fh, lc, delimiter="\t")
        w.writeheader()
        w.writerows(lost_rows)
    spread = collections.defaultdict(dict)
    for rt in ROUTES:
        for k in range(1, len(ds) + 1):
            vals = sorted(r["lost"] for r in space if r["route"] == rt and r["k"] == k and r["order"] != "release")
            sh = sorted(r["right"] for r in space if r["route"] == rt and r["k"] == k and r["order"] != "release")
            if vals:
                spread[rt][k] = dict(lost_min=vals[0], lost_median=statistics.median(vals), lost_max=vals[-1],
                                     right_min=sh[0], right_median=statistics.median(sh), right_max=sh[-1])
    summary = dict(label=a.label, datasets=[d.acc for d in ds], releases=[d.release for d in ds],
                   at_all={rt: {kk: v for kk, v in r.items() if not kk.startswith("_")} for rt, r in (last or {}).items()},
                   truth_shared_all=S_all, among_lost=among, markers=dict(genes=len(mk), names_unmatched=len(mk_unmatched)),
                   hvg=len(hvg), pairs=pair_summary, paired=paired, random_orders=dict(n=a.orders, spread=spread))
    with open(os.path.join(out_dir, "summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1, default=str)
    print(json.dumps(summary["at_all"], indent=1))
    print(json.dumps(among, indent=1))


if __name__ == "__main__":
    main()
