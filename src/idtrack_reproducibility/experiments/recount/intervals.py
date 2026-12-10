"""The intervals of the recount experiment's endpoints (docs/experiments/recount.md, "Endpoints"), from the per-gene
tables the scoring writes (`genes_<route>.tsv`, `score.write`); no step but this one reads this module.

    python -m idtrack_reproducibility.experiments.recount.intervals --label <label>

For every library, rule and pair whose scores of the label are there (`scores_<label>.tsv`), every part of the genes
(`score.PARTS`, as the scores have them), every half (`fold.HALVES`, by `score.halves`: the sealed half without the
genes on the list of what was seen) and every route the scores hold, `tables/<label>/intervals.tsv` gives:

- `right_share` and `another_gene_share`: the molecule-weighted shares of `scores.tsv`, each with a 95 % interval
  (`_low`, `_high`: the 2.5th and 97.5th percentiles) from a bootstrap over genes, the fold's unit: `BOOTSTRAPS`
  resamples of the half's genes drawn with replacement, as many as it holds, each share the resample's molecules in
  that fate over its molecules;
- `relabel_share`: the molecules the route places right as a share of those the ceiling (`oracle`, the best
  relabelling of the older release's matrix) places right on the same genes, with its interval from the same
  resamples (the ratio of the two sums in each); the ceiling's own is 1;
- `genes`, `molecules`, `judged_units` and `left_out_seen`, as in `scores.tsv`; `bootstraps` and `seed`.

**Every library of an organism pooled** (`library` = `all_<organism>`, `POOLED`): for every rule and pair, a row per
part, half and route over the libraries of the organism whose scores of the label hold that pair (`libraries`, their
number), molecule-weighted as each library's row (the molecules of every library in that fate over the molecules of
every library), with the lowest and highest of the libraries' own shares beside it (`library_right_share_min`,
`library_right_share_max`). Its intervals come from a bootstrap over genes in which a gene id is one unit wherever it
was counted: each resample draws gene ids with all their rows across the libraries (a gene's molecules summed over the
libraries first), so `genes` and `judged_units` count distinct gene ids, and `left_out_seen` the distinct gene ids left
out as seen. Beside it, `tables/<label>/intervals_paired.tsv` and its twin give on the pooled genes each route whose
per-gene tables have a sealed twin (IDTrack's routes and those composed with them) less the careful route (`CAREFUL`,
Ensembl's record walked through its tiers, a baseline of the scoring), in the share of molecules placed right and on
another gene (`endpoint`): `difference` with its interval (`low`, `high`) from the same resamples, so that both routes
of a difference are drawn on the same genes.

The resamples of a cell (library, rule, pair, part, half) come from a generator seeded by `SEED` and the cell's name,
the same for every route of the cell, so that each route's interval and each route's share of the ceiling are drawn
on the same genes, and no cell's draws depend on which routes or which other cells were scored.

A route's per-gene table is read with its sealed twin (`genes_<route>_sealed.tsv`, where the scoring writes one) by one
reader, `with_twin`, so that every half of every route is read whichever routes' tables the scoring splits. The rows
that lie in the sealed twin `intervals_sealed.tsv` are the rows of a half held out (`fold.held_out`) of a route whose
rows the scores' own twins hold (`score.held`) or whose per-gene table the scoring splits into a twin; the published
table holds every other row.
"""
import argparse
import hashlib
import os

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.recount import layout as LY
from idtrack_reproducibility.experiments.recount import score as SC
from idtrack_reproducibility.experiments.recount import sources as S

BOOTSTRAPS = 2000
SEED = 20261130
CHUNK = 250
"""Resamples drawn at once (the draws are the same for any chunk size only where it stays this one)."""
CEILING = "oracle"
RULES = ("exon50", "genebody50")
SHARES = ("right", "another_gene")
POOLED = "all_{organism}"
"""The name of the row pooled over every library of an organism (the column `library`)."""
CAREFUL = "release_aware_tiers"
"""The baseline each held-out route is paired with on the pooled genes (`intervals_paired.tsv`)."""
if CAREFUL not in SC.BASELINES:
    raise SystemExit(f"{CAREFUL}: not a baseline of the scoring (score.BASELINES)")
COLUMNS = ["library", "rule", "a", "b", "across_assemblies", "part", "fold", "route", "genes", "molecules",
           "right_share", "right_share_low", "right_share_high", "another_gene_share", "another_gene_share_low",
           "another_gene_share_high", "relabel_share", "relabel_share_low", "relabel_share_high", "judged_units",
           "left_out_seen", "bootstraps", "seed", "libraries", "library_right_share_min", "library_right_share_max"]
PAIRED_COLUMNS = ["library", "rule", "a", "b", "across_assemblies", "part", "fold", "route", "baseline", "endpoint",
                  "difference", "low", "high", "genes", "molecules", "judged_units", "left_out_seen", "bootstraps",
                  "seed", "libraries"]


def with_twin(path):
    """A table and its sealed twin beside it (`<name>_sealed.tsv`), where there is one, read as one table: the one
    reader of this module's inputs."""
    twin = path[:-4] + "_sealed.tsv"
    parts = [pd.read_csv(p, sep="\t", keep_default_na=False, low_memory=False) for p in (path, twin)
             if os.path.exists(p)]
    return pd.concat(parts, ignore_index=True) if parts else None


def has_twin(path):
    return os.path.exists(path[:-4] + "_sealed.tsv")


def cell_seed(*key):
    """The seed of a cell's resamples: `SEED` and the first eight hexadecimal digits of SHA-256 of the cell's name."""
    return [SEED, int(hashlib.sha256("/".join(str(k) for k in key).encode()).hexdigest()[:8], 16)]


def resample_sums(values, seed, n_boot=BOOTSTRAPS):
    """(n_boot, columns): the column sums of `values` (genes x columns) over `n_boot` resamples of its rows drawn with
    replacement, as many as it has, from a generator seeded by `seed`."""
    n = len(values)
    rng = np.random.default_rng(seed)
    out = np.empty((n_boot, values.shape[1]))
    for start in range(0, n_boot, CHUNK):
        c = min(CHUNK, n_boot - start)
        idx = rng.integers(0, n, size=(c, n))
        w = np.bincount((idx + n * np.arange(c)[:, None]).ravel(), minlength=c * n).reshape(c, n)
        out[start:start + c] = w @ values
    return out


def _interval(num, den):
    with np.errstate(divide="ignore", invalid="ignore"):
        r = num / den
    r = r[np.isfinite(r)]
    return (float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))) if len(r) else (float("nan"), float("nan"))


def _share(num, den):
    return float(num / den) if den else float("nan")


def load_pair(truth_dir, label):
    """One library's rule and pair: (its routes, the ceiling first; its per-gene frame, the ceiling's table with each
    route's molecules placed right, `right:<route>`, and on another gene, `another_gene:<route>`; its markers; the
    parts its scores hold; the routes whose per-gene table has a sealed twin)."""
    sc = with_twin(os.path.join(truth_dir, f"scores_{label}.tsv"))
    routes = list(dict.fromkeys(sc["route"]))
    if CEILING not in routes:
        raise SystemExit(f"{truth_dir}: the scores of {label} hold no row of the ceiling ({CEILING})")
    routes = [CEILING] + [r for r in routes if r != CEILING]
    paths = {r: os.path.join(truth_dir, f"genes_{r}.tsv") for r in routes}
    twinned = {r for r, p in paths.items() if has_twin(p)}
    tables = {}
    for r, p in paths.items():
        t = with_twin(p)
        if t is None:
            raise SystemExit(f"{p}: no per-gene table of a route the scores of {label} hold")
        tables[r] = t.set_index("a_gene")
    base = tables[CEILING]
    genes = base.index
    for r, t in tables.items():
        if len(t) != len(genes) or not t.index.isin(genes).all():
            raise SystemExit(f"{paths[r]}: not the genes of the ceiling's table ({len(t)} against {len(genes)})")
    frame = base.reset_index()
    for r in routes:
        for k in SHARES:
            frame[f"{k}:{r}"] = tables[r][k].reindex(genes).to_numpy(dtype=float)
    mp = os.path.join(truth_dir, "markers.tsv")
    markers = set(pd.read_csv(mp, sep="\t", keep_default_na=False)["gene"]) if os.path.exists(mp) else set()
    return routes, frame, markers, set(sc["part"]), twinned


def values_of(x, routes):
    """(genes x columns) of a cell's rows: the molecules, then each route's molecules placed right, then on another
    gene."""
    cols = ["molecules"] + [f"right:{r}" for r in routes] + [f"another_gene:{r}" for r in routes]
    return x[cols].to_numpy(dtype=float)


def cell_rows(row0, routes, values, boot):
    """The rows of one cell (`row0`: its key, genes, molecules, judged units, genes left out), one per route, from the
    cell's sums (`values`) and its resamples' sums (`boot`, or None for no gene)."""
    k = len(routes)
    tot = values.sum(axis=0) if len(values) else np.zeros(values.shape[1])
    rows = []
    for j, r in enumerate(routes):
        row = dict(row0, route=r, molecules=int(tot[0]))
        for name, col, den in (("right_share", 1 + j, 0), ("another_gene_share", 1 + k + j, 0),
                               ("relabel_share", 1 + j, 1)):
            row[name] = _share(tot[col], tot[den])
            lo, hi = _interval(boot[:, col], boot[:, den]) if boot is not None else (float("nan"),) * 2
            row[f"{name}_low"], row[f"{name}_high"] = lo, hi
        rows.append(dict(row, bootstraps=BOOTSTRAPS, seed=SEED))
    return rows


def pair_rows(truth_dir, label, key, loaded=None):
    """The rows of one library, rule and pair: every part, half and route of its scores of `label`. Returns (rows,
    the routes whose per-gene table has a sealed twin)."""
    routes, frame, markers, parts, twinned = loaded or load_pair(truth_dir, label)
    rows = []
    for pt in SC.PARTS:
        if pt not in parts:
            continue
        for half, x, left in SC.halves(SC.part(frame, pt, markers)):
            values = values_of(x, routes)
            boot = resample_sums(values, cell_seed(*key.values(), pt, half)) if len(x) else None
            row0 = dict(key, part=pt, fold=half, genes=int(len(x)), judged_units=FO.judged_units(x["a_gene"], str),
                        left_out_seen=left)
            rows += cell_rows(row0, routes, values, boot)
    return rows, twinned


def pooled_rows(key, loaded, own):
    """The rows pooled over the libraries of one organism, rule and pair (module docstring): `loaded` is {library:
    `load_pair`'s tuple}, `own` the libraries' own rows (for the range of their shares). Returns (rows, paired
    rows)."""
    routes = [r for r in next(iter(loaded.values()))[0] if all(r in v[0] for v in loaded.values())]
    held_routes = [r for r in routes if any(r in v[4] for v in loaded.values())]
    lo_hi = {}
    for r in own:
        lo_hi.setdefault((r["part"], r["fold"], r["route"]), []).append(r["right_share"])
    rows, paired = [], []
    for pt in SC.PARTS:
        if not all(pt in v[3] for v in loaded.values()):
            continue
        x = pd.concat([SC.part(v[1], pt, v[2]) for v in loaded.values()], ignore_index=True)
        for half, y, left in SC.halves(x):
            g = y.groupby("a_gene", sort=True)[["molecules"] + [f"{k}:{r}" for k in SHARES for r in routes]].sum()
            values = values_of(g, routes)
            boot = resample_sums(values, cell_seed(*key.values(), pt, half)) if len(g) else None
            row0 = dict(key, part=pt, fold=half, genes=int(len(g)), judged_units=int(len(g)), left_out_seen=left)
            for r in cell_rows(row0, routes, values, boot):
                own_shares = [v for v in lo_hi.get((pt, half, r["route"]), []) if v == v]
                rows.append(dict(r, libraries=len(loaded),
                                 library_right_share_min=min(own_shares) if own_shares else float("nan"),
                                 library_right_share_max=max(own_shares) if own_shares else float("nan")))
            col = {r: j for j, r in enumerate(routes)}
            if boot is None or CAREFUL not in col:
                continue
            k, base = len(routes), CAREFUL
            for r in held_routes:
                for e, off in (("right", 1), ("another_gene", 1 + k)):
                    a, b = values[:, off + col[r]].sum(), values[:, off + col[base]].sum()
                    lo, hi = _interval(boot[:, off + col[r]] - boot[:, off + col[base]], boot[:, 0])
                    paired.append(dict(key, part=pt, fold=half, route=r, baseline=base, endpoint=e,
                                       difference=_share(a - b, values[:, 0].sum()), low=lo, high=hi,
                                       genes=int(len(g)), molecules=int(values[:, 0].sum()),
                                       judged_units=int(len(g)), left_out_seen=left, bootstraps=BOOTSTRAPS,
                                       seed=SEED, libraries=len(loaded)))
    return rows, paired


def held(t, twinned):
    """Whether each row lies in the sealed twin: a half held out of a route the scores' twins hold (`score.held`) or
    whose per-gene table has a twin (`twinned`)."""
    if not len(t):
        return pd.Series(False, index=t.index, dtype=bool)
    orgs = [organism_of(x) for x in t["library"]]
    by_rule = SC.held(t, orgs).to_numpy()
    by_twin = [r in twinned and FO.held_out(h, o) for r, h, o in zip(t["route"], t["fold"], orgs)]
    return pd.Series(by_rule | np.array(by_twin, dtype=bool), index=t.index, dtype=bool)


def organism_of(library):
    """The organism of a library, or of the row pooled over an organism's libraries (`POOLED`)."""
    if library in S.LIBRARIES:
        return S.LIBRARIES[library]["organism"]
    head, tail = POOLED.split("{organism}")
    if library.startswith(head) and library.endswith(tail):
        return library[len(head):len(library) - len(tail)]
    raise SystemExit(f"{library}: neither a library nor a pooled row")


def write(label, out=None):
    """`intervals.tsv` and `intervals_paired.tsv` with their sealed twins in `tables/<label>/` (or `out`); returns the
    published table's path."""
    out = out or LY.path("tables", label)
    rows, paired, twinned = [], [], set()
    organisms = list(dict.fromkeys(spec["organism"] for spec in S.LIBRARIES.values()))
    for org in organisms:
        libraries = [lib for lib, spec in S.LIBRARIES.items() if spec["organism"] == org]
        for rule in RULES:
            for a, b in S.pairs(org):
                across = S.assembly_of(org, a) != S.assembly_of(org, b)
                loaded, own = {}, []
                for lib in libraries:
                    td = LY.path("truth", lib, rule, f"{a}_{b}")
                    if not os.path.exists(os.path.join(td, f"scores_{label}.tsv")):
                        continue
                    loaded[lib] = load_pair(td, label)
                    key = dict(library=lib, rule=rule, a=a, b=b, across_assemblies=across)
                    r, tw = pair_rows(td, label, key, loaded[lib])
                    own += r
                    twinned |= tw
                rows += own
                if loaded:
                    key = dict(library=POOLED.format(organism=org), rule=rule, a=a, b=b, across_assemblies=across)
                    r, p = pooled_rows(key, loaded, own)
                    rows += r
                    paired += p
    os.makedirs(out, exist_ok=True)
    path = os.path.join(out, "intervals.tsv")
    for name, table, cols in (("intervals", rows, COLUMNS), ("intervals_paired", paired, PAIRED_COLUMNS)):
        t = pd.DataFrame(table, columns=cols)
        h = held(t, twinned)
        t[~h].to_csv(os.path.join(out, f"{name}.tsv"), sep="\t", index=False)
        t[h].to_csv(os.path.join(out, f"{name}_sealed.tsv"), sep="\t", index=False)
    return path


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.recount.intervals")
    ap.add_argument("--label", required=True, help="the version of IDTrack's answers the scores hold")
    a = ap.parse_args(argv)
    print(write(a.label))


if __name__ == "__main__":
    main()
