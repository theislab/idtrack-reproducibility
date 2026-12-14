"""The opening example under the tests an analyst runs: the two samples of one series whose gene lists are of two
releases (docs/experiments/survey.md, "One series, two references"), joined by name, compared cell by cell by the
differential tests that the two common toolkits apply by default (docs/experiments/survey.md, "The opening example
under the toolkits' default tests").

    python -m idtrack_reproducibility.experiments.survey.opening_tests [--series <accession> ...] [--store <folder>]

The rule, fixed before any test was run:

- **What is read.** For each series, its two samples by their roles, `older` and `newer`, with their gene lists and
  matrices as the survey's record of the instance names them (`records/census/instance_<series>.json`, `lists`), and
  the files from the survey's store (`instance.stored`): the list's two columns, gene id and name
  (`instance.rows_of`), and the matrix in Matrix Market form, features by barcodes. The series: the case the paper
  opens on (`case.SERIES`) and the instance the census's rule chooses (`records/census/instance.json`). Nothing is
  fetched: a file the store lacks stops the step. The molecules of each sample, the names and the fold ranking's count
  of one gene under two names among its 50 largest differences are computed again from the files and checked against
  the instance's record; the step stops where they differ.
- **Cells.** A barcode with at least `MIN_FEATURES` (200) detected features (features with at least one molecule) in
  its sample's matrix: the filter of both toolkits' tutorials (Seurat's `min.features = 200`, scanpy's
  `pp.filter_cells(min_genes=200)`). It keeps the cells of a filtered matrix and removes the empty droplets of an
  unfiltered one.
- **Joins.** By name on the union of the two samples' names: a name's molecules in a cell are the sum over the rows of
  its sample that carry the name (the instance's join by name), and a name absent from a sample counts zero in that
  sample's cells. By gene id the same over the rows' gene ids. The intersection join keeps the names both samples
  carry (the Python toolkit's default for concatenating two samples).
- **Normalization.** Each cell's molecules over all its rows are its library; a value is log1p(molecules / library x
  10,000) (Seurat's `NormalizeData`, method `LogNormalize`, scale factor 10,000; scanpy's `pp.normalize_total` with
  `target_sum=1e4`, then `pp.log1p`). The t-test is also run at scanpy's own default target, the median library over
  the cells of both samples (`normalize_total` without `target_sum`).
- **Test (i): Wilcoxon's rank-sum test as Seurat's `FindMarkers` applies it by default** (`test.use = "wilcox"`,
  `ident.1` the older sample, `ident.2` the newer). Per gene: the fractions of the two samples' cells with a molecule
  (`pct.1`, `pct.2`, rounded to three places, as Seurat rounds them); the log fold change
  log2(mean(expm1(x1)) + 1) - log2(mean(expm1(x2)) + 1) (Seurat's mean of the normalized values with pseudocount 1,
  base 2); kept where max(`pct.1`, `pct.2`) >= `min.pct` and |log fold change| >= `logfc.threshold`; then the
  two-sided rank-sum test over the two samples' cells, by the normal approximation with the correction for ties and
  for continuity (R's `wilcox.test` at samples of this size; `scipy.stats.mannwhitneyu`, method `asymptotic`), its P
  value in double precision (the smallest values are 0 alike). Two settings of the filters (`SEURAT`): Seurat 4's
  defaults (`min.pct` 0.1, `logfc.threshold` 0.25) and Seurat 5's (`min.pct` 0.01, `logfc.threshold` 0.1). Two orders:
  by P value, ties by absolute log fold change (`abs`), and by P value, ties by log fold change, largest first, as
  Seurat orders its table (`signed`); the remaining ties by name.
- **Test (ii): scanpy's `tl.rank_genes_groups` by default** (`method="t-test"`, groups by sample, reference `rest`, so
  each sample against the other). Per gene Welch's t statistic of the normalized values (means and variances with one
  degree of freedom; a statistic that is not a number is 0, as scanpy sets it). Its default output is two lists: the
  older sample's genes by the statistic, largest first, and the newer's by its negative (`older`, `newer`); beside
  them both together by the absolute statistic (`rankby_abs=True`, `abs`). At the target of 10,000 and at scanpy's
  default target (`median`).
- **What is counted.** For each test, setting and order, the 50 top genes (`TOP`): under the join by name, those that
  are one gene under two names by the instance's rule (`instance.top_rows`: an id the name carries in one sample carries
  another name in the other), with their names; under the join by gene id, the 50 top ids whose two lists give them
  different names (a renamed gene, one row under this join), with their names. For the intersection join: of the names
  the instance's fold ranking marks as one gene under two names among its 50 (`measures.log2_ratio` of the instance's
  record), those it drops (the name is absent from one sample); the names it drops in all (the union's less the
  intersection's) and the rows of each sample whose name it drops.
- **The toolkits' defaults followed**, from their documentation: Seurat 4.4 and 5.1 (`NormalizeData`,
  `FindMarkers`), scanpy 1.10 (`pp.filter_cells`, `pp.normalize_total`, `pp.log1p`, `tl.rank_genes_groups`). No
  toolkit is run: the tests are written with numpy and scipy.

Writes `<store>/survey/records/census/opening_tests_<series>.json` (`after_store.root`: the argument `--store`, else
the variable `IDTRACK_REPRO_AFTER_STORE`, else the configuration's experiments location).
"""

from __future__ import annotations

import argparse
import collections
import gzip
import io
import json
import math
import os

import numpy as np
import scipy.io
import scipy.sparse as sp
import scipy.stats

from idtrack_reproducibility.experiments import after_store as AS
from idtrack_reproducibility.experiments.survey import case as CASE
from idtrack_reproducibility.experiments.survey import census as CE
from idtrack_reproducibility.experiments.survey import instance as IN

TOP = 50
MIN_FEATURES = 200
SCALE = 1e4
SEURAT = {"seurat4": dict(min_pct=0.1, logfc_threshold=0.25), "seurat5": dict(min_pct=0.01, logfc_threshold=0.1)}
"""The two settings of `FindMarkers`' filters: Seurat 4's defaults and Seurat 5's."""
CHUNK = 256
"""Genes tested at once (a dense block of genes by cells)."""


def out_path(series: str, store: str | None = None) -> str:
    return AS.path("survey", "records", "census", f"opening_tests_{series}.json", store=store)


def series_default() -> list[str]:
    """The case the paper opens on and the instance the census's rule chooses."""
    with open(CE.rec("instance.json")) as fh:
        chosen = json.load(fh)["series"]
    return list(dict.fromkeys([CASE.SERIES, chosen]))


def read_matrix(data: bytes) -> sp.csr_matrix:
    """A Matrix Market file (gzipped or not) as features by barcodes."""
    raw = gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data
    return sp.csr_matrix(scipy.io.mmread(io.BytesIO(raw)))


def sample(record: dict) -> dict:
    """One sample of the instance's record: its rows (id, name), its matrix, its cells (`MIN_FEATURES`)."""
    feats = IN.rows_of(IN.stored(record["sample"], record["list"]))
    raw = IN.stored(record["sample"], record["matrix"])
    if raw is None:
        raise SystemExit(f"opening_tests: {record['matrix']} is not stored")
    m = read_matrix(raw)
    if m.shape[0] != len(feats):
        raise SystemExit(f"opening_tests: {record['matrix']} has {m.shape[0]} rows, its list {len(feats)}")
    detected = np.asarray((m > 0).sum(axis=0)).ravel()
    cells = np.flatnonzero(detected >= MIN_FEATURES)
    totals = np.asarray(m.sum(axis=1)).ravel()
    by_name, by_id, ids_of, name_of = collections.Counter(), collections.Counter(), collections.defaultdict(set), {}
    for k, (i, n) in enumerate(feats):
        by_name[n] += float(totals[k])
        by_id[i] += float(totals[k])
        ids_of[n].add(i)
        name_of[i] = n
    return dict(sample=record["sample"], feats=feats, matrix=m.tocsc()[:, cells].tocsr(), barcodes=m.shape[1],
                cells=len(cells), total=float(totals.sum()), by_name=by_name, by_id=by_id, ids_of=ids_of,
                name_of=name_of)


def joined(sides: list[dict], key: str, keys: list[str]) -> sp.csr_matrix:
    """keys by cells of both samples (older's cells first): each key's molecules in a cell summed over the rows of its
    sample that carry it (`key` 0: the gene id, 1: the name); a key a sample lacks is zero there."""
    at = {k: j for j, k in enumerate(keys)}
    blocks = []
    for s in sides:
        rows = [at.get(f[key]) for f in s["feats"]]
        keep = [r is not None for r in rows]
        agg = sp.csr_matrix((np.ones(sum(keep)), ([r for r in rows if r is not None], np.flatnonzero(keep))),
                            shape=(len(keys), len(rows)))
        blocks.append(agg @ s["matrix"])
    return sp.hstack(blocks).tocsr()


def normalized(counts: sp.csr_matrix, library: np.ndarray, target: float) -> sp.csr_matrix:
    """log1p(molecules / library x target), cells as columns."""
    x = counts.multiply(1.0 / library[None, :]).tocsr() * target
    x = sp.csr_matrix(x)
    x.data = np.log1p(x.data)
    return x


def wilcoxon(x: sp.csr_matrix, n1: int, keys: list[str], setting: dict) -> list[dict]:
    """Test (i) on genes x cells (the first `n1` cells the older sample's): every gene kept by the filters with its
    fractions, log fold change and P value."""
    a, b = x[:, :n1], x[:, n1:]
    n2 = x.shape[1] - n1
    pct1 = np.round(np.asarray((a > 0).sum(axis=1)).ravel() / n1, 3)
    pct2 = np.round(np.asarray((b > 0).sum(axis=1)).ravel() / n2, 3)
    m1 = np.asarray(a.expm1().mean(axis=1)).ravel()
    m2 = np.asarray(b.expm1().mean(axis=1)).ravel()
    lfc = np.log2(m1 + 1) - np.log2(m2 + 1)
    keep = np.flatnonzero((np.maximum(pct1, pct2) >= setting["min_pct"]) & (np.abs(lfc) >= setting["logfc_threshold"]))
    pv = np.empty(len(keep))
    for s in range(0, len(keep), CHUNK):
        idx = keep[s:s + CHUNK]
        da, db = a[idx].toarray(), b[idx].toarray()
        pv[s:s + CHUNK] = scipy.stats.mannwhitneyu(da, db, axis=1, alternative="two-sided", method="asymptotic",
                                                   use_continuity=True).pvalue
    return [dict(key=keys[g], p=float(p), lfc=float(lfc[g]), pct1=float(pct1[g]), pct2=float(pct2[g]))
            for g, p in zip(keep, pv)]


def ttest(x: sp.csr_matrix, n1: int, keys: list[str]) -> list[dict]:
    """Test (ii) on genes x cells: every gene's Welch t statistic of the older sample against the newer (not a number
    set to 0)."""
    a, b = x[:, :n1], x[:, n1:]
    n2 = x.shape[1] - n1

    def mean_var(m, n):
        mean = np.asarray(m.mean(axis=1)).ravel()
        sq = np.asarray(m.multiply(m).mean(axis=1)).ravel()
        return mean, (sq - mean ** 2) * n / (n - 1)

    m1, v1 = mean_var(a, n1)
    m2, v2 = mean_var(b, n2)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = (m1 - m2) / np.sqrt(v1 / n1 + v2 / n2)
    t[~np.isfinite(t)] = 0.0
    return [dict(key=k, t=float(s)) for k, s in zip(keys, t)]


def rankings_wilcoxon(res: list[dict]) -> dict[str, list[str]]:
    return {"abs": [r["key"] for r in sorted(res, key=lambda r: (r["p"], -abs(r["lfc"]), r["key"]))[:TOP]],
            "signed": [r["key"] for r in sorted(res, key=lambda r: (r["p"], -r["lfc"], r["key"]))[:TOP]]}


def rankings_ttest(res: list[dict]) -> dict[str, list[str]]:
    return {"older": [r["key"] for r in sorted(res, key=lambda r: (-r["t"], r["key"]))[:TOP]],
            "newer": [r["key"] for r in sorted(res, key=lambda r: (r["t"], r["key"]))[:TOP]],
            "abs": [r["key"] for r in sorted(res, key=lambda r: (-abs(r["t"]), r["key"]))[:TOP]]}


def judged(sides: list[dict], ranked: list[str], by: str, stats: dict) -> dict:
    """The 50 top keys of a ranking judged: by name, one gene under two names (`instance.top_rows`); by gene id, the
    ids whose two lists give them different names."""
    a, b = sides
    if by == "name":
        pm = lambda x, k, key: 1e6 * x[key].get(k, 0) / x["total"]  # noqa: E731
        top = IN.top_rows(a, b, ranked, pm)
        rows = [dict(name=r["name"], rank=r["rank"], one_gene_two_names=r["one_gene_two_names"],
                     other_names=r["other_names"], ids=r["ids"], **stats[r["name"]]) for r in top]
        return dict(top=rows, one_gene_two_names=sum(1 for r in rows if r["one_gene_two_names"]),
                    names=[r["name"] for r in rows if r["one_gene_two_names"]])
    rows = []
    for rank, i in enumerate(ranked, 1):
        names = [a["name_of"].get(i), b["name_of"].get(i)]
        rows.append(dict(id=i, rank=rank, names=names, renamed=bool(all(names) and names[0] != names[1]), **stats[i]))
    return dict(top=rows, renamed=sum(1 for r in rows if r["renamed"]),
                names=[r["names"] for r in rows if r["renamed"]])


def check(series: str, sides: list[dict], record: dict) -> dict:
    """The files read again against the instance's record: each sample's rows and molecules, and the fold ranking's
    count of one gene under two names among its 50 (`instance.opening`'s measure `log2_ratio`)."""
    for role, s in zip(IN.ROLES, sides):
        want = record["lists"][role]
        if (len(s["feats"]), s["total"]) != (want["rows"], float(want["molecules"])):
            raise SystemExit(f"opening_tests: {series} {role}: {len(s['feats'])} rows and {s['total']} molecules, "
                             f"the record {want['rows']} and {want['molecules']}")
    a, b = sides
    pm = lambda x, k, key: 1e6 * x[key].get(k, 0) / x["total"]  # noqa: E731
    names = set(a["by_name"]) | set(b["by_name"])
    lfc = lambda n: abs(math.log2((pm(a, n, "by_name") + 1) / (pm(b, n, "by_name") + 1)))  # noqa: E731
    ranked = sorted((n for n in names if max(a["by_name"].get(n, 0), b["by_name"].get(n, 0)) >= IN.MIN_MOLECULES),
                    key=lambda n: (-lfc(n), n))[:TOP]
    got = sum(1 for r in IN.top_rows(a, b, ranked, pm) if r["one_gene_two_names"])
    want = record["measures"]["log2_ratio"]["one_gene_two_names"]
    if got != want:
        raise SystemExit(f"opening_tests: {series}: the fold ranking gives {got} of one gene under two names, the "
                         f"record {want}")
    return dict(fold_ranking_one_gene_two_names=got)


def run(series: str, store: str | None = None) -> dict:
    with open(CE.rec(f"instance_{series}.json")) as fh:
        record = json.load(fh)
    sides = [sample(record["lists"][role]) for role in IN.ROLES]
    checked = check(series, sides, record)
    a, b = sides
    n1 = a["cells"]
    library = np.concatenate([np.asarray(s["matrix"].sum(axis=0)).ravel() for s in sides])
    out = dict(series=series, half="open", rule=__doc__.split("The rule, fixed before any test was run:")[1].strip(),
               samples={role: dict(sample=s["sample"], rows=len(s["feats"]), barcodes=s["barcodes"], cells=s["cells"],
                                   molecules=s["total"]) for role, s in zip(IN.ROLES, sides)},
               checked=checked, min_features=MIN_FEATURES, top=TOP, joins={})
    names_a, names_b = {f[1] for f in a["feats"]}, {f[1] for f in b["feats"]}
    for by, key, keys in (("name", 1, sorted(names_a | names_b)),
                          ("id", 0, sorted({f[0] for f in a["feats"]} | {f[0] for f in b["feats"]}))):
        counts = joined(sides, key, keys)
        res = {}
        x = normalized(counts, library, SCALE)
        for setting, values in SEURAT.items():
            w = wilcoxon(x, n1, keys, values)
            stats = {r["key"]: dict(p=r["p"], lfc=r["lfc"], pct1=r["pct1"], pct2=r["pct2"]) for r in w}
            for order, ranked in rankings_wilcoxon(w).items():
                res[f"wilcoxon.{setting}.{order}"] = dict(genes_tested=len(w), **judged(sides, ranked, by, stats))
        for target_name, target in (("10000", SCALE), ("median", float(np.median(library)))):
            xt = x if target_name == "10000" else normalized(counts, library, target)
            t = ttest(xt, n1, keys)
            stats = {r["key"]: dict(t=r["t"]) for r in t}
            for order, ranked in rankings_ttest(t).items():
                res[f"ttest.{target_name}.{order}"] = dict(target=target, **judged(sides, ranked, by, stats))
        out["joins"][by] = dict(keys=len(keys), tests=res)
    marked = [n for n, r in record["measures"]["log2_ratio"]["top"].items() if r["one_gene_two_names"]]
    out["intersection"] = dict(
        names_union=len(names_a | names_b), names_shared=len(names_a & names_b),
        names_dropped=len((names_a | names_b) - (names_a & names_b)),
        rows_dropped={role: sum(1 for f in s["feats"] if f[1] not in (names_b if role == "older" else names_a))
                      for role, s in zip(IN.ROLES, sides)},
        fold_ranking_marked=len(marked),
        fold_ranking_marked_dropped=sum(1 for n in marked if n not in names_a & names_b),
        fold_ranking_marked_dropped_names=sorted(n for n in marked if n not in names_a & names_b))
    path = out_path(series, store)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".part", "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    os.replace(path + ".part", path)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--series", nargs="*", default=None, help="default: the case and the instance the rule chooses")
    ap.add_argument("--store", default=None, help="the folder laid out as the experiments location (after_store.root)")
    a = ap.parse_args(argv)
    for s in a.series or series_default():
        run(s, a.store)
        print(out_path(s, a.store))


if __name__ == "__main__":
    main()
