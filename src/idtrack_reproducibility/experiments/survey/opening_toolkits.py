"""The opening example through the toolkits as shipped: the two samples of each series of the default tests
(`opening_tests.py`; docs/experiments/survey.md, "The opening example under the toolkits' default tests") given to
Scanpy and to Seurat themselves, each at the version an environment file of this repository pins, and their own
rankings judged as the default tests' are (docs/experiments/survey.md, "The opening example through the toolkits as
shipped").

    python -m idtrack_reproducibility.experiments.survey.opening_toolkits --rscript <Rscript> [--series <accession> ...] \
        [--store <folder>]

Run in the environment of `environments/exp_integration.yml` (Scanpy and AnnData); `--rscript` is the `Rscript` of
the environment of `environments/g_r.yml` (Seurat).

The rule, fixed before any toolkit was run:

- **What is read, the cells and the joins.** Those of the default tests, unchanged (`opening_tests.sample`,
  `opening_tests.check`: the same series, samples, files and checks against the instance's record; a cell a barcode
  with at least 200 detected features). Each sample is given to the toolkit as its own matrix of counts, one feature
  per name (join by name) or per gene id (join by gene id), a feature's molecules in a cell the sum over the sample's
  rows that carry it (`opening_tests.joined` on the one sample), as the default tests join; the toolkit joins the two
  samples itself on the union of their features, a feature a sample lacks counting zero there.
- **Scanpy** (`SCANPY`): each sample an `AnnData` of cells by features, the counts as `float32` (as Scanpy's readers
  give them); `anndata.concat` of the two with `join="outer"` (the union of the features), the sample as the group;
  `pp.normalize_total` then `pp.log1p`, at the target of 10,000 (`target_sum=1e4`, the tutorial of three thousand
  blood cells) and at Scanpy's own default (the median library, the tutorial of preprocessing and clustering); then
  `tl.rank_genes_groups(adata, groupby="sample")` with every other argument at its default (the method the version
  takes by default is recorded with its parameters). Its two lists: the older sample's genes and the newer's, in the
  order `rank_genes_groups` gives them.
- **Seurat** (`opening_toolkits.R`): each sample `CreateSeuratObject(counts=...)` with its defaults; `merge` of the two;
  `NormalizeData` with its defaults; `JoinLayers` (which Seurat's documentation asks before a differential test on a
  merged object); `FindMarkers(ident.1 = <older>, ident.2 = <newer>)` with every other argument at its default. Its
  list: the table's rows in the order `FindMarkers` returns them. A feature Seurat renames is read back by its input
  name (`features.tsv` of the run); every message and warning the calls give is stored.
- **What is counted.** For each toolkit, join and list, the 50 top features (`opening_tests.TOP`), judged by the
  default tests' function (`opening_tests.judged`): by name, those that are one gene under two names, with their names;
  by gene id, those whose two lists give them different names. Beside each, the default tests' count for the same test
  (Scanpy's lists: the t-test at the same target, `ttest.<target>.older` and `.newer`; Seurat's: Seurat 5's filters in
  Seurat's order, `wilcoxon.seurat5.signed`) and the number of the toolkit's 50 among that test's 50; the versions run.
- **Versions.** Scanpy and AnnData as `environments/exp_integration.yml` pins them, Seurat as `environments/g_r.yml`
  pins it; the versions read from the environments at the run are stored with the results.

Writes `<store>/survey/records/census/opening_toolkits_<series>.json` (`after_store.root`: the argument `--store`, else
the variable `IDTRACK_REPRO_AFTER_STORE`, else the configuration's experiments location); Seurat's inputs and outputs
lie in a folder of the system's temporary space, removed after the run.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
import tempfile

import numpy as np
import scipy.io
import scipy.sparse as sp

from idtrack_reproducibility.experiments import after_store as AS
from idtrack_reproducibility.experiments.survey import census as CE
from idtrack_reproducibility.experiments.survey import instance as IN
from idtrack_reproducibility.experiments.survey import opening_tests as OT

HERE = os.path.dirname(os.path.abspath(__file__))
R_SCRIPT = os.path.join(HERE, "opening_toolkits.R")
TARGETS = (("10000", 1e4), ("median", None))
"""Scanpy's two normalizations: the tutorial's target of 10,000, and `normalize_total`'s default (the median)."""
BESIDE = {"scanpy.10000.older": "ttest.10000.older", "scanpy.10000.newer": "ttest.10000.newer",
          "scanpy.median.older": "ttest.median.older", "scanpy.median.newer": "ttest.median.newer",
          "seurat.findmarkers": "wilcoxon.seurat5.signed"}
"""Each toolkit's list beside the default test written out that follows it (`opening_tests`)."""


def out_path(series: str, store: str | None = None) -> str:
    return AS.path("survey", "records", "census", f"opening_toolkits_{series}.json", store=store)


def per_sample(side: dict, key: int) -> tuple[sp.csr_matrix, list[str]]:
    """One sample's counts, features by cells, one feature per name (`key` 1) or gene id (0), summed over its rows."""
    keys = sorted({f[key] for f in side["feats"]})
    return OT.joined([side], key, keys), keys


def scanpy_lists(sides: list[dict], key: int) -> tuple[dict, dict]:
    """({list: ranked features}, what was run) of Scanpy on the two samples (module docstring)."""
    import anndata as ad
    import pandas as pd
    import scanpy as sc

    parts = []
    for role, s in zip(IN.ROLES, sides):
        m, keys = per_sample(s, key)
        x = sp.csr_matrix(m.T, dtype=np.float32)
        parts.append(ad.AnnData(X=x, obs=pd.DataFrame(index=[f"{role}_{i}" for i in range(x.shape[0])]),
                                var=pd.DataFrame(index=keys)))
    out, run = {}, {}
    for name, target in TARGETS:
        adata = ad.concat(parts, join="outer", label="sample", keys=list(IN.ROLES))
        sc.pp.normalize_total(adata, target_sum=target)
        sc.pp.log1p(adata)
        sc.tl.rank_genes_groups(adata, groupby="sample")
        res = adata.uns["rank_genes_groups"]
        for role in IN.ROLES:
            out[f"scanpy.{name}.{role}"] = [str(g) for g in res["names"][role]]
            out[f"scanpy.{name}.{role}.scores"] = [float(v) for v in res["scores"][role]]
        run[name] = dict(params={k: (v if isinstance(v, (str, int, float, bool)) or v is None else str(v))
                                 for k, v in res["params"].items()},
                         features=int(adata.n_vars), cells={r: int((adata.obs["sample"] == r).sum()) for r in IN.ROLES},
                         dtype=str(adata.X.dtype))
    return out, run


def seurat_lists(sides: list[dict], key: int, rscript: str) -> tuple[dict, dict]:
    """({list: ranked features}, what was run) of Seurat on the two samples (module docstring, `opening_toolkits.R`)."""
    folder = tempfile.mkdtemp(prefix="opening_toolkits_")
    try:
        for role, s in zip(IN.ROLES, sides):
            m, keys = per_sample(s, key)
            scipy.io.mmwrite(os.path.join(folder, f"{role}.mtx"), sp.coo_matrix(m), field="integer")
            with open(os.path.join(folder, f"{role}.features.tsv"), "w") as fh:
                fh.write("".join(f"{k}\n" for k in keys))
            with open(os.path.join(folder, f"{role}.cells.tsv"), "w") as fh:
                fh.write("".join(f"c{i}\n" for i in range(m.shape[1])))
        done = subprocess.run([rscript, "--vanilla", R_SCRIPT, folder], capture_output=True, text=True)
        if done.returncode != 0:
            raise SystemExit(f"opening_toolkits: Seurat's run failed:\n{done.stderr[-4000:]}")
        with open(os.path.join(folder, "session.json")) as fh:
            session = json.load(fh)
        with open(os.path.join(folder, "features.tsv"), newline="") as fh:
            named = list(csv.DictReader(fh, delimiter="\t"))
        back = {}
        for r in named:
            back.setdefault(r["seurat"], set()).add(r["input"])
        with open(os.path.join(folder, "markers.tsv"), newline="") as fh:
            table = list(csv.DictReader(fh, delimiter="\t"))
    finally:
        shutil.rmtree(folder, ignore_errors=True)
    renamed = sorted({(r["input"], r["seurat"]) for r in named if r["input"] != r["seurat"]})
    ambiguous = sorted(k for k, v in back.items() if len(v) > 1)
    ranked = [sorted(back.get(r["feature"], {r["feature"]}))[0] for r in table]
    stats = {k: dict(p=float(r["p_val"]), lfc=float(r["avg_log2FC"]), pct1=float(r["pct.1"]), pct2=float(r["pct.2"]))
             for k, r in zip(ranked, table)}
    return ({"seurat.findmarkers": ranked, "seurat.findmarkers.stats": stats},
            dict(session=session, rows=len(table), renamed=[list(x) for x in renamed[:50]],
                 renamed_n=len(renamed), ambiguous=ambiguous))


def run(series: str, rscript: str, store: str | None = None) -> dict:
    with open(CE.rec(f"instance_{series}.json")) as fh:
        record = json.load(fh)
    sides = [OT.sample(record["lists"][role]) for role in IN.ROLES]
    checked = OT.check(series, sides, record)
    with open(OT.out_path(series, store)) as fh:
        tests = json.load(fh)
    import importlib.metadata as md

    out = dict(series=series, half="open", rule=__doc__.split("The rule, fixed before any toolkit was run:")[1].strip(),
               samples={role: dict(sample=s["sample"], rows=len(s["feats"]), barcodes=s["barcodes"], cells=s["cells"],
                                   molecules=s["total"])
                        for role, s in zip(IN.ROLES, sides)}, checked=checked,
               versions={p: md.version(p) for p in ("scanpy", "anndata", "numpy", "scipy", "pandas")}, joins={})
    for by, key in (("name", 1), ("id", 0)):
        lists, ran = scanpy_lists(sides, key)
        s_lists, s_ran = seurat_lists(sides, key, rscript)
        stats_seurat = s_lists.pop("seurat.findmarkers.stats")
        lists.update(s_lists)
        res = {}
        for name, beside in BESIDE.items():
            ranked = lists[name][:OT.TOP]
            if name.startswith("scanpy"):
                scores = dict(zip(lists[name], lists[f"{name}.scores"]))
                stats = {k: dict(score=scores[k]) for k in ranked}
            else:
                stats = {k: stats_seurat[k] for k in ranked}
            got = OT.judged(sides, ranked, by, stats)
            theirs = tests["joins"][by]["tests"][beside]
            their_top = [g["name"] if by == "name" else g["id"] for g in theirs["top"]]
            res[name] = dict(got, beside=beside,
                             beside_count=theirs["one_gene_two_names"] if by == "name" else theirs["renamed"],
                             shared_with_beside=len(set(ranked) & set(their_top)))
        out["joins"][by] = dict(lists=res, scanpy=ran, seurat=s_ran)
    path = out_path(series, store)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".part", "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    os.replace(path + ".part", path)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--rscript", required=True, help="the Rscript of the environment of environments/g_r.yml")
    ap.add_argument("--series", nargs="*", default=None, help="default: the case and the instance the rule chooses")
    ap.add_argument("--store", default=None, help="the folder laid out as the experiments location (after_store.root)")
    a = ap.parse_args(argv)
    for s in a.series or OT.series_default():
        run(s, a.rscript, a.store)
        print(out_path(s, a.store))


if __name__ == "__main__":
    main()
