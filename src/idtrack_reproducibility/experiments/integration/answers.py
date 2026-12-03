"""Route (e): IDTrack's harmonizer in one call over every dataset (docs/experiments/integration.md, "The routes").

Usage: python -m idtrack_reproducibility.experiments.integration.answers --graph <graph file> --label <version>

Each dataset is written as an `.h5ad` whose features are its rows' gene ids as deposited (`var` index; the symbols in
`var["symbol"]`) and whose `X` is its subsample's counts; `idtrack.harmonize.HarmonizeFeatures` converts all of them
in one call to the target release (`to_release`, `snapshot_release`, `organism`), each read at the release the
dataset is dated to by overlap (`from_release_by_dataset`: the released harmonizer does not date a dataset by
itself, so it is given the dating of the step `datasets`, made with no graph), with the graph loaded once (`api`).
Per row, `conversion_report()`'s status and gene are kept; `unify_multiple_anndatas(features="intersect",
merge="sum", keep_unconverted=False)` gives the harmonizer's own feature space of all the datasets, kept as its list
of genes. What of the interface is called: `HarmonizeFeatures(project_name, data_h5ad_dict, project_local_repository,
idtrack_local_repository, to_release, organism, snapshot_release, from_release_by_dataset, api, verbosity)`,
`conversion_report()` (columns `dataset`, `query_id`, `status`, `ensembl_gene`), `unify_multiple_anndatas(...)`;
the adapter of a later version maps these. Runs in the environment `idtrack` (IDTrack on the path).

Writes `<experiments>/integration/derived/answers/idtrack_<label>/<accession>.tsv.gz` (row, query, status, gene),
`intersect.tsv` (the merged object's genes) and `meta.json`.
"""
import argparse
import csv
import gzip
import json
import os
import shutil
import time

from idtrack_reproducibility.experiments.integration import layout as L


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--graph", required=True, help="IDTrack's graph file of the organism")
    ap.add_argument("--label", required=True, help="IDTrack's version label (names the outputs)")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args(argv)
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    import idtrack
    from idtrack import API
    from idtrack.harmonize import HarmonizeFeatures

    design = L.design()
    T = design["features"]["target"]
    out = L.derived("answers", f"idtrack_{a.label}")
    if os.path.exists(os.path.join(out, "meta.json")) and not a.force:
        print("present:", out)
        return
    work = L.derived("answers", f"idtrack_{a.label}", "_work")
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(os.path.join(work, "h5ad"))
    with open(L.derived("datasets", "datasets.tsv")) as fh:
        metas = list(csv.DictReader(fh, delimiter="\t"))
    paths, rel = {}, {}
    for m in metas:
        acc = m["series"]
        with open(L.derived("datasets", acc, "features.tsv")) as fh:
            f = list(csv.DictReader(fh, delimiter="\t"))
        x = sp.load_npz(L.derived("datasets", acc, "counts.npz"))
        var = pd.DataFrame({"symbol": [r["symbol"] for r in f]}, index=[r["gene_id"] for r in f])
        obs = pd.DataFrame(index=[f"{acc}_{i}" for i in range(x.shape[0])])
        p = os.path.join(work, "h5ad", f"{acc}.h5ad")
        ad.AnnData(X=x, obs=obs, var=var).write_h5ad(p)
        paths[acc], rel[acc] = p, int(m["release"])
    t0 = time.time()
    api = API.load(a.graph)
    t_load = time.time() - t0
    t0 = time.time()
    hf = HarmonizeFeatures(project_name="integration", data_h5ad_dict=paths,
                           project_local_repository=os.path.join(work, "cache"),
                           idtrack_local_repository=os.path.dirname(os.path.abspath(a.graph)), to_release=T,
                           organism=design["frame"]["organism"], snapshot_release=T, from_release_by_dataset=rel,
                           api=api, verbosity=0)
    rep = hf.conversion_report()
    t_conv = time.time() - t0
    merged = hf.unify_multiple_anndatas(features="intersect", merge="sum", keep_unconverted=False)
    genes = [str(g).split(".")[0] for g in merged.var_names]
    for acc in paths:
        r = rep[rep["dataset"] == acc].reset_index(drop=True)
        with gzip.open(os.path.join(out, f"{acc}.tsv.gz") + ".tmp", "wt") as fh:
            fh.write("row\tquery\tstatus\tgene\n")
            for i, row in r.iterrows():
                g = row["ensembl_gene"]
                g = "" if g is None or (isinstance(g, float) and np.isnan(g)) else str(g).split(".")[0]
                fh.write(f"{i}\t{row['query_id']}\t{row['status']}\t{g}\n")
        os.replace(os.path.join(out, f"{acc}.tsv.gz") + ".tmp", os.path.join(out, f"{acc}.tsv.gz"))
    with open(os.path.join(out, "intersect.tsv"), "w") as fh:
        fh.write("gene\n" + "\n".join(genes) + "\n")
    meta = dict(label=a.label, idtrack=getattr(idtrack, "__version__", None) or "not recorded by the package", graph=os.path.basename(a.graph),
                from_release=rel, target=T, seconds_load=round(t_load, 1), seconds_convert=round(t_conv, 1),
                intersect=len(genes), cells=int(merged.n_obs))
    with open(os.path.join(out, "meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    shutil.rmtree(work, ignore_errors=True)
    print(json.dumps(meta))


if __name__ == "__main__":
    main()
