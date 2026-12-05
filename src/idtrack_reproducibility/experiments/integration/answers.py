"""IDTrack's harmonizer in one call over every dataset: route `idtrack` (the gene ids as deposited, read at the
release they date the dataset to), and the arm that reads the names alone, routes `idtrack_names` (the names as
written, read at the release the names date the dataset to) and `idtrack_names_selfdated` (each dataset dated by the
harmonizer from its own features) (docs/experiments/integration.md, "The routes").

Usage: python -m idtrack_reproducibility.experiments.integration.answers --graph <graph file> --label <version>
           [--features ids|names] [--release ids|names|infer]

Each dataset is written as an `.h5ad` whose features are its rows' gene ids as deposited (`var` index; the symbols in
`var["symbol"]`) and whose `X` is its subsample's counts; `idtrack.harmonize.HarmonizeFeatures` converts all of them
in one call to the target release (`to_release`, `snapshot_release`, `organism`), each read at the release the
dataset is dated to by overlap (`from_release_by_dataset`: the dating of the step `datasets`, made with no graph),
with the graph loaded once (`api`).
Per row, `conversion_report()`'s status and gene are kept; `unify_multiple_anndatas(features="intersect",
merge="sum", keep_unconverted=False)` gives the harmonizer's own feature space of all the datasets, kept as its list
of genes. What of the interface is called: `HarmonizeFeatures(project_name, data_h5ad_dict, project_local_repository,
idtrack_local_repository, to_release, organism, snapshot_release, from_release_by_dataset, api, verbosity)`,
`conversion_report()` (columns `dataset`, `query_id`, `status`, `ensembl_gene`), `unify_multiple_anndatas(...)`;
the adapter of a later version maps these. Runs in the environment `idtrack` (IDTrack on the path).

With `--features names` the `.h5ad`'s features are the names as written, made unique in file order as the route
`name` makes them (the harmonizer refuses repeated names and reads a numbered suffix as a copy), and no id is written.
`--release names` gives each dataset the release its names date it to by overlap with every release's gene names
(`survey.overlap`, the census's dating of symbols: the newest release of the band, as the ids' route reads at the
newest release of the ids' band; the dating of its ids only where no name is a name of any release, said so in
`meta.json`); `--release infer` gives the harmonizer's own default (`from_release_by_dataset="infer"`,
IDTrack 0.2.0): it dates each dataset from its own features (`API.date_list`) and reads them at the range found, or,
where the dataset cannot be dated, as without a release; what it read and its dating's sentence per dataset are kept
in `meta.json` (`harmonizer_dating`, from the merged object's `uns["idtrack"]["datasets"]`).

Writes `<experiments>/integration/derived/answers/<folder>/<accession>.tsv.gz` (row, query, status, gene),
`intersect.tsv` (the merged object's genes) and `meta.json`, the folder `idtrack_<label>`, `idtrack_names_<label>` or
`idtrack_names_selfdated_<label>` (`answers_folder`).
"""
import argparse
import csv
import gzip
import json
import os
import shutil
import time

from idtrack_reproducibility.experiments.integration import deposits as DP
from idtrack_reproducibility.experiments.integration import layout as L
from idtrack_reproducibility.experiments.survey import overlap as OV
from idtrack_reproducibility.target import TARGET


def answers_folder(features, release, label):
    """`idtrack_<label>` (ids at the ids' dating), `idtrack_names_<label>` (names at the names' dating),
    `idtrack_names_selfdated_<label>` (names, each dataset dated by the harmonizer); other combinations by their
    arguments."""
    if (features, release) == ("ids", "ids"):
        return f"idtrack_{label}"
    if (features, release) == ("names", "names"):
        return f"idtrack_names_{label}"
    if (features, release) == ("names", "infer"):
        return f"idtrack_names_selfdated_{label}"
    return f"idtrack_{features}_{release}_{label}"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--graph", required=True, help="IDTrack's graph file of the organism")
    ap.add_argument("--label", required=True, help="IDTrack's version label (names the outputs)")
    ap.add_argument("--features", choices=("ids", "names"), default="ids",
                    help="what each dataset's features are: its gene ids as deposited, or its names as written alone")
    ap.add_argument("--release", choices=("ids", "names", "infer"), default="ids",
                    help="the release given: the dating of the dataset's ids by overlap (step `datasets`), the dating "
                         "of its names by overlap, or `infer`: none given, the harmonizer dates each dataset from its "
                         "own features")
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
    T = TARGET
    out = L.derived("answers", answers_folder(a.features, a.release, a.label))
    if os.path.exists(os.path.join(out, "meta.json")) and not a.force:
        print("present:", out)
        return
    work = os.path.join(out, "_work")
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(os.path.join(work, "h5ad"))
    with open(L.derived("datasets", "datasets.tsv")) as fh:
        metas = list(csv.DictReader(fh, delimiter="\t"))
    paths, rel, dating = {}, {}, {}
    tables = OV.tables(design["frame"]["organism"]) if a.release == "names" else None
    for m in metas:
        acc = m["series"]
        with open(L.derived("datasets", acc, "features.tsv")) as fh:
            f = list(csv.DictReader(fh, delimiter="\t"))
        x = sp.load_npz(L.derived("datasets", acc, "counts.npz"))
        if a.features == "ids":
            var = pd.DataFrame({"symbol": [r["symbol"] for r in f]}, index=[r["gene_id"] for r in f])
        else:  # the names as written, made unique as the route `name` makes them; no id column
            var = pd.DataFrame(index=DP.make_unique([r["symbol"] or r["gene_id"] for r in f]))
        if a.release == "names":
            rels, _, names_m, _, _ = tables
            d = OV.date([r["symbol"] for r in f if r["symbol"]], names_m, len(rels))
            if d:
                dating[acc] = dict(by="names", release=rels[max(d["band"])], band_lo=rels[min(d["band"])],
                                   band_hi=rels[max(d["band"])], found=int(d["counts"][max(d["band"])]), n=d["n"])
            else:  # no name of the list is a name of any release: the dating of its ids, said so in the meta
                dating[acc] = dict(by="ids", release=int(m["release"]))
        obs = pd.DataFrame(index=[f"{acc}_{i}" for i in range(x.shape[0])])
        p = os.path.join(work, "h5ad", f"{acc}.h5ad")
        ad.AnnData(X=x, obs=obs, var=var).write_h5ad(p)
        paths[acc] = p
        if a.release != "infer":
            rel[acc] = dating[acc]["release"] if a.release == "names" else int(m["release"])
    t0 = time.time()
    api = API.load(a.graph)
    t_load = time.time() - t0
    t0 = time.time()
    hf = HarmonizeFeatures(project_name="integration", data_h5ad_dict=paths,
                           project_local_repository=os.path.join(work, "cache"),
                           idtrack_local_repository=os.path.dirname(os.path.abspath(a.graph)), to_release=T,
                           organism=design["frame"]["organism"], snapshot_release=T,
                           from_release_by_dataset="infer" if a.release == "infer" else rel,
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
    if a.release == "infer":  # what the harmonizer read each dataset at, and its dating's sentence
        given = merged.uns["idtrack"]["datasets"]
        dating = {acc: dict(by="harmonizer", read_at=given[acc].get("read_at"), dating=given[acc].get("dating"))
                  for acc in paths}
    with open(os.path.join(out, "intersect.tsv"), "w") as fh:
        fh.write("gene\n" + "\n".join(genes) + "\n")
    meta = dict(label=a.label, idtrack=getattr(idtrack, "__version__", None) or "not recorded by the package", graph=os.path.basename(a.graph),
                features=a.features, release=a.release, from_release=rel or a.release, dating=dating, target=T, seconds_load=round(t_load, 1), seconds_convert=round(t_conv, 1),
                intersect=len(genes), cells=int(merged.n_obs))
    with open(os.path.join(out, "meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    shutil.rmtree(work, ignore_errors=True)
    print(json.dumps(meta))


if __name__ == "__main__":
    main()
