"""The Census builds' gene tables, read from the store (docs/experiments/portal.md, "What the ids held"). Runs in the
environment `environments/exp_portal.yml` (TileDB-SOMA); reads only the store, never the network.

    python -m idtrack_reproducibility.experiments.portal.census

For each long-term build of `fetch.CENSUS_BUILDS` and each organism, opens the stored arrays as TileDB-SOMA objects:
`ms/RNA/var` (per gene: `feature_id`, `feature_name`, `nnz` "the number of non-zero values present in the X['raw']
counts", `n_measured_obs` "the number of observations present in the source H5AD"), `ms/RNA/feature_dataset_presence_matrix`
(which dataset measured which gene) and `census_info/datasets`. Writes to `<derived>`:

    census_genes_<build>_<organism>.tsv     every gene of var: feature_id, feature_name, nnz, n_measured_obs,
                                            n_datasets (datasets whose presence matrix holds it)
    census_presence_<build>_<organism>.tsv.gz  feature_id, dataset_id for every present pair
    census_datasets_<build>.tsv             the build's datasets table (every column but the citation's text)
"""
import gzip
import os

from idtrack_reproducibility.experiments.portal import fetch as F
from idtrack_reproducibility.experiments.portal import store as P


def local(build, part):
    return os.path.join(P.raw_root(), "census", build, "soma", part.rstrip("/"))


def read_build(build, organisms=F.ORGANISM_FILES):
    import tiledbsoma as soma
    out = {}
    with soma.DataFrame.open(local(build, "census_info/datasets/")) as d:
        ds = d.read().concat().to_pandas()
    out["datasets"] = ds
    for o in organisms:
        with soma.DataFrame.open(local(build, f"census_data/{o}/ms/RNA/var/")) as v:
            var = v.read().concat().to_pandas()
        with soma.SparseNDArray.open(local(build, f"census_data/{o}/ms/RNA/feature_dataset_presence_matrix/")) as m:
            pm = m.read().tables().concat().to_pandas()
        pm = pm[pm["soma_data"].astype(bool)]
        n = pm.groupby("soma_dim_1").size()
        var["n_datasets"] = var["soma_joinid"].map(n).fillna(0).astype(int)
        jid = dict(zip(var["soma_joinid"], var["feature_id"]))
        did = dict(zip(ds["soma_joinid"], ds["dataset_id"]))
        pairs = [(jid[g], did[d]) for d, g in zip(pm["soma_dim_0"], pm["soma_dim_1"])]
        out[o] = (var, pairs)
    return out


def main():
    root = P.derived_root()
    os.makedirs(root, exist_ok=True)
    for build in F.CENSUS_BUILDS:
        got = read_build(build)
        ds = got.pop("datasets")
        ds.drop(columns=[c for c in ds.columns if c == "citation"]).to_csv(
            os.path.join(root, f"census_datasets_{build}.tsv"), sep="\t", index=False)
        for o, (var, pairs) in got.items():
            cols = [c for c in ("feature_id", "feature_name", "feature_type", "feature_length", "nnz",
                                "n_measured_obs", "n_datasets") if c in var.columns]
            var[cols].to_csv(os.path.join(root, f"census_genes_{build}_{o}.tsv"), sep="\t", index=False)
            with gzip.open(os.path.join(root, f"census_presence_{build}_{o}.tsv.gz"), "wt") as fh:
                fh.write("feature_id\tdataset_id\n")
                for g, d in pairs:
                    fh.write(f"{g}\t{d}\n")
            print(build, o, len(var), "genes", len(pairs), "present pairs", len(ds), "datasets", flush=True)


if __name__ == "__main__":
    main()
