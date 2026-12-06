"""The routes of the task `arrays` without IDTrack, and its questions to IDTrack (`labels.routes_and_queries`).

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.arrays.routes

Writes `routes/arrays.tsv.gz` and `queries/arrays.tsv.gz`. The route that reads the row's own key
(`ensembl_probeset`: Ensembl's mapping of the platform's probe sets at the target release, `probesets`) is added for
the platforms Ensembl maps; a platform it does not map has no rows of that route.
"""
import os

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.arrays import labels as L

TASK = "arrays"
target_genes = L.target_genes


def main():
    units = C.read_tsv(C.tables(TASK, "units.tsv.gz"))
    sources = {o: L.Sources(o) for o in sorted(set(units["organism"]))}
    routes, queries = L.routes_and_queries(TASK, units, sources, "probe_sequence")
    own = C.tables(TASK, "ensembl_probesets.tsv.gz")
    plat = C.read_tsv(C.tables(TASK, "ensembl_probesets_platforms.tsv"))
    if os.path.exists(own):
        m = C.read_tsv(own)
        mapped = dict(zip(zip(m["platform"], m["probe_set"]), m["genes"]))
        for table, u in units.groupby("table"):
            if not plat.loc[plat["platform"] == table, "attribute"].str.len().gt(0).any():
                continue
            routes = pd.concat([routes, C.route_rows(TASK, table, u["row"], "ensembl_probeset",
                                                     [C.split(mapped.get((table, r), "")) for r in u["row"]])],
                               ignore_index=True)
    C.write_tsv(routes, C.routes_file(TASK), C.ROUTE_COLUMNS)
    C.write_tsv(queries, C.queries_file(TASK), C.QUERY_COLUMNS)
    print(len(routes), "route answers", len(queries), "questions")


if __name__ == "__main__":
    main()
