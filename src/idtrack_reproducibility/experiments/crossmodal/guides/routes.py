"""The routes of the task `guides` without IDTrack, and its questions to IDTrack (`arrays.labels.routes_and_queries`).

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.guides.routes

Writes `routes/guides.tsv.gz` and `queries/guides.tsv.gz`.
"""
from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.arrays import labels as L

TASK = "guides"
target_genes = L.target_genes


def main():
    units = C.read_tsv(C.tables(TASK, "units.tsv.gz"))
    sources = {o: L.Sources(o) for o in sorted(set(units["organism"]))}
    routes, queries = L.routes_and_queries(TASK, units, sources, "guide_sequence")
    C.write_tsv(routes, C.routes_file(TASK), C.ROUTE_COLUMNS)
    C.write_tsv(queries, C.queries_file(TASK), C.QUERY_COLUMNS)
    print(len(routes), "route answers", len(queries), "questions")


if __name__ == "__main__":
    main()
