"""The census: every identifier of the databases studied that a released graph holds, with the releases that attach it.

For each external identifier of the graph (synonyms apart) and each family of `common.FAMILIES` it was attached
under: the releases at which the family attached it (on the assembly that serves each release), the last of them, the
Ensembl genes it was attached to at that last release (through the translation or transcript it was attached to, the
graph's own links), whether the family attaches it at the last release, and whether any database does. A **unit** of
the experiment is an identifier attached at some release and at the last release under no database
(``at_last_any`` false) and on no other assembly at that release either (``at_last_other_assembly`` false: an
identifier the last release attaches on an older assembly only, as GRCh37's annotation of release 115 does, is in a
table of that release and is counted apart); the others are kept for the negative controls and for the count of what the last release holds.

    python -m idtrack_reproducibility.experiments.connected.census <organism> <graph.npz>

Writes ``derived/census/<organism>.tsv.gz``. Reads only the graph (IDTrack must be importable).
"""
import os
import sys
import time

import pandas as pd

from idtrack_reproducibility.experiments.connected import common as C


def gene_of(graph, node, cache):
    """The Ensembl gene base ids an Ensembl gene, transcript or translation node belongs to (the graph's links)."""
    found = cache.get(node)
    if found is not None:
        return found
    kind = graph.node_type(node)
    if kind == "ensembl_gene":
        out = {C.base_id(node)}
    elif kind == "ensembl_transcript":
        out = {C.base_id(s) for s in graph.successors(node) if graph.node_type(s) == "ensembl_gene"}
    elif kind == "ensembl_translation":
        out = set()
        for t in graph.successors(node):
            if graph.node_type(t) == "ensembl_transcript":
                out |= gene_of(graph, t, cache)
    else:
        out = set()
    cache[node] = frozenset(out)
    return cache[node]


def census(api, organism):
    graph = api.graph
    last = api.releases()[-1]
    serving = graph.serving_assembly
    rows = []
    cache = {}
    for node in graph.nodes:
        try:
            if graph.node_type(node) != "external" or node.startswith("synonym_id::"):
                continue
        except Exception:  # noqa: BLE001 - a node the graph cannot type is not an identifier
            continue
        trios = [(db, int(asm), int(rel)) for db, asm, rel in graph.trios(node)]
        served = [(db, rel) for db, asm, rel in trios if serving.get(rel) == asm]
        at_last_any = any(rel == last for _db, rel in served)
        at_last_other_assembly = not at_last_any and any(rel == last for _db, _asm, rel in trios)
        dbs_at_last = sorted({db for db, rel in served if rel == last})
        by_family = {}
        for db, rel in served:
            fam = C.DATABASE_FAMILY.get(db)
            if fam is not None:
                by_family.setdefault(fam, set()).add((db, rel))
        if not by_family:
            continue
        edges = graph.xref_edges(node)
        for fam, pairs in by_family.items():
            rels = sorted({rel for _db, rel in pairs})
            last_rel = rels[-1]
            last_dbs = sorted({db for db, rel in pairs if rel == last_rel})
            genes, entities = set(), set()
            for other, conn in edges:
                for db, asm, releases in conn.items:
                    if db in last_dbs and serving.get(last_rel) == int(asm) and last_rel in releases:
                        entities.add(other)
                        genes |= gene_of(graph, other, cache)
            rows.append(dict(
                organism=organism, family=fam, identifier=node, first_release=rels[0], last_release=last_rel,
                n_releases=len(rels), last_databases=C.join_set(last_dbs), last_entities=C.join_set(entities),
                last_genes=C.join_set(genes), cluster=sorted(genes)[0] if genes else "", at_last_family=last_rel == last,
                at_last_any=at_last_any, at_last_other_assembly=at_last_other_assembly,
                databases_at_last=";".join(dbs_at_last),
            ))
    return pd.DataFrame(rows)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    organism, graph_path = argv[0], argv[1]
    from idtrack import API

    t0 = time.time()
    api = API.load(graph_path)
    df = census(api, organism)
    out = os.path.join(C.derived_dir("census"), f"{organism}.tsv.gz")
    C.write_tsv(df, out)
    units = df[~df.at_last_any & ~df.at_last_other_assembly]
    print(organism, "identifiers", len(df), "units", len(units), round(time.time() - t0), "s")
    print(units.groupby("family").size().to_string())
    print("attached at the last release on another assembly only:")
    print(df[df.at_last_other_assembly].groupby("family").size().to_string())
    return out


if __name__ == "__main__":
    main()
