"""The readings of the scheme rules: each reported string of the association catalogue that reads as exactly one
identifier its form embeds, by the schemes the graph measures (`schemes.py`), and the genes of the target that this
identifier names by the keys statement's own rule (`statements.Statements.genes_of_key`).

    python -m idtrack_reproducibility.experiments.contests.scheme_readings --organism homo_sapiens --graph <graph>
        --label <label> --units <the association catalogue's units.tsv.gz> --idtrack-path <tree>

Only the units the association experiment does not hold out are read (its fold by paper is open and its part is the
catalogue through 2020): the readings of the others are never computed. The string is read at the paper's release
(`release_at_date`, at least the graph's first release). Nothing is judged here; the step `contests` judges the
readings by the paper's own lead variants. Writes `<label>/schemes/<organism>.tsv`: per unit its paper, string, release
read, relation of the assemblies, the reading (database, accession, the scheme's database and the identifiers it rests
on), and the genes named (`;`-joined, empty where the graph holds no record of that identifier). A suffix is read only
off an accession the graph holds (`schemes.readings`).
"""
import argparse
import csv
import gzip
import os
import sys

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.contests import schemes as SC
from idtrack_reproducibility.experiments.contests import statements as S

COLUMNS = ("pmid", "string", "kind", "read", "target", "relation", "database", "accession", "scheme", "rows", "genes")


def out_path(label, organism):
    return os.path.join(CFG.get().experiments, "contests", label, "schemes", f"{organism}.tsv")


def run(organism, graph_file, label, units):
    from idtrack.graph.graph import TheGraph
    from idtrack.graph.types import RecordKey

    graph = TheGraph.load(graph_file)
    b = graph.snapshot_release
    st = S.Statements(graph)
    record = graph.record
    schemes = record.identifier_schemes if record is not None else {}
    first = min(graph.releases)

    def known(database, accession):
        return bool(graph.key_releases(RecordKey(database, accession)))

    rows = []
    with gzip.open(units, "rt", newline="") as f:
        for u in csv.DictReader(f, delimiter="\t"):
            if u["held_out"] != "0":
                continue
            found = SC.scheme_class(u["string"], schemes, known)
            if not found:
                continue
            database, accession, scheme, n = found
            a = max(int(u["release_at_date"]), first)
            genes = sorted(st.genes_of_key(RecordKey(database, accession), a, b))
            rows.append(dict(pmid=u["pmid"], string=u["string"], kind=u["kind"], read=a, target=b,
                             relation=st.relation(a, b), database=database, accession=accession, scheme=scheme,
                             rows=n, genes=";".join(genes)))
    path = out_path(label, organism)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".part", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)
    print(f"{organism}: {len(rows)} units read by a scheme; {sum(1 for r in rows if r['genes'])} name a gene")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--graph", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--units", required=True)
    ap.add_argument("--idtrack-path", default="", help="a tree of IDTrack put first on the import path")
    a = ap.parse_args(argv)
    if a.idtrack_path:
        sys.path.insert(0, a.idtrack_path)
    run(a.organism, a.graph, a.label, a.units)


if __name__ == "__main__":
    main()
