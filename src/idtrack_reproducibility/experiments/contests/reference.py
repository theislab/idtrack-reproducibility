"""Step `reference`: the four statements for every unit of one organism, from the graph's look-ups of a tree of IDTrack
(docs/experiments/contests.md, "The units"); no truth and no answer of IDTrack is read.

    python -m idtrack_reproducibility.experiments.contests.reference --organism <o> --graph <graph file> --label <label>
        --molecules <recount truth folder> --expression <expression truth table> [--idtrack-path <checkout>] [--force]

Writes under `<experiments>/contests/<label>/reference/`:

- `<organism>.tsv.gz`: one row per unit: every gene id the snapshot release does not list, read at its last release
  (`retired`); every gene id listed at a release from which a stored truth reads to a target (`listed`: the recount's
  pairs to the snapshot, the expression compendium's two releases); the statements, the record's forks, the first
  holder of the content, the nearest class of place of the genes named where the record names several or record and
  content differ;
- `<organism>_listed.tsv`: for every release before the snapshot, the ids it lists read to the snapshot: the sizes of
  the contests of record against content and the living, unchanged ids a lower statement would mark contested;
- `<organism>_forks.tsv`: the sizes of the forks of Ensembl's events at the level of the gene and of the transcript and
  the translation, by relation of the assemblies of their step;
- `<organism>_census.json`: the graph layer's own census of where each statement can speak, for comparison, with the
  IDTrack imported (`idtrack`: the label, version and commit, `idtrack_import.py`).

The pairs of releases are read from the names of the stored truths' folders and from the expression experiment's
sources, never from their verdicts.
"""
import argparse
import csv
import gzip
import json
import os
import resource
import time
from collections import Counter

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.contests import statements as S
from idtrack_reproducibility.experiments.contests import pairs as TR
from idtrack_reproducibility.idtrack_import import import_idtrack

COLUMNS = ["set", "gene_id", "read", "target", "relation", "versions", "own_listed", "record", "record_forked", "top",
           "content", "votes", "transcripts", "how", "candidates", "place", "place_compared", "keys", "keys_by", "nearest",
           "first_holder", "first_release", "first_reach"]


def out_dir(label):
    return os.path.join(CFG.get().experiments, "contests", label, "reference")


def _join(xs):
    return ";".join(xs)


def last_versions(graph, stable_id, versions):
    """The versions held at the id's last release, and that release (None where it was never active)."""
    lived = {}
    for v in versions:
        rs = graph.active_releases(v)
        if rs:
            lived[v] = max(rs)
    if not lived:
        return [], None
    last = max(lived.values())
    return sorted(v for v, r in lived.items() if r == last), last


def unit_row(st, kind, gene_id, versions, a, b, first=False):
    """The statements of one unit as a row (COLUMNS)."""
    R = st.record(versions, a, b)
    C = st.content(versions, a, b)
    P = st.place(versions, a, b)
    KB = st.keys_by_database(versions, a, b)
    K = sorted(KB)
    rec, con = R.ids(), C.ids()
    top = S.top_score(R)
    nearest = {}
    if len(rec) > 1 or (rec and con and rec != con) or (not rec and con):
        nearest = st.nearest(versions, a, b, sorted(set(rec) | set(con) | set(C.candidates)))
    fh = st.first_holder(versions, a, b) if first and C.votes else None
    return dict(set=kind, gene_id=gene_id, read=a, target=b, relation=st.relation(a, b), versions=_join(versions),
                own_listed=int(bool(st.listed(gene_id, b))), record=_join(rec), record_forked=int(R.forked),
                top=f"{top[0]}:{top[1] or ''}", content=_join(con),
                votes=_join(f"{g}:{n}" for g, n in sorted(C.votes.items())), transcripts=C.transcripts,
                how=_join(f"{k}:{n}" for k, n in sorted(C.how.items())), candidates=_join(sorted(C.candidates)),
                place=_join(P.genes), place_compared=int(P.compared), keys=_join(K),
                keys_by=_join(f"{g}:{'|'.join(sorted(d))}" for g, d in sorted(KB.items())),
                nearest=_join(f"{g}:{k or ''}" for g, k in sorted(nearest.items())),
                first_holder=fh[0] if fh else "", first_release=fh[1] if fh else "", first_reach=_join(fh[2]) if fh else "")


def stable_ids(graph):
    """{gene stable id: its versions} from the graph's base gene nodes."""
    out = {}
    for n in graph.nodes:
        if graph.node_type(n) == "base_ensembl_gene":
            out[n] = sorted(w for w, _ in graph.xref_edges(n))
    return dict(sorted(out.items()))


LISTED_COUNTS = ("listed", "listed_at_target", "content_against_record_listed", "content_against_record_retired",
                 "unchanged", "unchanged_contested", "unchanged_contested_by_content", "unchanged_contested_by_place",
                 "unchanged_contested_by_keys")


def listed_counts(st, genes, a, b):
    """The sizes, over the ids listed at a read to b, of the record-against-content contests and of the living,
    unchanged ids a lower statement would mark contested."""
    c = Counter()
    rel = st.relation(a, b)
    for sid in genes:
        vs = list(st.listed(sid, a))
        if not vs:
            continue
        c["listed"] += 1
        R, C, P = st.record(vs, a, b), st.content(vs, a, b), st.place(vs, a, b)
        K = st.keys(vs, a, b)
        rec, con = R.ids(), C.ids()
        at_b = st.listed(sid, b)
        if at_b:
            c["listed_at_target"] += 1
        if rel == "same" and len(rec) == 1 and len(con) == 1 and con != rec:
            c["content_against_record_" + ("listed" if at_b else "retired")] += 1
        if set(at_b) & set(vs) and rec == [sid]:
            c["unchanged"] += 1
            against = {k: bool(names) and sid not in names for k, names in
                       (("content", con), ("place", P.genes), ("keys", K))}
            for k, v in against.items():
                if v:
                    c[f"unchanged_contested_by_{k}"] += 1
            if any(against.values()):
                c["unchanged_contested"] += 1
    return rel, c


def forks(graph, st):
    """Fork sizes {(level, relation, size): forks} of the gene events and of the part events (a fork: the events of one
    old stable id at one release step)."""
    seen, out = set(), Counter()
    for node in graph.nodes:
        kind = graph.node_type(node)
        if kind == "ensembl_gene":
            level, events = "gene", graph.gene_events(node)
        elif kind in ("ensembl_transcript", "ensembl_translation"):
            level, events = kind.split("_", 1)[1], graph.part_events(node)
        else:
            continue
        for e in events:
            if (level, e.fork) in seen:
                continue
            seen.add((level, e.fork))
            out[(level, st.relation(e.old_release, e.new_release), e.fork_size)] += 1
    return out


def run(organism, graph_file, label, molecules, expression, force=False, imported=None):
    from idtrack.graph import census as census_module
    from idtrack.graph.graph import TheGraph

    from idtrack_reproducibility.experiments.expression_twice import sources as EXS

    out = out_dir(label)
    os.makedirs(out, exist_ok=True)
    main = os.path.join(out, f"{organism}.tsv.gz")
    if os.path.exists(main) and not force:
        print(f"{main} exists (--force to write it again)")
        return
    t0 = time.time()
    graph = TheGraph.load(graph_file)
    b = graph.snapshot_release
    st = S.Statements(graph)
    versions_of = stable_ids(graph)
    print(f"{organism}: {len(versions_of)} gene ids, loaded in {time.time() - t0:.0f} s", flush=True)

    mine = TR.belongs_to(set(versions_of))
    pairs = sorted({(a, b) for a in TR.molecule_reads(molecules, b, mine) if a in graph.releases})
    old, new = EXS.RELEASES[EXS.OLD]["ensembl"], EXS.RELEASES[EXS.NEW]["ensembl"]
    if TR.expression_ids(expression, mine) and old in graph.releases and new in graph.releases:
        pairs.append((old, new))
    tmp = main + ".part"
    n = Counter()
    with gzip.open(tmp, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for sid, vs in versions_of.items():
            if st.listed(sid, b):
                continue
            last, L = last_versions(graph, sid, vs)
            if L is None:
                n["never_active"] += 1
                continue
            w.writerow(unit_row(st, "retired", sid, last, L, b, first=True))
            n["retired"] += 1
        print(f"retired {n['retired']} in {time.time() - t0:.0f} s", flush=True)
        for a, target in pairs:
            for sid in versions_of:
                vs = list(st.listed(sid, a))
                if vs:
                    w.writerow(unit_row(st, "listed", sid, vs, a, target))
                    n[f"listed_{a}_{target}"] += 1
            print(f"listed {a} to {target}: {n[f'listed_{a}_{target}']} in {time.time() - t0:.0f} s", flush=True)

    rows = []
    for a in graph.releases:
        if a >= b:
            continue
        rel, c = listed_counts(st, versions_of, a, b)
        rows.append(dict(organism=organism, read=a, target=b, relation=rel, **c))
    keys = list(LISTED_COUNTS)
    with open(os.path.join(out, f"{organism}_listed.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["organism", "read", "target", "relation"] + keys, delimiter="\t",
                           lineterminator="\n", restval=0)
        w.writeheader()
        w.writerows(rows)
    print(f"listed counts over {len(rows)} releases in {time.time() - t0:.0f} s", flush=True)

    fk = forks(graph, st)
    with open(os.path.join(out, f"{organism}_forks.tsv"), "w") as f:
        f.write("organism\tlevel\trelation\tsize\tforks\n")
        for (level, rel, size), k in sorted(fk.items()):
            f.write(f"{organism}\t{level}\t{rel}\t{size}\t{k}\n")
    found = census_module.census(graph)
    with open(os.path.join(out, f"{organism}_census.json"), "w") as f:
        json.dump(dict(organism=organism, idtrack=imported, census=found, units=dict(n),
                       seconds=round(time.time() - t0),
                       peak_gb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2)), f, indent=1)
    os.replace(tmp, main)
    print(f"done in {time.time() - t0:.0f} s", flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--graph", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--molecules", required=True, help="the recount experiment's truth folder")
    ap.add_argument("--expression", required=True, help="the expression experiment's truth table")
    ap.add_argument("--idtrack-path", default="", help="a checkout of IDTrack to read first (empty: the installed "
                    "one); it must be at the installed IDTrack's commit")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args(argv)
    _, imported = import_idtrack(a.idtrack_path, a.label)
    run(a.organism, a.graph, a.label, a.molecules, a.expression, a.force, imported)


if __name__ == "__main__":
    main()
