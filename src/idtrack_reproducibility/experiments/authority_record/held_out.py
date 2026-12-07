"""Truth (c) for an organism held out of development: the Ensembl gene ids that carried the committee's record, read as
for human and mouse by reading `a` (Ensembl's attachment): the committee identifier of the gene's display
cross-reference at the last release that had one, up to the id's last release, followed to the committee's gene today
in the committee's own current file.

    python -m idtrack_reproducibility.experiments.authority_record.held_out --organism <o> --graph <graph file>
        --committee <database name> --snapshot <release> [--tables <repository>]

`--tables` is a local repository of IDTrack that holds Ensembl's core tables of every release as IDTrack stores them
(`idtrack_tables/<organism>_assembly-*/ens<R>_mysql_<table>__cols=<columns>.h5`; the format is read here, without
IDTrack): the spine passes `[experiments] tables_source`. Without it, the folder of the graph's real path is read (a
graph built there has its tables beside it); a released graph comes without them. Only releases up to the snapshot are
opened. The tables must hold the snapshot's release and every release from the first they hold to the snapshot, each
with the five tables read (a release that lacks one of them before the first that holds all five is not read): a release
missing in between would misplace an id's last release, and without the snapshot every id would read as retired;
otherwise the step stops and says what it looked for and where. The committee's files are the experiment's store
(`raw/zfin/`, step `fetch zfin`): its gene records paired with Ensembl's genes, one to one, and its former identifiers
with the current ones they were merged into (a former identifier with no current one was deleted). Writes
`tables/ensembl_ids_<organism>.tsv.gz` with the columns of truth (c) that a reading `a` fills (`d_*` empty: the
committee keeps no dated files here):

- `gene_id`, `last_release`, `retired` (the snapshot does not list it), `reference_at_last` (its sequence region at its
  last release is no haplotype or patch of Ensembl's assembly exceptions), `committee`, `fold` (the half of `a_id`);
- `a_id`, `a_first`, `a_last` (the releases of the display), `a_current` (followed through the committee's merges),
  `a_status` (`approved`; `merged`; `withdrawn`: deleted; `absent`: not in the current file), `a_gene` (the
  committee's Ensembl gene today; empty where the committee keeps no one-to-one pair), `a_gene_alive` (the snapshot
  lists it), `a_coexist` (it was listed at the id's last release), `a_coexist_named` (Ensembl displayed the same
  committee identifier on it then).
"""
import argparse
import csv
import glob
import gzip
import json
import os
import re
from collections import defaultdict

import h5py
import numpy as np

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.authority_record import store as S

COLUMNS = ["gene_id", "fold", "first_release", "last_release", "region_at_last", "reference_at_last", "retired",
           "committee", "d_id", "d_status", "d_gene", "d_gene_alive", "d_coexist", "d_coexist_named", "a_id", "a_first",
           "a_last", "a_current", "a_status", "a_gene", "a_gene_alive", "a_coexist", "a_coexist_named"]
EXCLUDED = ("HAP", "PATCH")  # assembly exceptions whose sequence regions are not the reference
GENES = ("gene", "gene_id+stable_id+version")
GENE_PLACES = ("gene", "biotype+display_xref_id+gene_id+seq_region_end+seq_region_id+seq_region_start+seq_region_strand")
XREF = ("xref", "dbprimary_acc+display_label+external_db_id+version+xref_id")
DATABASES = ("external_db", "db_display_name+db_name+external_db_id")
REGIONS = ("seq_region", "coord_system_id+name+seq_region_id")


def read_stored_table(path):
    """{column: array} of a table in IDTrack's stored format (attributes `columns` and `tags`; a text column as codes
    into a blob of strings)."""
    out = {}
    with h5py.File(path, "r", locking=False) as f:
        columns, tags = json.loads(f.attrs["columns"]), json.loads(f.attrs["tags"])
        for i, (col, tag) in enumerate(zip(columns, tags)):
            name = f"c{i}"
            if tag in ("text", "string", "category"):
                blob = f[f"{name}.blob"][()].tobytes()
                offs = f[f"{name}.offsets"][()]
                strings = np.array([blob[offs[k]:offs[k + 1]].decode() for k in range(len(offs) - 1)] + [""],
                                   dtype=object)
                out[col] = strings[f[f"{name}.codes"][()]]
            else:
                out[col] = f[name][()]
    return out


def release_files(folder, organism, snapshot):
    """{release: {table: path}} of every stored release up to the snapshot."""
    out = defaultdict(dict)
    for path in glob.glob(os.path.join(folder, f"{organism}_assembly-*", "ens*_mysql_*.h5")):
        m = re.match(r"ens(\d+)_mysql_(\w+?)__cols=(.*)\.h5$", os.path.basename(path))
        if not m or int(m.group(1)) > snapshot:
            continue
        out[int(m.group(1))][(m.group(2), m.group(3))] = path
    need = {GENES, GENE_PLACES, XREF, DATABASES, REGIONS}
    return {r: f for r, f in sorted(out.items()) if need <= set(f)}  # a release without Ensembl's tables is not read


def release_view(files, committee):
    """{stable id: (display committee accession or '', sequence region, reference or not)} of one release."""
    ids = read_stored_table(files[GENES])
    stable = dict(zip(ids["gene_id"].tolist(), ids["stable_id"].tolist()))
    genes = read_stored_table(files[GENE_PLACES])
    xref = read_stored_table(files[XREF])
    dbs = read_stored_table(files[DATABASES])
    wanted = {int(i) for i, n in zip(dbs["external_db_id"], dbs["db_name"]) if n == committee}
    acc = {int(x): a for x, a, d in zip(xref["xref_id"], xref["dbprimary_acc"], xref["external_db_id"])
           if int(d) in wanted}
    regions = read_stored_table(files[REGIONS])
    name = dict(zip(regions["seq_region_id"].tolist(), regions["name"].tolist()))
    excluded = set()
    key = [k for k in files if k[0] == "assembly_exception"]
    if key:
        exc = read_stored_table(files[key[0]])
        excluded = {int(s) for s, t in zip(exc["seq_region_id"], exc["exc_type"]) if str(t).upper().startswith(EXCLUDED)}
    out = {}
    for gid, disp, region in zip(genes["gene_id"].tolist(), genes["display_xref_id"].tolist(),
                                 genes["seq_region_id"].tolist()):
        sid = stable.get(gid)
        if sid is None:
            continue
        a = acc.get(int(disp), "") if disp == disp else ""  # NaN: no display cross-reference
        out[sid] = (a, name.get(region, ""), int(region) not in excluded)
    return out


def committee_files():
    """(pairs {committee id: Ensembl gene}, history {former id: current id or ''}) from the store's ZFIN files."""
    st = S.store("zfin")
    pairs, history = {}, {}
    for row in st.rows.values():
        if not row.get("file") or row.get("http_status") != 200:
            continue
        path = os.path.join(st.folder, row["file"])
        if row["url"].endswith("ensembl_1_to_1.txt"):
            for line in open(path, encoding="utf-8", errors="replace"):
                p = line.rstrip("\n").split("\t")
                if len(p) >= 4 and p[0].startswith("ZDB-"):
                    pairs[p[0]] = p[3]
        elif row["url"].endswith("zdb_history.txt"):
            for line in open(path, encoding="utf-8", errors="replace"):
                p = line.rstrip("\n").split("\t")
                if p and p[0]:
                    history[p[0]] = p[1] if len(p) > 1 else ""
    return pairs, history


def follow(cid, history, pairs):
    """(current id, status) of a committee identifier through its merges."""
    seen, cur = set(), cid
    while cur in history and cur not in seen and cur not in pairs:
        seen.add(cur)
        nxt = history[cur]
        if not nxt:
            return "", "withdrawn"
        cur = nxt
    if cur in pairs:
        return cur, ("approved" if cur == cid else "merged")
    return cur, "absent"


def tables_of(organism, snapshot, given, graph):
    """{release: {table: path}} of the organism's stored tables up to the snapshot (`release_files`), from the
    repository `given`, else from the folder of the graph's real path; stops where they do not hold the snapshot's
    release and every release from their first to it (module docstring)."""
    repository = given or (os.path.dirname(os.path.realpath(graph)) if graph else "")
    where = os.path.join(repository, "idtrack_tables", f"{organism}_assembly-*") if repository else "(no folder)"
    files = release_files(os.path.join(repository, "idtrack_tables"), organism, snapshot) if repository else {}
    missing = [] if not files else [r for r in range(min(files), snapshot + 1) if r not in files]
    if not files or missing:
        held = (f"they hold releases {min(files)} to {max(files)} but not {', '.join(map(str, missing))}" if files
                else "none is there")
        raise SystemExit(
            f"{organism}: Ensembl's core tables of every release up to {snapshot} as IDTrack stores them "
            f"(gene, xref, external_db, seq_region) are looked for in {where} "
            f"({'--tables' if given else 'beside the graph'}): {held}. Name a local repository of IDTrack that holds "
            f"them in [experiments] tables_source (or the "
            f"variable IDTRACK_REPRO_TABLES_SOURCE), or build the graph where its tables are kept (`idtrack build "
            f"{organism} {snapshot} --repository <folder>` downloads them from Ensembl into the folder)")
    return files


def run(organism, files, committee, snapshot):
    views = {r: release_view(f, committee) for r, f in files.items()}
    releases = sorted(views)
    pairs, history = committee_files()
    seen = defaultdict(list)
    for r in releases:
        for sid in views[r]:
            seen[sid].append(r)
    at_snapshot = views.get(snapshot, {})
    rows = []
    for sid, rs in sorted(seen.items()):
        last = max(rs)
        a_id, a_first, a_last = "", "", ""
        for r in sorted(rs):
            acc = views[r][sid][0]
            if acc:
                if acc != a_id:
                    a_id, a_first = acc, r
                a_last = r
        current, status = follow(a_id, history, pairs) if a_id else ("", "")
        gene = pairs.get(current, "") if status in ("approved", "merged") else ""
        coexist = bool(gene) and gene != sid and gene in views[last]
        named = coexist and views[last][gene][0] == a_id
        rows.append(dict(gene_id=sid, fold=FO.fold_or_none(a_id), first_release=min(rs), last_release=last,
                         region_at_last=views[last][sid][1], reference_at_last=int(views[last][sid][2]),
                         retired=int(sid not in at_snapshot), committee=committee, a_id=a_id, a_first=a_first,
                         a_last=a_last, a_current=current, a_status=status, a_gene=gene,
                         a_gene_alive=int(bool(gene) and gene in at_snapshot), a_coexist=int(coexist),
                         a_coexist_named=int(named)))
    out = os.path.join(S.tables_dir(), f"ensembl_ids_{organism}.tsv.gz")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with gzip.open(out + ".part", "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)
    os.replace(out + ".part", out)
    print(f"{organism}: {len(rows)} gene ids over releases {releases[0]} to {releases[-1]}; "
          f"{sum(r['retired'] for r in rows)} retired; {sum(1 for r in rows if r['a_id'])} with a committee record")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--graph", default="", help="the organism's graph: a graph built in place has its tables beside it")
    ap.add_argument("--tables", default="", help="a local repository of IDTrack that holds Ensembl's core tables of "
                                                 "every release (`idtrack_tables/`)")
    ap.add_argument("--committee", required=True, help="the database name under which Ensembl files the committee's "
                                                       "identifiers")
    ap.add_argument("--snapshot", type=int, required=True, help="the last release read; later ones are not opened")
    a = ap.parse_args(argv)
    run(a.organism, tables_of(a.organism, a.snapshot, a.tables, a.graph), a.committee, a.snapshot)


if __name__ == "__main__":
    main()
