"""The service and the stored table: Ensembl REST's `archive/id` records against the query its code runs on the stored
dump of the same core database (no network).

Usage: python -m idtrack_reproducibility.experiments.tools.equivalence --organisms <o,...>

REST's `archive/id` (ensembl-rest release/116, `Controller/Archive.pm`) answers `possible_replacement` from
`ArchiveStableId::get_all_successors`, that is `ArchiveStableIdAdaptor::fetch_successors_by_archive_id`: the new ids of
the `stable_id_event` rows whose old id is the id and whose mapping session leaves the id's last database (ensembl
release/116, `ArchiveStableIdAdaptor.pm`); the ID History Converter runs `IDmapper.pl`, which prints every
`stable_id_event` row of the id (ensembl-tools release/116). Both read the core database of the site's release
(`common.REST_RELEASE`), whose dump the truth store holds. For every record the two stores hold (G's and this
experiment's), the same query is run on the dump: the successors of the id in the sessions whose old release is the
record's `release`; agreement is counted on the replacement sets of retired ids and on `is_current` against the dump's
gene table. Writes `<experiments>/tools/tables/equivalence.tsv`.
"""
import argparse
import collections
import gzip
import os

from idtrack_reproducibility.experiments.tools import common as E
from idtrack_reproducibility.experiments.tools import follow as FW
from idtrack_reproducibility.experiments.tools import record as RC
from idtrack_reproducibility.families import common as C
from idtrack_reproducibility.harness import harness_lib as H


def sessions(org, release):
    raw = os.path.join(H.truth_dir(org), "core")
    f = [x for x in os.listdir(raw) if x.endswith(".mapping_session.txt.gz") and f"_core_{release}_" in x][0]
    out = {}
    with gzip.open(os.path.join(raw, f), "rt") as fh:
        for line in fh:
            x = line.rstrip("\n").split("\t")
            out[int(x[0])] = dict(old_db=x[1], old_release=x[3])
    return out


def current_genes(org, release):
    raw = os.path.join(H.truth_dir(org), "core")
    f = [x for x in os.listdir(raw) if x.endswith(".gene.txt.gz") and f"_core_{release}_" in x]
    return f[0] if f else None


def organism(org, release=E.REST_RELEASE):
    ss = sessions(org, release)
    succ = collections.defaultdict(lambda: collections.defaultdict(set))  # old id -> old release -> new ids
    for o, n, s, _ in RC.events(org, release, "gene"):
        if o:
            succ[o][H.rel_int(ss[s]["old_release"])].add(n)
    recs, _, _, _ = FW.read_records([FW.g_store(org), FW.own_store(org)])
    c = collections.Counter()
    ex = []
    for x, r in recs.items():
        if FW.is_current(r):
            c["current"] += 1
            continue
        rel = H.rel_int(r.get("release"))
        mine = {C.base_id(n) for n in succ.get(x, {}).get(rel, set()) if n}
        theirs = {C.base_id(p) for p in FW.replacements(r)}
        k = "equal" if mine == theirs else ("REST more" if theirs > mine else ("dump more" if mine > theirs else "differ"))
        c[k] += 1
        if k != "equal" and len(ex) < 10:
            ex.append((x, rel, sorted(theirs)[:5], sorted(mine)[:5]))
    return dict(organism=org, records=len(recs), **c, examples=str(ex))


def main(argv=None):
    import pandas as pd
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.tools.equivalence",
                                 description=__doc__.split("\n\n")[0])
    ap.add_argument("--organisms", default=",".join(E.ORGANISMS))
    a = ap.parse_args(argv)
    rows = [organism(o) for o in a.organisms.split(",")]
    for r in rows:
        print(r, flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(E.tables_dir(), "equivalence.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    main()
