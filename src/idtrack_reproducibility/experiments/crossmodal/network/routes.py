"""The routes of the task `network` that read no IDTrack, and its questions to IDTrack.

    python -m idtrack_reproducibility.experiments.crossmodal.network.routes

Every route answers genes of the target release's primary assembly (`design.tsv`): `id_target` (the protein id, without
its version, as a translation of the target), `alias_gene` (every alias of the protein in the network's alias file that
is an Ensembl gene id of the target), `committee` and `name_exact` (the preferred name); the coalesced routes; and
`current_version` (the network's newest version of the organism that the store holds: its proteins that carry the
protein id as their own id or as an alias, then those proteins' Ensembl gene ids in that version's alias file, else
their own ids as translations of the target). Writes
`routes/network.tsv.gz` and `queries/network.tsv.gz` (the protein id: `idtrack`, `idtrack_dated`, `idtrack_recorded`).
"""
import re

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.network import fetch as F
from idtrack_reproducibility.experiments.crossmodal.proteomes import sequence as SQ

TASK = "network"
GENE = re.compile(r"ENS[A-Z]*G\d{11}")


def target_genes(organism):
    """The task's own set of target genes: the genes of the target release's primary assembly. Every route's answer, IDTrack's included, is cut to it before it
    is judged (`score.lines_of`)."""
    return C.primary_genes(organism)


def alias_genes(v, org, prim):
    out = {}
    with C.open_text(C.raw(TASK, F.path(v, org, "aliases"))) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and GENE.fullmatch(f[1].split(".")[0]):
                g = f[1].split(".")[0]
                if g in prim:
                    out.setdefault(f[0].split(".", 1)[1], set()).add(g)
    return out


def current_maps(v, org):
    """({protein id or alias: current proteins}, the current version's own proteins) of a version's alias file: every
    alias string of a current protein (the network's own record of its earlier ids and other databases' names)."""
    by, own = {}, set()
    with C.open_text(C.raw(TASK, F.path(v, org, "aliases"))) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 2:
                continue
            p = f[0].split(".", 1)[1]
            own.add(p)
            by.setdefault(f[1].split(".")[0], set()).add(p)
    for p in own:
        by.setdefault(p, set()).add(p)
    return by, own


def current_version(rows, v, org, prim, trans):
    by, _ = current_maps(v, org)
    genes = alias_genes(v, org, prim)
    out = []
    for p in rows:
        cur = by.get(C.base(p), set()) | by.get(p, set())
        g = set()
        for q in cur:
            g |= genes.get(q, set())
        if not g:
            g = {trans.tr[C.base(q)][0] for q in cur if C.base(q) in trans.tr} & prim
        out.append(frozenset(g))
    return out


def main(argv=None):
    u = C.read_tsv(C.tables(TASK, "units.tsv.gz"))
    routes, queries = [], []
    for org, uo in u.groupby("organism"):
        prim = target_genes(org)
        trans = SQ.Translations(SQ.translations_file(TASK, org), org)
        names = C.ensembl_names(org, C.TARGET)
        com = C.Committee(org)
        newest = max(set(uo["version"]), key=lambda x: tuple(int(n) for n in x.split(".")))
        for (table, v), d in uo.groupby(["table", "version"]):
            al = alias_genes(v, org, prim)
            src = {"id_target": [frozenset([trans.tr[C.base(p)][0]]) & prim if C.base(p) in trans.tr else frozenset()
                              for p in d["row"]],
                   "alias_gene": [frozenset(al.get(p, ())) for p in d["row"]],
                   "committee": [com.checker(n) & prim for n in d["name"]],
                   "name_exact": [frozenset(names.get(n, ())) & prim for n in d["name"]]}
            for r, ans in src.items():
                routes.append(C.route_rows(TASK, table, d["row"], r, ans))
            routes.append(C.route_rows(TASK, table, d["row"], "current_version",
                                       current_version(d["row"], newest, org, prim, trans)))
            for route in ("coalesced", "coalesced_alias_first"):
                ans, via = C.coalesce(src, C.order(TASK, route))
                routes.append(C.route_rows(TASK, table, d["row"], route, ans, via))
            for p in d["row"]:
                base = dict(task=TASK, table=table, row=p, organism=org, to_release=str(C.TARGET), from_database="",
                            string=p)
                queries += [dict(base, reading="idtrack", from_release="", bridges="1"),
                            dict(base, reading="idtrack_dated", from_release="self", bridges="1"),
                            dict(base, reading="idtrack_recorded", from_release="", bridges="0")]
            print(table, len(d), flush=True)
    C.write_tsv(pd.concat(routes, ignore_index=True), C.routes_file(TASK), C.ROUTE_COLUMNS)
    C.write_tsv(pd.DataFrame(queries), C.queries_file(TASK), C.QUERY_COLUMNS)
    print(len(u), "units", len(queries), "questions")


if __name__ == "__main__":
    main()
