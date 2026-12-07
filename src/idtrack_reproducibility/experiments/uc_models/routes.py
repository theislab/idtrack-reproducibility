"""Every route but IDTrack's, on every list, and the questions IDTrack is asked (docs/experiments/uc_models.md, "Routes").

    python -m idtrack_reproducibility.experiments.uc_models.routes   # IDTRACK_REPRO_CONFIG

A **list** is what one use reads: the genes of a deposit (or of a model) as the source wrote them, each line a symbol
and, where the source has one, a gene id; the release the source states, if it does; the release of the vocabulary it is
matched to (`target_release`) and that vocabulary's tokens (symbols, or gene ids). The pieces write their lists
(`write_list`); this step reads them all.

Per list it writes `derived/dating/<list>.json` (the overlap dating of its symbols, basis `named`, and of its ids) and
`derived/routes/<list>.tsv.gz`, one row per line and route (`COLUMNS`): the token(s) the route feeds, and its status
(`one`, `tie`, `none`). The routes:

- `exact`: the line's symbol (a symbol vocabulary) or its gene id (an id vocabulary) is a token;
- `updater`: the committee's updater (names.Updater) on the line's symbol and on every token (a symbol the committee
  does not know, a clone-based name, stays as it is); the line feeds its updated symbol where that is a token, else the
  token whose updated symbol equals its own, when one token has it;
- `release_stated`, `release_dated`, `release_off`: the release-aware baseline: the line is read in Ensembl's table of
  a release (the stated one; the overlap dating's best release; the dated release plus one, or minus one at the last
  release), its gene id is the line's own id or, without one, the ids that table names by its symbol; Ensembl's record
  is walked from that release to the target release (names.Walk); the token is the id there (an id vocabulary) or the
  target release's name of it (names.names_at);
A vocabulary that comes with its own table of gene ids and tokens (`<list>.idtable.tsv.gz`: scGPT's `gene_info.csv`)
names an id by that table instead of the target release's names.

- `release_union`: for a list of two releases, each line read at the dated release, else at the other release of the
  best union of two releases (the overlap dating's `union2_pair`), then walked as above;
- `release_latest`: every release's table: each line read at the latest release whose Ensembl table lists its id, or
  names its symbol (the presence tables of the vocabularies experiment), then walked as above;
- `two_line`: by the line's gene id in the target release's table (the id, or its name there); where the line has no id
  or the table does not hold it, the updater's symbol (the two-line recipe).

Every list of both halves gets every route here, and its lines are asked of IDTrack: `derived/questions/<list>.tsv`
is written for every list, one row per question (`QUESTION_COLUMNS`): the query, its kind, the release it is read at
(`self` lets IDTrack date the list itself; empty asks it undated) and the target release.
"""
import argparse
import csv
import glob
import gzip
import json
import os

from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments.uc_models import layout as LY
from idtrack_reproducibility.experiments.uc_models import names as N
from idtrack_reproducibility.target import TARGET

COLUMNS = ["list_id", "line", "symbol", "gene_id", "route", "read_at", "ids", "token", "status"]
QUESTION_COLUMNS = ["list_id", "line", "query", "kind", "mode", "from_release", "to_release"]
LIST_FILES = (".lines.tsv.gz", ".targets.txt.gz", ".json")  # the files of a list, `<list id><ending>`
# The sources each route reads, in the order it tries them (`experiments/composed.py`; IDTrack's routes are IDTrack's
# by name): `vocabulary` is the line as written against the model's own tokens, `committee` the committee's updater,
# `ensembl` Ensembl's tables and record. `two_line` (the line's id in the target's table, else the updater's symbol) is
# composed. `control` is the classifier's random-removal control (`classify.py`): the reference route's tokens with
# some removed at random, each seed's run (`control_<seed>`) and their mean (`control (mean)`).
ROUTE_SOURCES = {"exact": ("vocabulary",), "updater": ("committee",), "release_stated": ("ensembl",),
                 "release_dated": ("ensembl",), "release_off": ("ensembl",), "release_union": ("ensembl",),
                 "release_latest": ("ensembl",), "two_line": ("ensembl", "committee"), "control": ("ensembl",)}
CONTROL = "control"
META_KEYS = ["list_id", "piece", "organism", "unit", "fold", "release_stated", "target_release", "target_kind",
             "target_name"]


def sealed(route, declared=ROUTE_SOURCES):
    """Whether the held-out rows of `route` are sealed: IDTrack's routes and the composed ones (`composed.sealed`); a
    run of the random-removal control is read as `control`."""
    return CO.sealed(declared, CONTROL if str(route).startswith(CONTROL) else route)


def write_list(L, meta, lines, targets):
    """meta: META_KEYS; lines: [(symbol, gene id or '')]; targets: the vocabulary's tokens."""
    meta = dict(meta)
    meta["fold"] = LY.fold_of(meta["unit"])
    base = L.derived("lists", meta["list_id"])
    with open(base + ".json.tmp", "w") as fh:
        json.dump(meta, fh, indent=1, sort_keys=True)
    with gzip.open(base + ".lines.tsv.gz.tmp", "wt") as fh:
        fh.write("line\tsymbol\tgene_id\n")
        for i, (s, g) in enumerate(lines):
            fh.write(f"{i}\t{s}\t{N.unversion(g) if g else ''}\n")
    with gzip.open(base + ".targets.txt.gz.tmp", "wt") as fh:
        for t in sorted(set(targets)):
            fh.write(t + "\n")
    for ext in LIST_FILES:  # each file replaced whole
        os.replace(base + ext + ".tmp", base + ext)


def read_list(L, list_id):
    base = L.derived("lists", list_id)
    with open(base + ".json") as fh:
        meta = json.load(fh)
    with gzip.open(base + ".lines.tsv.gz", "rt") as fh:
        lines = [(r["symbol"], r["gene_id"]) for r in csv.DictReader(fh, delimiter="\t")]
    with gzip.open(base + ".targets.txt.gz", "rt") as fh:
        targets = [x.rstrip("\n") for x in fh if x.strip()]
    return meta, lines, targets


def all_lists(L):
    return sorted(os.path.basename(p)[:-5] for p in glob.glob(L.derived("lists", "*.json")))


def is_clone(s, _rx=[]):
    if not _rx:
        import re
        from idtrack_reproducibility.experiments.vocabularies import roster
        _rx.extend(re.compile(c) for c in roster.design()["symbols"]["clone_name"])
    return any(r.match(s) for r in _rx)


def dating(L, meta, lines):
    org = meta["organism"]
    syms = [s for s, _ in lines if s and not is_clone(s)]
    ids = [g for _, g in lines if g]
    out = {}
    for kind, toks in (("symbol", syms), ("gene_id", ids)):
        if toks:
            d = N.date_list(L, org, toks, kind)
            d.pop("counts", None)
            d["union2_pair"] = list(d["union2_pair"]) if d["union2_pair"] else None
            out[kind] = d
    # the release a person would date the list to: by its ids where it has them, else by its symbols
    src = out.get("gene_id") or out.get("symbol")
    out["dated_release"] = N.dated_release(src)
    return out


class Tokens:
    """From gene ids at the target release to the vocabulary's tokens."""

    def __init__(self, L, meta, targets):
        self.kind = meta["target_kind"]
        self.targets = set(targets)
        self.names = N.names_at(L, meta["organism"], meta["target_release"]) if self.kind == "symbol" else None
        idt = L.derived("lists", meta["list_id"]) + ".idtable.tsv.gz"
        if self.kind == "symbol" and os.path.exists(idt):  # the model's own table of ids and tokens names an id
            with gzip.open(idt, "rt") as fh:
                self.names = dict(line.rstrip("\n").split("\t", 1) for line in fh if line.strip())

    def __call__(self, ids):
        if self.kind == "gene_id":
            toks = {i for i in ids if i in self.targets}
        else:
            toks = {self.names.get(i, "") for i in ids}
            toks = {t for t in toks if t and t in self.targets}
        return sorted(toks)


def status(toks):
    return "one" if len(toks) == 1 else ("tie" if toks else "none")


def run_list(L, list_id, walk, upd):
    meta, lines, targets = read_list(L, list_id)
    org, V = meta["organism"], meta["target_release"]
    d = dating(L, meta, lines)
    with open(L.derived("dating", f"{list_id}.json"), "w") as fh:
        json.dump(d, fh, indent=1, sort_keys=True)
    T = Tokens(L, meta, targets)
    tset = set(targets)
    rows = []

    def add(i, s, g, route, read_at, ids, toks):
        rows.append(dict(list_id=list_id, line=i, symbol=s, gene_id=g, route=route, read_at=read_at,
                         ids=" ".join(ids), token=" ".join(toks), status=status(toks)))

    # exact
    for i, (s, g) in enumerate(lines):
        key = g if meta["target_kind"] == "gene_id" else s
        add(i, s, g, "exact", "", [], [key] if key and key in tset else [])
    # updater (symbol vocabularies)
    if meta["target_kind"] == "symbol" and upd is not None:
        by_today = {}
        for t in targets:
            by_today.setdefault(upd(t) or t, set()).add(t)
        for i, (s, g) in enumerate(lines):
            u = (upd(s) or s) if s else ""
            toks = [u] if u in tset else sorted(by_today.get(u, set())) if u else []
            add(i, s, g, "updater", "", [], toks)
    # release-aware
    reads = {"release_stated": meta.get("release_stated"), "release_dated": d["dated_release"]}
    if d["dated_release"]:
        reads["release_off"] = d["dated_release"] + 1 if d["dated_release"] < TARGET else d["dated_release"] - 1
    for route, R in reads.items():
        if not R:
            continue
        names_R = N.names_at(L, org, R)
        by_name = N.ids_of_names(names_R)
        for i, (s, g) in enumerate(lines):
            src = [g] if g and g in names_R else (sorted(by_name.get(s, ())) if s else [])
            ids = sorted({x for a in src for x in walk(a, R, V)}) if src else []
            add(i, s, g, route, R, ids, T(ids))
    # a list of two releases: each line read at the dated release, else at the other release of the best union of two
    src_d = (d.get("gene_id") or d.get("symbol") or {})
    pair = [r for r in (src_d.get("union2_pair") or []) if r != d["dated_release"]]
    if d["dated_release"] and pair:
        R1, R2 = d["dated_release"], pair[0]
        n1, n2 = N.names_at(L, org, R1), N.names_at(L, org, R2)
        b1, b2 = N.ids_of_names(n1), N.ids_of_names(n2)
        for i, (s, g) in enumerate(lines):
            for R, nm, by in ((R1, n1, b1), (R2, n2, b2)):
                src = [g] if g and g in nm else (sorted(by.get(s, ())) if s else [])
                if src:
                    break
            ids = sorted({x for a in src for x in walk(a, R, V)}) if src else []
            add(i, s, g, "release_union", R if src else "", ids, T(ids))
    # every release's table: each line read at the latest release whose Ensembl table names it (or lists its id)
    P = N.presence(L, org)
    by_rel = {}
    for i, (s, g) in enumerate(lines):
        m = P.mask("gene_id", g) if g else 0
        kind = "gene_id"
        if not m and s:
            m, kind = P.mask("symbol", s), "symbol"
        R = P.first + m.bit_length() - 1 if m else None
        by_rel.setdefault(R, []).append((i, s, g, kind))
    for R, group in sorted(by_rel.items(), key=lambda x: (x[0] is None, x[0] or 0)):
        if R is None:
            for i, s, g, _ in group:
                add(i, s, g, "release_latest", "", [], [])
            continue
        by = N.ids_of_names(N.names_at(L, org, R))
        for i, s, g, kind in group:
            src = [g] if kind == "gene_id" else sorted(by.get(s, ()))
            ids = sorted({x for a in src for x in walk(a, R, V)}) if src else []
            add(i, s, g, "release_latest", R, ids, T(ids))
    # two-line recipe
    names_V = N.names_at(L, org, V)
    for i, (s, g) in enumerate(lines):
        if g and g in names_V:
            toks = T([g])
            if toks:
                add(i, s, g, "two_line", V, [g], toks)
                continue
        if meta["target_kind"] == "symbol" and upd is not None and s:
            u = upd(s)
            add(i, s, g, "two_line", V, [], [u] if u in tset else ([s] if s in tset else []))
        else:
            add(i, s, g, "two_line", V, [], [])
    with gzip.open(L.derived("routes", f"{list_id}.tsv.gz"), "wt") as fh:
        w = csv.DictWriter(fh, COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    # IDTrack's questions, every list of both halves
    qp = L.derived("questions", f"{list_id}.tsv")
    given = meta.get("release_stated") or d["dated_release"]
    with open(qp + ".tmp", "w") as fh:
        w = csv.DictWriter(fh, QUESTION_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for i, (s, g) in enumerate(lines):
            if s:
                for mode, fr in (("undated", ""), ("self", "self"), ("given", given)):
                    w.writerow(dict(list_id=list_id, line=i, query=s, kind="symbol", mode=mode, from_release=fr,
                                    to_release=V))
            if g:
                w.writerow(dict(list_id=list_id, line=i, query=g, kind="gene_id", mode="given_id",
                                from_release=given, to_release=V))
    if os.path.exists(qp) and open(qp).read() == open(qp + ".tmp").read():
        os.unlink(qp + ".tmp")  # the same questions: the stored file (and IDTrack's answers to it) stand
    else:
        os.replace(qp + ".tmp", qp)
    return len(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    LY.add_arguments(ap)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args(argv)
    L = LY.from_args(a)
    walks, upds = {}, {}
    for lid in (a.only or all_lists(L)):
        meta, _, _ = read_list(L, lid)
        org = meta["organism"]
        if org not in walks:
            walks[org] = N.Walk(org)
            upds[org] = N.Updater(L, org)
        print(lid, run_list(L, lid, walks[org], upds[org]), flush=True)


if __name__ == "__main__":
    main()
