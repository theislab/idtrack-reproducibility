"""Per-line answers of every route that the scoring compares: the record walked (no graph) and IDTrack.

    # the record walked, Ensembl's history table read by the harness (no IDTrack)
    python -m idtrack_reproducibility.experiments.vocabularies.answers walk --data <data root>
    # IDTrack (its environment, the package on the path, the released graph)
    `python -m idtrack_reproducibility.experiments.vocabularies.answers idtrack --data <data root> --graph <graph file>`
        `--label <the run's label of IDTrack> [--workers 8]`

Both write to `<data>/experiments/vocabularies/derived/answers/`, one schema (`COLUMNS`), one row per question:

- `piece`: `fate` (a vocabulary's token carried to the target release, read at the token's own last release, or for a
  symbol vocabulary at the list's release) or `coverage` (an identifier of a dataset of release R carried to a
  vocabulary's release V);
- `route`: `walk` (Ensembl's gene-level record walked from R to V, every successor kept: the harness's
  `Truth.walk_series`, non-strict), `idtrack_recorded` (IDTrack with inferred links off, `inference=False`), `idtrack_inferred`
  (IDTrack with inferred links allowed);
- `query`, `from_release`, `to_release`, `answer` (the unversioned gene ids reached, space-separated, sorted),
  `status` (one, tie, none, error, as the route gives it), `detail` (IDTrack's status and reason; the walk's count),
  `fold` (`open` or `sealed`: the sealed fold of the identifier string, `experiments/fold.py`).

The IDTrack file names carry the run's label of IDTrack (`--label`: the version of the IDTrack installed in the
environment, which the run names its outputs by, `experiments/spine.py`; IDTrack is imported from that installation,
no checkout is put on the path). Coverage questions are made once per pair (R, V) for the union of
the gene ids of Ensembl's table at R (every sequence) and of the vendor lists dated to R, so that every dataset of R
reads its answers from one table.
"""
import argparse
import csv
import gzip
import os
import sys
from concurrent.futures import ProcessPoolExecutor

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.vocabularies import roster
from idtrack_reproducibility.experiments.vocabularies.date import read_tokens
from idtrack_reproducibility.target import TARGET

COLUMNS = ["piece", "list_id", "route", "query", "from_release", "to_release", "answer", "status", "detail", "fold"]

# The vocabularies whose tokens are carried to the target release and which the coverage feeds; `release` is the
# maker's stated release where the roster's kind is "stated", else the newest of the releases that fit it best by the
# overlap dating (`best_releases`: those with the best count; one release, as a vocabulary is read in one release's
# table); a mixed vocabulary gets the two releases of its best union of two (`targets`).
VOCABS = ["gf_v1", "gf_v2", "scgpt_vocab", "scfoundation", "nicheformer", "tahoe_x1", "transcriptformer_sapiens", "uce",
          "cellfm", "hlca_scarches", "celltypist_immune_low", "gene2vec"]
COVERAGE_VOCABS = [v for v in VOCABS if v != "gene2vec"]
# A vocabulary that its maker ships with a table of gene ids and its symbols: the table gives each id's token and the
# table's dating gives the vocabulary's release (the portal's names of unnamed genes are not in Ensembl's tables).
VOCAB_ID_TABLE = {"scgpt_vocab": "scgpt_gene_info"}
LIMIT = int(os.environ.get("VOCAB_ANSWERS_LIMIT", "0"))  # a test of the pipeline on the first ids only
DATASETS = {"tenx_hg19_110": 75, "tenx_grch38_300": 93, "tenx_grch38_2020a": 98}


def overlap_rows(data):
    path = os.path.join(data, "experiments", "vocabularies", "derived", "dating", "overlap.tsv")
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def vocab_targets(data):
    """{list_id: [release, ...]}: the release(s) a vocabulary is read at (module constants' comment)."""
    rows = overlap_rows(data)
    ros = {r["list_id"]: r for r in roster.read()}
    out = {}
    for lid in VOCABS:
        src = VOCAB_ID_TABLE.get(lid, lid)
        mine = [r for r in rows if r["list_id"] == src and r["organism"] == "homo_sapiens"
                and r["kind"] in ("gene_id", "symbol") and r["basis"] in ("all", "named")]
        mine.sort(key=lambda r: (r["basis"] != "named", -int(r["n"])))
        d = mine[0]
        if ros[lid]["stated_kind"] == "stated" and ros[lid]["stated_release"].isdigit():
            out[lid] = [int(ros[lid]["stated_release"])]
        elif d["cls"] in ("no_single", "spread") and d["union2_pair"]:
            out[lid] = sorted(int(x) for x in d["union2_pair"].split())
        else:
            out[lid] = [max(int(x) for x in d["best_releases"].split())]
    return out


def answers_dir(data):
    p = os.path.join(data, "experiments", "vocabularies", "derived", "answers")
    os.makedirs(p, exist_ok=True)
    return p


def write(path, rows):
    with gzip.open(path + ".tmp", "wt") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in COLUMNS) + "\n")
    os.replace(path + ".tmp", path)


def dataset_ids(data, release, genes_at):
    """The gene ids asked at release R: Ensembl's table at R and the vendor lists dated to R."""
    ids = set(genes_at)
    for lid, r in DATASETS.items():
        if r == release:
            ids |= {t["token"] for t in read_tokens(data, lid) if t["kind"] == "gene_id"}
    return sorted(ids)[:LIMIT] if LIMIT else sorted(ids)


def fate_queries(data, presence):
    """[(list_id, token, from_release)]: every gene-id token at its own last release; symbols at the list's release."""
    targets = vocab_targets(data)
    out = []
    for lid in VOCABS:
        for t in (read_tokens(data, lid)[:LIMIT] if LIMIT else read_tokens(data, lid)):
            if t["kind"] == "gene_id":
                rec = presence.genes.get(t["token"])
                if rec is not None:
                    out.append((lid, t["token"], int(rec.last), "gene_id"))
                else:
                    out.append((lid, t["token"], None, "gene_id"))
            elif t["kind"] == "symbol":
                out.append((lid, t["token"], max(targets[lid]), "symbol"))
    return out


def run_walk(data):
    from idtrack_reproducibility.harness import make_queries as M
    from idtrack_reproducibility.experiments.vocabularies.profiles import Presence
    design = roster.design()
    T = M.Truth("homo_sapiens", design["releases"]["last"])
    P = Presence(data, "homo_sapiens")
    rows = []
    for lid, tok, r, kind in fate_queries(data, P):
        if kind != "gene_id":
            continue
        if r is None:
            rows.append(dict(piece="fate", list_id=lid, route="walk", query=tok, to_release=TARGET, status="none",
                             detail="not in any table", fold=FO.fold(tok)))
            continue
        got = T.walk_series(tok, r, [TARGET], strict=False)[TARGET]
        rows.append(dict(piece="fate", list_id=lid, route="walk", query=tok, from_release=r, to_release=TARGET,
                         answer=" ".join(sorted(got)), status="one" if len(got) == 1 else ("tie" if got else "none"),
                         detail=len(got), fold=FO.fold(tok)))
    out = answers_dir(data)
    write(os.path.join(out, "fate_walk.tsv.gz"), rows)
    print("fates", len(rows), flush=True)
    targets = sorted({v for vs in (vocab_targets(data)[x] for x in COVERAGE_VOCABS) for v in vs})
    for R in design["coverage"]["releases"]:
        ids = dataset_ids(data, R, T.genes[R])
        rows = []
        for gid in ids:
            got = T.walk_series(gid, R, targets, strict=False)
            for V in targets:
                g = got.get(V, set())
                rows.append(dict(piece="coverage", list_id=f"ensembl_{R}", route="walk", query=gid, from_release=R,
                                 to_release=V, answer=" ".join(sorted(g)),
                                 status="one" if len(g) == 1 else ("tie" if g else "none"), detail=len(g),
                                 fold=FO.fold(gid)))
        write(os.path.join(out, f"coverage_walk_{R}.tsv.gz"), rows)
        print("coverage", R, len(ids), flush=True)


# ---------- IDTrack ----------

_API = None


def _init(graph):
    global _API
    from idtrack import API
    _API = API.load(graph)


def _part_path(parts, piece, lid, fr, to):
    return os.path.join(parts, f"{piece}__{lid}__{fr}__{to}.tsv.gz")


def _convert(task):
    """One batch: (parts folder, piece, list_id, queries, from_release, to_release) -> the file of its rows (both
    IDTrack routes). A batch whose file exists is not asked again (a rerun continues), unless the task says `force`."""
    parts, piece, lid, queries, fr, to, force = task
    path = _part_path(parts, piece, lid, fr, to)
    if os.path.exists(path) and not force:
        return path
    rows = []
    for route, bridges in (("idtrack_recorded", False), ("idtrack_inferred", True)):
        res = _API.convert_many(queries, from_release=fr, to_release=to,
                                **W.arguments(dict(inference=bridges), W.interface_of(_API)))
        for q, r in zip(queries, res):
            tg = sorted({t.split(".")[0] for t in r.targets()}) if r.status not in ("error",) else []
            st = "error" if r.status == "error" else ("tie" if len(tg) > 1 else ("one" if tg else "none"))
            rows.append(dict(piece=piece, list_id=lid, route=route, query=q, from_release=fr if fr else "",
                             to_release=to, answer=" ".join(tg), status=st,
                             detail=f"{r.status}:{(W.notes(r, W.interface_of(_API)) or ('',))[0]}:{r.decided_by or ''}", fold=FO.fold(q)))
    write(path, rows)
    return path


def run_idtrack(data, graph, label, workers, force=False):
    from idtrack_reproducibility.experiments.vocabularies.profiles import Presence
    design = roster.design()
    P = Presence(data, "homo_sapiens")
    out = answers_dir(data)
    parts = os.path.join(out, f"parts_idtrack_{label}")
    os.makedirs(parts, exist_ok=True)
    tasks = []
    fates = fate_queries(data, P)
    by = {}
    for lid, tok, r, kind in fates:
        by.setdefault((lid, r), []).append(tok)
    for (lid, r), toks in by.items():
        tasks.append((parts, "fate", lid, toks, r, TARGET, force))
    targets = sorted({v for vs in (vocab_targets(data)[x] for x in COVERAGE_VOCABS) for v in vs})
    for R in design["coverage"]["releases"]:
        ids = dataset_ids(data, R, [k for k, rec in P.genes.items() if int(rec.mask, 16) & P.bit(R)])
        for V in targets:
            tasks.append((parts, "coverage", f"ensembl_{R}", ids, R, V, force))
    todo = [t for t in tasks if force or not os.path.exists(_part_path(t[0], t[1], t[2], t[4], t[5]))]
    with ProcessPoolExecutor(max_workers=workers, initializer=_init, initargs=(graph,)) as ex:
        for path in ex.map(_convert, todo):
            print(os.path.basename(path), flush=True)
    keys = {}
    for t in tasks:
        keys.setdefault("fate" if t[1] == "fate" else f"coverage_{t[4]}", []).append(_part_path(t[0], t[1], t[2], t[4], t[5]))
    for key, paths in keys.items():  # one file per key, streamed from the batches' files
        dest = os.path.join(out, f"{key}_idtrack_{label}.tsv.gz")
        with gzip.open(dest + ".tmp", "wt") as fo:
            fo.write("\t".join(COLUMNS) + "\n")
            for p in paths:
                with gzip.open(p, "rt") as fi:
                    fi.readline()
                    for line in fi:
                        fo.write(line)
        os.replace(dest + ".tmp", dest)
    # IDTrack's dating of every list, beside the overlap dating (a sensitivity, never a basis)
    _init(graph)
    drows = []
    for row in roster.read():
        try:
            toks = read_tokens(data, row["list_id"])
        except FileNotFoundError:
            continue
        for kind in ("gene_id", "symbol"):
            items = [t["token"] for t in toks if t["kind"] == kind and t["organism"] == "homo_sapiens"]
            if not items or not row["organism"].startswith("homo_sapiens"):
                continue
            try:
                d = W.date(_API, items)
                if d is None:
                    raise LookupError("no item counts at any release")
                drows.append(dict(list_id=row["list_id"], kind=kind, n=len(items), band=" ".join(map(str, d["band"])),
                                  margin=d["margin"], found=d["found"], not_found=d["not_found"],
                                  top=" ".join(f"{o}:{c}" for o, c in (d["counts"] or ())[:5])))
            except Exception as e:
                drows.append(dict(list_id=row["list_id"], kind=kind, n=len(items), band="", margin="", found="",
                                  not_found="", top=f"error {e!r}"[:200]))
    with open(os.path.join(out, f"dating_idtrack_{label}.tsv"), "w") as fh:
        w = csv.DictWriter(fh, ["list_id", "kind", "n", "band", "margin", "found", "not_found", "top"], delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(drows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=["walk", "idtrack"])
    ap.add_argument("--data", required=True)
    ap.add_argument("--graph")
    ap.add_argument("--label", help="the run's label of IDTrack, which names IDTrack's files (`idtrack`)")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--force", action="store_true", help="ask every batch again, the stored batches' files replaced")
    a = ap.parse_args(argv)
    if a.what == "walk":
        run_walk(a.data)
    else:
        if not a.graph or not a.label:
            ap.error("asking IDTrack needs --graph and --label")
        run_idtrack(a.data, a.graph, a.label, a.workers, a.force)


if __name__ == "__main__":
    main()
