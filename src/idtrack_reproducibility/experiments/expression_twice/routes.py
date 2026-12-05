"""The routes: for every row of the earlier table, the rows of the later table that each route names.

    python -m idtrack_reproducibility.experiments.expression_twice.routes [--tables]
        [--idtrack --graph <graph file> --idtrack-python <python> --idtrack-path <checkout> --label <label>]

The routes (docs/experiments/expression_twice.md, "Routes"):

- `vid`: the gene id as the tables write it, with its version;
- `id`: the gene id without its version;
- `sym`: the symbol of the tables' `Description` column;
- `upd`: the symbols of both tables after HGNChelper (its bundled map), joined (R, `hgnchelper.R`);
- `recipe`: the two-line recipe: by gene id; where the id is absent from the later table, by symbol after the updater
  (by the exact symbol where no updater is at hand: without `--rscript`);
- `walk`: the release-aware baseline: the earlier table read at its own release, joined by gene id, and Ensembl's gene
  record walked to the later release (the harness's walk of the history table, `make_queries.Truth.walk_fwd`, strict,
  with ids that live on and ids that come back);
- `walk_tiers`: `walk`, and where it reaches no gene of the later release, the gene's transcripts and translations at
  the earlier release walked through Ensembl's transcript and translation record to the later one, and the genes that
  hold them there (the second tier of the record; column `tier`);
- `idtrack_strict`, `idtrack`: IDTrack asked for each id as written (from the earlier table's Ensembl release to the
  later one's) with recorded links only and with inferred links (`idtrack_answers.py`, in IDTrack's environment).

`--tables` makes the first five (they do not depend on IDTrack) into `routes/<route>.tsv`, `--record` the two walks of
Ensembl's record (they read the truth store's history and gene tables); `--idtrack` asks IDTrack and writes
`routes/idtrack-<label>/<route>.tsv` (`--label`: the run's version label of IDTrack). Each file: `old_row`, `rows` (the
later table's rows, `;`-joined), `ids` (the genes named), `outside` (genes named that the later table lacks).
"""
import argparse
import json
import os
import re
import subprocess
import sys

import pandas as pd

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.expression_twice import fingerprints as F
from idtrack_reproducibility.experiments.expression_twice import idtrack_answers as IA
from idtrack_reproducibility.experiments.expression_twice import sources, store
from idtrack_reproducibility.target import TARGET

CORE = f"homo_sapiens_core_{TARGET}_38"  # Ensembl's core tables of the target release (the truth store)
HERE = os.path.dirname(os.path.abspath(__file__))


def out(*parts):
    p = os.path.join(store.base(), "routes", *parts)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    return p


def write(path, old, answers, tier=None):
    """answers: old row -> (rows of the later table, ids named, ids named that the later table lacks)."""
    recs = []
    for r in old["row"]:
        rows, ids, outside = answers.get(r, ([], [], []))
        recs.append((r, ";".join(map(str, sorted(set(rows)))), ";".join(sorted(set(ids))), ";".join(sorted(set(outside)))))
    t = pd.DataFrame(recs, columns=["old_row", "rows", "ids", "outside"])
    if tier is not None:
        t["tier"] = t["old_row"].map(tier).fillna("")
    t.to_csv(path, sep="\t", index=False)


def by_key(new, key):
    d = {}
    for r, k in zip(new["row"], new[key]):
        if isinstance(k, str) and k:
            d.setdefault(k, []).append(int(r))
    return d


def hgnchelper(symbols, workdir, rscript):
    os.makedirs(workdir, exist_ok=True)
    src, dst = os.path.join(workdir, "symbols.txt"), os.path.join(workdir, "hgnchelper.tsv")
    with open(src, "w") as fh:
        fh.write("\n".join(symbols) + "\n")
    p = subprocess.run([rscript, os.path.join(HERE, "hgnchelper.R"), src, dst], capture_output=True, text=True)
    if p.returncode:
        raise SystemExit(p.stderr)
    m = re.search(r"Maps last updated on:\s*(.+)", p.stderr + p.stdout)
    t = pd.read_csv(dst, sep="\t", dtype=str, keep_default_na=False)
    return {s: [x for x in g.split(";") if x] for s, g in zip(t["symbol"], t["suggested"])}, dict(
        version=t["version"].iloc[0] if len(t) else "", maps=m.group(1).strip() if m else "")


def tables(old, new, rscript):
    meta = {}
    for route, key in (("vid", "gene"), ("id", "id"), ("sym", "symbol")):
        d = by_key(new, key)
        ans = {int(r): (d.get(k, []), [new.at[j, "gene"] for j in d.get(k, [])], [])
               for r, k in zip(old["row"], old[key]) if isinstance(k, str) and k in d}
        write(out(f"{route}.tsv"), old, ans)
    syms = sorted(set(old["symbol"].dropna()) | set(new["symbol"].dropna()))
    if rscript:
        sug, meta["hgnchelper"] = hgnchelper(syms, out("hgnchelper"), rscript)
    else:  # no updater at hand (it needs R, environment `idtrack_g_r`): the recipe falls back on the exact symbol
        sug, meta["hgnchelper"] = {x: [x] for x in syms}, None
    upd_new = {}
    for r, s in zip(new["row"], new["symbol"]):
        for x in sug.get(s, []):
            upd_new.setdefault(x, []).append(int(r))
    ans = {}
    for r, s in zip(old["row"], old["symbol"]):
        rows = sorted({j for x in sug.get(s, []) for j in upd_new.get(x, [])})
        if rows:
            ans[int(r)] = (rows, [new.at[j, "gene"] for j in rows], [])
    if rscript:
        write(out("upd.tsv"), old, ans)
    by_id = by_key(new, "id")
    rec = {}
    for r, i in zip(old["row"], old["id"]):
        r = int(r)
        if i in by_id:
            rec[r] = (by_id[i], [new.at[j, "gene"] for j in by_id[i]], [])
        elif r in ans:
            rec[r] = ans[r]
    write(out("recipe.tsv"), old, rec)
    with open(out("tables.json"), "w") as fh:
        json.dump(meta, fh, indent=1)


def to_rows(old_row, ids, by_id, par_y):
    """The later table's rows of genes named without version (the copy on Y where the earlier row is on Y)."""
    keys = [x + "_PAR_Y" if old_row in par_y else x for x in ids]
    return [j for k in keys for j in by_id.get(k, [])], [x for x, k in zip(ids, keys) if k not in by_id]


def tx_walk(truth_dir, a, b, sessions):
    """Successors of transcript and translation ids through the record's sessions crossed from a to b (in order):
    {(type, id): set of ids at b}. An id with no event in a session stays; an id mapped to itself stays (strict);
    otherwise every successor is followed."""
    import gzip
    succ = {}
    with gzip.open(os.path.join(truth_dir, "core", f"{CORE}.stable_id_event.txt.gz"), "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[5] in ("transcript", "translation") and int(f[4]) in sessions and f[0] != "\\N":
                succ.setdefault((int(f[4]), f[5]), {}).setdefault(f[0], set()).add(None if f[2] == "\\N" else f[2])
    return succ


def record(old, new):
    from idtrack_reproducibility.harness import make_queries as MQ
    a, b = sources.RELEASES[sources.OLD]["ensembl"], sources.RELEASES[sources.NEW]["ensembl"]
    T = MQ.Truth(sources.ORGANISM, TARGET)
    by_id = by_key(new, "id")
    par_y = set(old.loc[old["gene"].str.endswith("_PAR_Y"), "row"])
    gene_ans, tiers = {}, {}
    for r, i in zip(old["row"], old["id"]):
        g = i.replace("_PAR_Y", "")
        if a not in T.present.get(g, ()):
            continue  # not a gene of the earlier release in Ensembl's tables
        ids = sorted(T.walk_fwd(g, a, b, strict=True, living=True, resurrect=True))
        if ids:
            rows, outside = to_rows(int(r), ids, by_id, par_y)
            gene_ans[int(r)] = (rows, ids, outside)
            tiers[int(r)] = "gene"
    write(out("walk.tsv"), old, gene_ans)
    # The second tier: transcripts and translations of genes the gene walk leaves without a gene at b.
    sessions = T.sessions_between(a, b)
    succ = tx_walk(os.path.join(CFG.get().truth, sources.ORGANISM), a, b, set(sessions))
    tx = pd.read_csv(os.path.join(CFG.get().truth, sources.ORGANISM, "gtf", f"tx_{a}.tsv.gz"), sep="\t", dtype=str)
    tx_b = pd.read_csv(os.path.join(CFG.get().truth, sources.ORGANISM, "gtf", f"tx_{b}.tsv.gz"), sep="\t", dtype=str)
    gene_of = {("transcript", t): g for t, g in zip(tx_b["transcript_id"], tx_b["gene_id"])}
    gene_of.update({("translation", p): g for p, g in zip(tx_b["protein_id"], tx_b["gene_id"]) if isinstance(p, str)})
    held = {}
    for t, g, p in zip(tx["transcript_id"], tx["gene_id"], tx["protein_id"]):
        held.setdefault(g, []).append(("transcript", t))
        if isinstance(p, str):
            held[g].append(("translation", p))
    ans = dict(gene_ans)
    for r, i in zip(old["row"], old["id"]):
        r = int(r)
        g = i.replace("_PAR_Y", "")
        if r in gene_ans or g not in held:
            continue
        genes = set()
        for kind, x in held[g]:
            front = {x}
            for s_ in sessions:
                moves = succ.get((s_, kind), {})
                nxt = set()
                for y in front:
                    if y not in moves:
                        nxt.add(y)
                    elif y in moves[y]:
                        nxt.add(y)
                    else:
                        nxt |= moves[y] - {None}
                front = nxt
            genes |= {gene_of[(kind, y)] for y in front if (kind, y) in gene_of}
        genes.discard(g)
        if genes:
            rows, outside = to_rows(r, sorted(genes), by_id, par_y)
            ans[r] = (rows, sorted(genes), outside)
            tiers[r] = "transcript_or_translation"
    write(out("walk_tiers.tsv"), old, ans, tier=tiers)


def idtrack(old, new, graph, python, path, label):
    folder = out("idtrack_queries")
    os.makedirs(folder, exist_ok=True)
    q = pd.DataFrame({"old_row": old["row"], "query": old["gene"].str.replace("_PAR_Y", "", regex=False)})
    q.to_csv(os.path.join(folder, "queries.tsv"), sep="\t", index=False)
    # IDTrack's environment imports the helper from this package's source, and IDTrack from the checkout where one is
    # given (`idtrack_import.py`: it must be the installed IDTrack's commit, which the label names)
    env = dict(os.environ, PYTHONPATH=CFG.SRC, PYTHONDONTWRITEBYTECODE="1", IDTRACK_ENSEMBL_ACCESS="https")
    a, b = sources.RELEASES[sources.OLD]["ensembl"], sources.RELEASES[sources.NEW]["ensembl"]
    subprocess.run([python, "-m", IA.__name__, graph, folder, str(a), str(b), label] + ([path] if path else []),
                   check=True, env=env)
    read_answers(old, new, folder, label)


def read_answers(old, new, folder, label):
    """`routes/idtrack-<label>/<route>.tsv` from the helper's answers under `idtrack_queries/idtrack-<label>/`: the
    answers of the run's label only, never another label's folder that lies beside."""
    # The later table writes the copy on X of a pseudo-autosomal gene under its id, the copy on Y with `_PAR_Y`; an
    # answer for an earlier row on Y names the later row on Y.
    by_id = by_key(new, "id")
    par_y = set(old.loc[old["gene"].str.endswith("_PAR_Y"), "row"])
    sub = f"idtrack-{label}"
    for route in ("idtrack_strict", "idtrack"):
        t = pd.read_csv(os.path.join(folder, sub, f"{route}.tsv"), sep="\t", dtype=str, keep_default_na=False)
        ans = {}
        for r, best in zip(t["old_row"].astype(int), t["best"]):
            ids = [x for x in best.split(";") if x]
            rows, outside = to_rows(r, ids, by_id, par_y)
            ans[r] = (rows, ids, outside)
        write(out(sub, f"{route}.tsv"), old, ans)
        t.to_csv(out(sub, f"{route}_raw.tsv"), sep="\t", index=False)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--tables", action="store_true")
    ap.add_argument("--record", action="store_true")
    ap.add_argument("--idtrack", action="store_true")
    ap.add_argument("--graph")
    ap.add_argument("--idtrack-python")
    ap.add_argument("--idtrack-path", default="")
    ap.add_argument("--label", help="the run's version label of IDTrack, which names the answers' folders")
    ap.add_argument("--rscript", default="", help="Rscript of an R with HGNChelper (without it, no `upd` route)")
    a = ap.parse_args(argv)
    old, new = F.load_genes(sources.OLD), F.load_genes(sources.NEW)
    new = new.set_index("row", drop=False)
    if a.tables:
        tables(old, new, a.rscript)
    if a.record:
        record(old, new)
    if a.idtrack:
        if not a.label:
            ap.error("--idtrack needs --label")
        idtrack(old, new, a.graph, a.idtrack_python, a.idtrack_path, a.label)
    return 0


if __name__ == "__main__":
    sys.exit(main())
