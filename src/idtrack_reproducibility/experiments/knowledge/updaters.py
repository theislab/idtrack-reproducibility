"""The symbol updaters' answers for every distinct symbol of the entries table, and the check of the toolkit's rule
against the service it asks.

Usage:
    python -m idtrack_reproducibility.experiments.knowledge.updaters run --rscript <Rscript>
    python -m idtrack_reproducibility.experiments.knowledge.updaters check [--sample 300]

`run` writes
- `updaters/r_tools.tsv.gz` (updaters.R: HGNChelper's `checkGeneSymbols`, limma's `alias2SymbolTable` and
  `alias2Symbol`, with the tools' versions in `r_tools.tsv.meta`), and
- `updaters/seurat_rules.tsv.gz`: the toolkit's `UpdateSymbolList` rule computed from HGNC's complete set (the data
  root's current file): `seurat_today` (the function as shipped since 2021: a symbol listed as previous symbol by
  exactly one HGNC entry is replaced by that entry's approved symbol, whether or not the symbol is itself approved)
  and `seurat_2019` (the function as it stood when the updated cell-cycle object was made, commit d28233a of
  2019-09-13: the same search for alias symbols and for previous symbols; the symbol is replaced when the two searches
  together found exactly one symbol). HGNC's search ignores letter case; so does the rule.

`check` asks HGNC's REST service (`/fetch/prev_symbol/<symbol>`, the address the function asks) for every symbol the
`seurat_today` rule changes among the approved symbols and for a seeded sample of the approved symbols it leaves
alone; each response is kept in the store (`raw/hgnc_rest/prev_symbol/`), and the agreement is written to
`updaters/seurat_rest_check.tsv`.
"""
import argparse
import collections
import gzip
import json
import os
import random
import subprocess
import urllib.parse

from idtrack_reproducibility.experiments.knowledge import fetch as F
from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.knowledge import paths as P

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261130


def symbols():
    from idtrack_reproducibility.experiments.knowledge.answers import questions

    return sorted({s for s, _ in questions()})


def seurat_rule(symbol, hg, rule):
    """The symbol the toolkit's function returns for `symbol` (itself when it finds no single replacement)."""
    u = symbol.upper()
    found = []
    types = ("prev",) if rule == "seurat_today" else ("alias", "prev")
    for t in types:
        hits = (hg.prev if t == "prev" else hg.alias).get(u, set())
        if len(hits) == 1:
            found.append(hg.symbol[next(iter(hits))])
    return found[0] if len(found) == 1 else symbol


def run(rscript):
    syms = symbols()
    os.makedirs(P.updaters(), exist_ok=True)
    lst = P.updaters("symbols.txt")
    with open(lst, "w") as fh:
        fh.write("\n".join(syms) + "\n")
    tmp = P.updaters("r_tools.tsv")
    subprocess.run([rscript, os.path.join(HERE, "updaters.R"), lst, tmp], check=True)
    with open(tmp, "rb") as src, gzip.open(tmp + ".gz", "wb") as dst:
        dst.write(src.read())
    os.replace(tmp + ".meta", P.updaters("r_tools.tsv.meta"))
    for ext in ("org_alias", "org_symbol"):
        with open(f"{tmp}.{ext}", "rb") as src, gzip.open(P.updaters(f"org_hs_{ext[4:]}.tsv.gz"), "wb") as dst:
            dst.write(src.read())
        os.remove(f"{tmp}.{ext}")
    os.remove(tmp)
    hg = N.Hgnc()
    with gzip.open(P.updaters("seurat_rules.tsv.gz"), "wt") as fh:
        fh.write("symbol\tseurat_today\tseurat_2019\n")
        for s in syms:
            fh.write(f"{s}\t{seurat_rule(s, hg, 'seurat_today')}\t{seurat_rule(s, hg, 'seurat_2019')}\n")
    print(len(syms), "symbols")


def rest_name(symbol):
    """The store's name of HGNC REST's answer for the genes whose previous symbol is `symbol`."""
    return f"hgnc_rest/prev_symbol/{urllib.parse.quote(symbol, safe='')}.json"


def check(sample):
    F.PAUSE = 0.5  # HGNC documents 10 requests per second; one request every half second
    hg = N.Hgnc()
    changed = sorted(s for s in hg.approved if seurat_rule(s, hg, "seurat_today") != s)
    rest = sorted(s for s in hg.approved if seurat_rule(s, hg, "seurat_today") == s)
    random.Random(SEED).shuffle(rest)
    rows, failed = [], []
    for kind, syms in (("changed", changed), ("unchanged_sample", sorted(rest[:sample]))):
        for s in syms:
            name = rest_name(s)
            url = f"https://rest.genenames.org/fetch/prev_symbol/{urllib.parse.quote(s, safe='')}"
            r = F.get(name, url, f"HGNC REST: entries whose previous symbol is {s}", headers={"Accept": "application/json"})
            if r["status"] != "200":
                # the service's answer that it holds no such record is a verdict; any other failure decides nothing
                if F.failure(r["status"]) != "absent":
                    failed.append(f"{s}: {r['status']}")
                rows.append((kind, s, seurat_rule(s, hg, "seurat_today"), "", "fetch_failed"))
                continue
            d = json.load(open(P.raw(name)))
            docs = d["response"]["docs"]
            service = docs[0]["symbol"] if d["response"]["numFound"] == 1 else s
            mine = seurat_rule(s, hg, "seurat_today")
            rows.append((kind, s, mine, service, "agree" if mine == service else "differ"))
    if failed:
        raise SystemExit(f"knowledge: HGNC's REST service could not be had for {failed}; the attempts are kept under "
                         "raw/failed/: submit the step again")
    with open(P.updaters("seurat_rest_check.tsv"), "w") as fh:
        fh.write("kind\tsymbol\trule_from_file\tservice\tverdict\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    c = collections.Counter((r[0], r[4]) for r in rows)
    print(dict(c))


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    a1 = sub.add_parser("run")
    a1.add_argument("--rscript", required=True)
    a2 = sub.add_parser("check")
    a2.add_argument("--sample", type=int, default=300)
    a = ap.parse_args(argv)
    run(a.rscript) if a.cmd == "run" else check(a.sample)


if __name__ == "__main__":
    main()
