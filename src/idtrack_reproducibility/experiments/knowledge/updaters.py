"""The symbol updaters' answers for every distinct symbol of the entries table.

Usage:
    python -m idtrack_reproducibility.experiments.knowledge.updaters run --rscript <Rscript>

`run` writes
- `updaters/r_tools.tsv.gz` (updaters.R: HGNChelper's `checkGeneSymbols`, limma's `alias2SymbolTable` and
  `alias2Symbol`, with the tools' versions in `r_tools.tsv.meta`), and
- `updaters/seurat_rules.tsv.gz`: the toolkit's `UpdateSymbolList` rule computed from HGNC's complete set (the data
  root's current file): `seurat_today` (the function as shipped since 2021: a symbol listed as previous symbol by
  exactly one HGNC entry is replaced by that entry's approved symbol, whether or not the symbol is itself approved)
  and `seurat_2019` (the function as it stood when the updated cell-cycle object was made, commit d28233a of
  2019-09-13: the same search for alias symbols and for previous symbols; the symbol is replaced when the two searches
  together found exactly one symbol). HGNC's search ignores letter case; so does the rule.

The check of the toolkit's rule against the service it asks is `rest_check`, a module of its own: this one fetches
nothing and imports no fetch code, so the steps that read `seurat_rule` (recount's routes among them) do not depend on
how a fetch is done.
"""
import argparse
import gzip
import os
import subprocess

from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.knowledge import paths as P

HERE = os.path.dirname(os.path.abspath(__file__))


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


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    a1 = sub.add_parser("run")
    a1.add_argument("--rscript", required=True)
    a = ap.parse_args(argv)
    run(a.rscript)


if __name__ == "__main__":
    main()
