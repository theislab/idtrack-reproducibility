"""The symbol updaters of experiment `joins`: every name of an organism's primary genes over all releases, asked once of
HGNChelper's `checkGeneSymbols` (human, mouse) and limma's `alias2SymbolTable` (every organism with an org package),
offline (docs/experiments/joins.md, "Routes").

Usage: python -m idtrack_reproducibility.experiments.joins.updaters --organism <o> --rscript <Rscript of environments/g_r.yml>

Writes `experiments/joins/<organism>/updaters.tsv.gz` (symbol, hgnchelper, limma; the packages' versions in
`updaters.json`). An updater's answer replaces a symbol where it gives one; where it gives none the symbol stays as
written (what a user of the updater keeps).
"""
import argparse
import gzip
import json
import os
import subprocess
import tempfile

from idtrack_reproducibility.experiments.record import history as HI
from idtrack_reproducibility.harness import harness_lib as H

UPDATERS = ("hgnchelper", "limma")
HERE = os.path.dirname(os.path.abspath(__file__))


def all_names(org, target=HI.TARGET):
    names = set()
    for r in H.gtf_releases(org):
        if r > target:
            continue
        for x, g in H.gtf_genes(org, r, "primary").items():
            if HI.name_class(g["gene_name"], x) != "unnamed":
                names.add(g["gene_name"])
    return sorted(names)


def load(org):
    """{updater: {symbol: (updated symbols,)}} (a symbol absent or without an answer keeps itself)."""
    p = os.path.join(HI.out_dir("joins", org), "updaters.tsv.gz")  # made by this module's step, not named by a label
    out = {u: {} for u in UPDATERS}
    if not os.path.exists(p):
        return None
    with gzip.open(p, "rt") as fh:
        fh.readline()
        for line in fh:
            s, hg, li = line.rstrip("\n").split("\t")
            if hg:
                out["hgnchelper"][s] = tuple(x.strip() for x in hg.split("///") if x.strip())
            if li:
                out["limma"][s] = (li,)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--rscript", required=True)
    a = ap.parse_args(argv)
    d = HI.out_dir("joins", a.organism)
    names = all_names(a.organism)
    with tempfile.TemporaryDirectory(dir=d) as tmp:
        src, dst = os.path.join(tmp, "symbols.txt"), os.path.join(tmp, "out.tsv")
        with open(src, "w") as fo:
            fo.write("\n".join(names) + "\n")
        subprocess.run([a.rscript, os.path.join(HERE, "updaters.R"), a.organism, src, dst], check=True)
        lines = open(dst).read().splitlines()
    versions = lines[0].lstrip("# ")
    with gzip.open(os.path.join(d, "updaters.tsv.gz.tmp"), "wt") as fo:
        fo.write("\n".join(lines[1:]) + "\n")
    os.replace(os.path.join(d, "updaters.tsv.gz.tmp"), os.path.join(d, "updaters.tsv.gz"))
    with open(os.path.join(d, "updaters.json"), "w") as fo:
        json.dump(dict(organism=a.organism, symbols=len(names), versions=versions), fo, indent=1)
    print(a.organism, len(names), "symbols;", versions)


if __name__ == "__main__":
    main()
