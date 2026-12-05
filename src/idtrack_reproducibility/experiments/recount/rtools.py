"""The symbol updaters' answers of every pair of an organism, by R (`updaters.R`, family G's R environment).

    python -m idtrack_reproducibility.experiments.recount.rtools --organism <organism> --rscript <Rscript>
        [--a 93 --b 116] [--force]

For every pair of the organism (`sources.pairs`), or the one given, runs `updaters.R` on the pair's
`routes/<organism>/<a>_<b>/a_genes.tsv` (written by the step `names`), which writes `updaters/hgnchelper.tsv`,
`updaters/limma.tsv` and `updaters/versions.tsv`; a pair whose updaters are there is skipped unless `--force`. The step
`routes` matches the updated symbols to b's names.
"""
import argparse
import os
import subprocess

from idtrack_reproducibility.experiments.recount import run as RN
from idtrack_reproducibility.experiments.recount import sources as S

HERE = os.path.dirname(os.path.abspath(__file__))
SPECIES = {"homo_sapiens": "Hs", "mus_musculus": "Mm"}


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.recount.rtools")
    ap.add_argument("--organism", required=True)
    ap.add_argument("--rscript", required=True)
    ap.add_argument("--a", type=int)
    ap.add_argument("--b", type=int)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args(argv)
    for x, y in ([(a.a, a.b)] if a.a and a.b else S.pairs(a.organism)):
        folder = RN.routes_dir(a.organism, x, y)
        if os.path.exists(os.path.join(folder, "updaters", "versions.tsv")) and not a.force:
            continue
        subprocess.run([a.rscript, os.path.join(HERE, "updaters.R"), folder, SPECIES[a.organism]], check=True)


if __name__ == "__main__":
    main()
