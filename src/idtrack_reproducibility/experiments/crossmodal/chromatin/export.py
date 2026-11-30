"""The chromatin tool's gene annotations as tables: `tables/chromatin/annotation_<organism>.tsv`.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.chromatin.export --rscript <Rscript>

The annotations are R data files; `export.R` (run by an R with GenomicRanges, `environments/g_r.yml`) writes each one's
genes with their coordinates, NCBI gene id and symbol.
"""
import argparse
import os
import subprocess
import sys

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.chromatin import fetch as F

HERE = os.path.dirname(os.path.abspath(__file__))


def table(organism):
    return C.tables("chromatin", f"annotation_{organism}.tsv")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--rscript", required=True)
    a = ap.parse_args(argv)
    for org, name in F.ANNOTATIONS.items():
        out = C.ensure_dir(table(org))
        p = subprocess.run([a.rscript, os.path.join(HERE, "export.R"), C.raw("chromatin", F.annotation_path(name)),
                            name, out + ".tmp"], capture_output=True, text=True)
        if p.returncode:
            sys.exit(p.stderr)
        os.replace(out + ".tmp", out)
        print(p.stdout.strip())


if __name__ == "__main__":
    main()
