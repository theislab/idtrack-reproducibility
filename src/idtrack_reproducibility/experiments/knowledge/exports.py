"""The two tables of the store that R exports (docs/experiments/knowledge.md, "How to run"): the toolkit's shipped
cell-cycle lists and genefu's signatures and cohorts.

    python -m idtrack_reproducibility.experiments.knowledge.exports --rscript <Rscript> [--force]

- `tables/seurat_cc.tsv` (with `.meta`, the toolkit's version): `seurat_cc.R` on the Seurat that the Rscript's R
  holds (the R environment of the tool comparison, `environments/g_r.yml`, Seurat 5.5.1);
- `tables/genefu/`: genefu's source tarball of the store (`raw/genefu_2.46.0.tar.gz`) extracted into
  `tables/genefu_extract/` (its `genefu/data/*.rda`), and `genefu_export.R` on those data files.

A table that is there is not made again unless `--force` is given. Reads only the store and the R packages; no network.
"""
import argparse
import os
import subprocess
import sys
import tarfile

from idtrack_reproducibility.experiments.knowledge import paths as P

HERE = os.path.dirname(os.path.abspath(__file__))
GENEFU = "genefu_2.46.0.tar.gz"


def extract(tarball, dest):
    """genefu's `data/` of the source tarball, extracted into `dest` (members under `genefu/data/` only)."""
    with tarfile.open(tarball) as t:
        members = [m for m in t.getmembers() if m.isfile() and m.name.startswith("genefu/data/")]
        t.extractall(dest, members=members, filter="data")
    return os.path.join(dest, "genefu", "data")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--rscript", required=True, help="the Rscript of an R with Seurat (environments/g_r.yml)")
    ap.add_argument("--force", action="store_true", help="make both tables again where they are there")
    a = ap.parse_args(argv)
    os.makedirs(P.tables(), exist_ok=True)
    cc = P.tables("seurat_cc.tsv")
    if a.force or not os.path.exists(cc):
        subprocess.run([a.rscript, os.path.join(HERE, "seurat_cc.R"), cc], check=True)
        print("written", cc, flush=True)
    out = P.tables("genefu")
    if a.force or not os.path.exists(os.path.join(out, "pam50_centroids.tsv")):
        data = extract(P.raw(GENEFU), P.tables("genefu_extract"))
        subprocess.run([a.rscript, os.path.join(HERE, "genefu_export.R"), data, out], check=True)
        print("written", out, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
