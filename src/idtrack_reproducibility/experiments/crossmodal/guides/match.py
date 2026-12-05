"""The guides of every library of an organism, matched exactly against the target release's transcripts
(`arrays.seqmatch`; the transcripts are the task `arrays`' files).

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.guides.match <organism> [--force]

Writes `tables/guides/guides_<library>.tsv.gz` (`libraries.COLUMNS`) and `tables/guides/hits_<library>.tsv.gz`
(guide, strand, transcript, gene, gene biotype, primary). A library whose hits exist is skipped unless `--force`.
"""
import argparse
import os
import time

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.arrays import fetch as AF
from idtrack_reproducibility.experiments.crossmodal.arrays import seqmatch as M
from idtrack_reproducibility.experiments.crossmodal.guides import libraries as LB

TASK = "guides"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("organism")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args(argv)
    todo = []
    for lib, org in LB.ORGANISM.items():
        hf = C.tables(TASK, f"hits_{lib}.tsv.gz")
        if org != a.organism or (os.path.exists(hf) and not a.force):
            continue
        g = LB.read(lib)
        C.write_tsv(g, C.tables(TASK, f"guides_{lib}.tsv.gz"))
        todo.append((lib, g, hf))
    if not todo:
        return
    t = time.time()
    tx, seqs = M.load_transcripts(AF.transcripts_files(a.organism))
    print(a.organism, "transcripts", len(tx), round(time.time() - t), "s")
    for lib, g, hf in todo:
        t = time.time()
        h = M.scan(dict(zip(g["guide"], g["sequence"])), tx, seqs)
        C.write_tsv(h[["query", "strand", "transcript", "gene", "gene_biotype", "primary"]], hf)
        print(lib, len(g), "guides", len(h), "hits", round(time.time() - t), "s")


if __name__ == "__main__":
    main()
