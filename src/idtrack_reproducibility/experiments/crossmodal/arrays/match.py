"""The probes of every chosen platform of an organism, matched exactly against Ensembl 115's transcripts (seqmatch).

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.arrays.match <organism> [--force]

The probes of each platform (`tables/arrays/probes_<GPL>.tsv.gz`, read by `fetch`) are matched; the exact hits of
every probe are written to `tables/arrays/hits_<GPL>.tsv.gz` (probe, strand, transcript, gene, gene biotype, primary). A platform whose hits
exist is skipped unless `--force`.
"""
import argparse
import os
import time

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.arrays import fetch as F
from idtrack_reproducibility.experiments.crossmodal.arrays import seqmatch as M

TASK = "arrays"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("organism")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args(argv)
    chosen, _ = F.choose(a.organism)
    todo = []
    for c in chosen:
        gpl = c["gpl"]
        hf = C.tables(TASK, f"hits_{gpl}.tsv.gz")
        if os.path.exists(hf) and not a.force:
            continue
        todo.append((gpl, C.read_tsv(F.probes_path(gpl)), hf))
    if not todo:
        return
    t = time.time()
    tx, seqs = M.load_transcripts(F.transcripts_files(a.organism))
    print(a.organism, "transcripts", len(tx), round(time.time() - t), "s")
    for gpl, p, hf in todo:
        t = time.time()
        h = M.scan(dict(zip(p["probe"], p["sequence"])), tx, seqs)
        C.write_tsv(h[["query", "strand", "transcript", "gene", "gene_biotype", "primary"]], hf)
        print(gpl, len(p), "probes", len(h), "hits", round(time.time() - t), "s")


if __name__ == "__main__":
    main()
