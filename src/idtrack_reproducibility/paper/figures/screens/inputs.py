"""The two lists that Extended Data Figure 10d joins in the web app, written beside this file.

`renamed_older.tsv` and `renamed_newer.tsv`: the renamed genes among the largest fold differences of Figure 1a (the
two samples of the series the paper opens on, `experiments.survey.case`), one line per gene in the order of its first
rank: its name in the older sample (in the newer), and that sample's molecules of it, summed over the cells of the
sample's matrix as deposited; equal to the count of the repository's record of the two samples wherever the record
holds the name (checked).

Both samples' files are read from the data root (`experiments/survey/raw/<sample>/`, the one feature file and the one
matrix of each), the genes from the repository's record.

usage: PYTHONPATH=src python inputs.py <repository> <data root>
"""
from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

from idtrack_reproducibility.experiments.survey import case as CASE

HERE = Path(__file__).resolve().parent
RAW = "experiments/survey/raw"
SAMPLES = dict(zip(("older", "newer"), CASE.SAMPLES))
"""The two samples, older first; each one's 10x files lie in the data root as deposited, `<sample>_<name>-genes.tsv.gz`
and `<sample>_<name>-matrix.mtx.gz`."""
INSTANCE = f"results/experiments/survey/records/census/instance_{CASE.SERIES}.json"


def deposited(data: Path, side: str, kind: str) -> Path:
    """The one file of a kind (`genes.tsv.gz`, `matrix.mtx.gz`) of a sample, as deposited."""
    sample = SAMPLES[side]
    files = sorted((data / RAW / sample).glob(f"{sample}_*-{kind}"))
    if len(files) != 1:
        raise ValueError(f"{sample}: {len(files)} files *-{kind} in {RAW}/{sample}, not one")
    return files[0]


def features(data: Path, side: str) -> list[tuple[str, str]]:
    with gzip.open(deposited(data, side, "genes.tsv.gz"), "rt") as handle:
        return [tuple(line.rstrip("\n").split("\t")[:2]) for line in handle]


def molecules(data: Path, side: str) -> list[float]:
    """Each feature's molecules, summed over the sample's cells."""
    sums = [0.0] * len(features(data, side))
    with gzip.open(deposited(data, side, "matrix.mtx.gz"), "rt") as handle:
        for line in handle:
            if not line.startswith("%"):
                break  # the size line
        for line in handle:
            row, _, value = line.split()
            sums[int(row) - 1] += float(value)
    return sums


def renamed(repository: Path) -> tuple[dict, list[tuple[str, str, str]]]:
    """The record's top rows, and each renamed gene once, by its first rank: (gene id, older name, newer name)."""
    top = json.loads((repository / INSTANCE).read_text())["measures"]["log2_ratio"]["top"]
    genes: dict[str, tuple[int, str, str]] = {}
    for name, row in sorted(top.items(), key=lambda item: item[1]["rank"]):
        if not row["one_gene_two_names"]:
            continue
        side = "older" if row["molecules"]["older"] > 0 else "newer"
        other = row["other_names"][0]
        older, newer = (name, other) if side == "older" else (other, name)
        genes.setdefault(row["ids"][side][0], (row["rank"], older, newer))
    return top, [(gene, older, newer) for gene, (_, older, newer) in sorted(genes.items(), key=lambda g: g[1][0])]


def main(repository: Path, data: Path) -> None:
    top, genes = renamed(repository)
    for side, column in (("older", 1), ("newer", 2)):
        rows = features(data, side)
        counts = dict(zip((gene for gene, _ in rows), zip((name for _, name in rows), molecules(data, side))))
        out = []
        for gene in genes:
            name, count = counts[gene[0]]
            if name != gene[column]:
                raise ValueError(f"{gene[0]} is {name} in the {side} sample, not {gene[column]}")
            if name in top and top[name]["molecules"][side] and int(count) != int(top[name]["molecules"][side]):
                raise ValueError(f"{name}: {count} molecules, the record has {top[name]['molecules'][side]}")
            out.append(f"{name}\t{int(count)}")
        (HERE / f"renamed_{side}.tsv").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
