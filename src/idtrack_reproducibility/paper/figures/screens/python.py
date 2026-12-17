"""The lines of Python that Extended Data Figure 11a prints, run, and their output as printed: `python.json`.

The lines (`CODE`) open IDTrack's released human graph, read the older sample of Figure 1 (the first sample of
`experiments.survey.case`) from its 10x feature file as deposited, convert its names to HGNC symbols with the release
inferred from the names themselves, and print the list's date and a few rows. They run as written, in a folder that
holds the two files under their own names, which the lines give (each a link to the file: the graph passed, which
must be the organism's graph whose last release is the target, `target.TARGET`, and the sample's feature file in the
data root, `experiments/survey/raw/<sample>/`), with the package installed (`idtrack`, at the version the record
states); the record holds the lines, what they printed and the package's version.

usage: PYTHONPATH=src python python.py <the released graph file, graph_homo_sapiens_*_max<target>.npz> <data root>
"""
from __future__ import annotations

import contextlib
import io
import json
import os
import sys
import tempfile
from pathlib import Path

from idtrack_reproducibility import target as TG
from idtrack_reproducibility.experiments.survey import case as CASE

HERE = Path(__file__).resolve().parent
RAW = "experiments/survey/raw"
CODE = '''from idtrack import API, read_gene_list
api = API.open("{graph}")
names = read_gene_list("{features}").symbols
table = api.convert_many(names, from_release="infer", to_database="HGNC Symbol")
print(table.provenance.options["dating"])
for name, row in zip(names, table):
    if name in ("GNB2L1", "MEG8", "ATP5E", "C19orf43"):
        print(f"{{name:<9}} {{row.status:<10}} {{', '.join(row.targets())}}")
'''


def main(graph: Path, data: Path) -> None:
    import idtrack

    if not (graph.name.startswith(f"graph_{CASE.ORGANISM}_") and graph.name.endswith(f"_max{TG.TARGET}.npz")):
        raise ValueError(f"{graph.name} is not a graph of {CASE.ORGANISM} whose last release is {TG.TARGET}")
    sample = CASE.SAMPLES[0]
    found = sorted((data / RAW / sample).glob(f"{sample}_*-genes.tsv.gz"))
    if len(found) != 1:
        raise ValueError(f"{sample}: {len(found)} feature files in {RAW}/{sample}, not one")
    features = found[0]
    code = CODE.format(graph=graph.name, features=features.name)
    with tempfile.TemporaryDirectory() as folder:
        os.symlink(graph.resolve(), Path(folder) / graph.name)
        os.symlink(features.resolve(), Path(folder) / features.name)
        here = os.getcwd()
        printed = io.StringIO()
        try:
            os.chdir(folder)
            with contextlib.redirect_stdout(printed):
                exec(compile(code, "<figure>", "exec"), {"__name__": "__figure__"})
        finally:
            os.chdir(here)
    record = {"idtrack": idtrack.__version__, "code": code.rstrip("\n").split("\n"),
              "output": printed.getvalue().rstrip("\n").split("\n")}
    (HERE / "python.json").write_text(json.dumps(record, indent=1, ensure_ascii=False) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
