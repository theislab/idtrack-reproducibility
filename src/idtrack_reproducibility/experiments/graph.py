"""IDTrack's graph of an organism, built once into the experiments' graphs folder (the step `idtrack:graph` of
docs/reproduce.md). Runs in the `idtrack` environment.

    python -m idtrack_reproducibility.experiments.graph --organism homo_sapiens --folder <graphs> [--snapshot <r>]

The snapshot defaults to the target release (`target.py`). `API.build(organism, snapshot, folder)` writes the graph
file (`API.graph_path`) and the tables it is built from into the folder; where the file is there already it is
loaded, not built again, and nothing is fetched. Prints the file and IDTrack's version.
"""
import argparse
import os

from idtrack_reproducibility.target import TARGET


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--folder", required=True)
    ap.add_argument("--snapshot", type=int, default=TARGET)
    a = ap.parse_args(argv)
    from idtrack import API
    from idtrack import _version
    os.makedirs(a.folder, exist_ok=True)
    path = API.graph_path(a.organism, a.snapshot, a.folder)
    if os.path.exists(path):
        API.load(path)
    else:
        API.build(a.organism, a.snapshot, a.folder)
    print(a.organism, path, _version.package_version(), _version.package_commit(), flush=True)


if __name__ == "__main__":
    main()
