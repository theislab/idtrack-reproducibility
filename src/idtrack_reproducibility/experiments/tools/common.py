"""Where the experiment `tools` keeps its data, and what it reads from family G.

The experiment's data lie in `<experiments>/tools/`: `$IDTRACK_REPRO_EXPERIMENTS` if set, else `<data root>/experiments`.

- `raw/<tool>/<version>/<organism>/`: the responses this experiment fetched, laid out as family G's store
  (`families/g/client.RawStore`: each body under its sha256, `index.jsonl` appended, `headers.jsonl`, `passes.jsonl`),
  so that the folder joins G's store whole: a request's id is the hash of its method, URL, parameters and body, so no
  request of one store can collide with another request of the other.
- `runs/<route>/<organism>/`: the answers of each route and their scoring (rebuildable from the stores).
- `tables/`: the tables of the experiment (rebuildable).
"""
import os

from idtrack_reproducibility import config as CFG

ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa")  # the pilot's organisms
TARGET = 115


def root():
    env = os.environ.get("IDTRACK_REPRO_EXPERIMENTS")
    base = env if env else os.path.join(CFG.get().root, "experiments")
    return os.path.join(base, "tools")


def raw_dir(tool, version, organism):
    return os.path.join(root(), "raw", tool, str(version), organism)


def run_dir(route, organism):
    return os.path.join(root(), "runs", route, organism)


def tables_dir():
    d = os.path.join(root(), "tables")
    os.makedirs(d, exist_ok=True)
    return d
