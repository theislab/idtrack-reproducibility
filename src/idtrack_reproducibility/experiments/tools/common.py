"""Where the experiment `tools` keeps its data, and what it reads from family G.

The experiment's data lie in `<experiments>/tools/` (the configuration's location `experiments`).

- `raw/<tool>/<version>/<organism>/`: the responses this experiment fetched, laid out as family G's store
  (`families/g/client.RawStore`: each body under its sha256, `index.jsonl` appended, `headers.jsonl`, `passes.jsonl`),
  so that the folder joins G's store whole: a request's id is the hash of its method, URL, parameters and body, so no
  request of one store can collide with another request of the other.
- `runs/<route>/<organism>/`: the answers of each route and their scoring (rebuildable from the stores).
- `tables/`: the tables of the experiment (rebuildable).
"""
import os

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.target import TARGET  # noqa: F401  the release every route answers at (E.TARGET)

ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa")  # the pilot's organisms
# The release Ensembl REST served when family G's store was fetched (`raw/ensembl_rest/<release>/`): a datum of the
# stored responses, which every route of the service answers at; it is the shared target (`TARGET`). The lines are
# family G's, asked to G's release (`families/g/likeforlike.TARGET`): a line whose truth differs between G's release
# and this one is left out for every route and counted (`score.equal_truth`).
REST_RELEASE = 116


def root():
    return os.path.join(CFG.get().experiments, "tools")


def raw_dir(tool, version, organism):
    return os.path.join(root(), "raw", tool, str(version), organism)


def run_dir(route, organism):
    return os.path.join(root(), "runs", route, organism)


def tables_dir():
    d = os.path.join(root(), "tables")
    os.makedirs(d, exist_ok=True)
    return d
