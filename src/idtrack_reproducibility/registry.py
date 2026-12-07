"""The registry of published runs, `results.toml` at the repository's root: per benchmark, tree and organism the scored
folder in the data root and the tables made from it (docs/results.md). Only its reader lies here, apart from the
collecting and checking of results (`results.py`), so that a step that reads the registry does not carry the checks
in its code."""
import os
import tomllib


def read(root):
    """The registry `results.toml` under `root`, as a dict."""
    with open(os.path.join(root, "results.toml"), "rb") as fh:
        return tomllib.load(fh)
