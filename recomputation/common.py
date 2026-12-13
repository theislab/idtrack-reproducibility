"""What the scripts of the recomputation share: where the data root, this repository, a run's output folder and the
stated values are (docs/recomputation.md).

The recomputation reads the stored answers, tables and records by its own means: nothing of `idtrack_reproducibility`
is imported here or by any script of this folder, and the benchmark's code imports nothing of this folder. `run.py`
sets the locations for a run through the variables below; a script run on its own reads the same variables.

    RECOMPUTE_DATA     the data root (default: `[data] root` of the configuration, the first of $IDTRACK_REPRO_CONFIG
                       and ./idtrack-repro.toml, read relative to the file's folder; then $IDTRACK_REPRO_DATA_ROOT)
    RECOMPUTE_OUT      the folder a group's scripts write into (default: ./recomputation-out/<group>)
    RECOMPUTE_VALUES   the stated values as the repository's reader writes them (`idtrack-repro paper values`):
                       its values.json (default: <RECOMPUTE_OUT>/../values/generated/values.json)
"""
from __future__ import annotations

import json
import os
import tomllib
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
"""This repository: its published tables (`results/`) and the experiments' declared files (`src/.../experiments/`)
are read from here, as the stored records are read from the data root."""


def _configured_root() -> Path | None:
    for name in (os.environ.get("IDTRACK_REPRO_CONFIG"), "idtrack-repro.toml"):
        if name and Path(name).is_file():
            path = Path(name).resolve()
            root = tomllib.loads(path.read_text(encoding="utf-8")).get("data", {}).get("root")
            if root is not None:
                return (path.parent / root).resolve()
    return None


def data_root() -> Path:
    given = os.environ.get("RECOMPUTE_DATA")
    if given:
        return Path(given).resolve()
    root = _configured_root()
    if root is not None:
        return root
    given = os.environ.get("IDTRACK_REPRO_DATA_ROOT")
    return Path(given).resolve() if given else REPO / "data"


def out_folder(group: str) -> Path:
    given = os.environ.get("RECOMPUTE_OUT")
    folder = Path(given) if given else Path("recomputation-out") / group
    folder.mkdir(parents=True, exist_ok=True)
    return folder.resolve()


def values_file(out: Path) -> Path:
    given = os.environ.get("RECOMPUTE_VALUES")
    return Path(given) if given else out.parent / "values" / "generated" / "values.json"


def stated_values(out: Path) -> dict:
    """Every stated number as the repository's reader printed it: key -> {raw, text, plain, file, ...}."""
    return json.loads(values_file(out).read_text(encoding="utf-8"))


DATA = data_root()
"""The data root (read only: no script of this folder writes into it)."""
