"""The folder in which the analyses made after the opening of the held-out half store what they compute from the
experiments' records (docs/paper.md, "The table of analyses made after the opening"): laid out as the configuration's
experiments location (`<store>/<experiment>/...`, beside the experiment's own records), so that a run against the data
root writes there and a run elsewhere writes the same files under another folder.

The folder is, in order: the argument `--store` of the analysis' command; else the variable
`IDTRACK_REPRO_AFTER_STORE`; else the configuration's experiments location (README, "Configuration"). The analyses
read the experiments' records from the configuration's data root in every case: only what they write moves."""

from __future__ import annotations

import os

VARIABLE = "IDTRACK_REPRO_AFTER_STORE"
"""The variable naming the folder where no argument names it."""


def root(store: str | None = None) -> str:
    """The folder: `store` where given, else the variable `VARIABLE`, else the configuration's experiments
    location."""
    if store:
        return os.path.abspath(store)
    if os.environ.get(VARIABLE):
        return os.path.abspath(os.environ[VARIABLE])
    from idtrack_reproducibility import config as CFG

    return os.path.abspath(CFG.get().experiments)


def path(*parts: str, store: str | None = None) -> str:
    """`<root>/<parts>`: a file or folder of an analysis in the folder (`root`)."""
    return os.path.join(root(store), *parts)
