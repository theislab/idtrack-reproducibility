"""The names of the recount experiment's families of units, one unit per library (`steps.py` declares them). It
holds no declaration, so that a step of another experiment that waits for a family (the stricter row's truths,
`experiments/stricter.py`) has no declaration of the recount experiment in its code."""
from idtrack_reproducibility.experiments.recount import sources as S


def units_of(family, experiment=False):
    """The names of the family's units (`recount:<name>` with `experiment`), one per library."""
    return tuple(("recount:" if experiment else "") + f"{family}_{lib}" for lib in S.LIBRARIES)
