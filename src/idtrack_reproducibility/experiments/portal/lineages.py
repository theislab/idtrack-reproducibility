"""The lineage units of the portal's truth (`truth.build`), in a module of its own: the fold's check of the drawn
lineages (`experiments/lineage_check.py`) reads them, and nothing here imports the portal's store or fetch code."""
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.harness import harness_lib as H


class Lineages:
    """Gene ids joined by Ensembl's recorded gene events (the target release's core database): the lineage's unit is
    the fold's (`fold.lineage_units`: its smallest gene id as drawn with the fold on the `drawn` record,
    `fold.drawn_pairs`, with the core's `sessions`); an id no event names is its own unit."""

    def __init__(self, events, sessions, drawn):
        self.units = FO.lineage_units(((o, n, H.rel_int(sessions[s]["new_release"])) for o, _, n, _, s, _ in events),
                                      drawn)

    def unit(self, x):
        return self.units.get(x, x)
