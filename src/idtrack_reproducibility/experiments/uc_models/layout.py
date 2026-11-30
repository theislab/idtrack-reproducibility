"""Where the uc_models experiment's files lie (docs/experiments/uc_models.md, "What is stored"), read from the
configuration (`CFG.get().experiments`, `CFG.get().truth`).

    <experiments>/uc_models/
        raw/                  the store: every file fetched or imported, kept for good, with raw/INDEX.tsv (store.py)
        derived/              rebuildable from raw/ and the other experiments' stores:
            models/           each classifier model's features and weights, models.tsv
            perturb/          the screen's genes, conditions and scored genes
            geo/frame.tsv     every candidate public deposit with its decision
            deposits/<unit>/  a deposit read into one form: counts.npz (cells x genes), genes.tsv, cells.tsv
            lists/            each list: its lines, its vocabulary, what it is (routes.py)
            dating/           the overlap dating of every list (no graph)
            routes/           per list: every route's token per line (one schema, routes.COLUMNS)
            questions/        IDTrack's questions of the open lists
            answers/<label>/  IDTrack's answers, per list
            labels/           the classifier's labels per cell, route and control seed
            tables/           the experiment's tables

Steps read other experiments' stores in the experiments location: `vocabularies/` (the models' vocabularies, the
portal's pinned gene tables, the presence tables of every release), `authority_record/tables/` (the committee's dated
symbols), `survey/records/` (the universe of GEO's single-cell series); and Ensembl's gene tables and history in the
truth location. The vocabularies experiment's readers take the data root and read `<data root>/experiments/
vocabularies/`: they are given the folder above the experiments location, which is the data root while the location
keeps its default place (docs/data.md, "Layout").
"""
import os

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.fold import fold as fold_of  # noqa: F401  (the shared fold)


def pair_fold(*units):
    """A pair (a model and a deposit, two deposits) is sealed when either member is."""
    return "sealed" if any(fold_of(u) == "sealed" for u in units) else "open"


class Layout:
    def __init__(self, experiments=None, truth=None):
        cfg = CFG.get() if experiments is None or truth is None else None
        self.experiments = os.path.abspath(experiments or cfg.experiments)
        self.truth_root = os.path.abspath(truth or cfg.truth)
        self.base = os.path.join(self.experiments, "uc_models")
        self.data_root = os.path.dirname(self.experiments)  # what the vocabularies experiment's readers take

    def raw(self, *parts):
        return os.path.join(self.base, "raw", *[str(p) for p in parts])

    def derived(self, *parts):
        p = os.path.join(self.base, "derived", *[str(p) for p in parts])
        os.makedirs(os.path.dirname(p), exist_ok=True)
        return p

    def other(self, experiment, *parts):
        return os.path.join(self.experiments, experiment, *[str(p) for p in parts])

    def vocab(self, *parts):
        return self.other("vocabularies", *parts)

    def authority(self, *parts):
        return self.other("authority_record", "tables", *parts)

    def truth(self, *parts):
        return os.path.join(self.truth_root, *[str(p) for p in parts])


def add_arguments(ap, force=False):
    """The places come from the configuration; `--force` makes a step that skips stored outputs make them again."""
    if force:
        ap.add_argument("--force", action="store_true", help="make every output again, even where it is stored")


def from_args(a=None):
    return Layout()
