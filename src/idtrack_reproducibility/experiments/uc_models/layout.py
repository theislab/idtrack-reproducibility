"""Where the uc_models experiment's files lie (docs/experiments/uc_models.md, "What is stored").

    <data>/experiments/uc_models/
        raw/                  the store: every file fetched or imported, kept for good, with raw/INDEX.tsv (store.py)
        derived/              rebuildable from raw/ and the shared stores:
            models/           each classifier model's features and weights (models.tsv.gz), the registry's rows
            deposits/<unit>/  a deposit read into one form: counts.npz (cells x genes), genes.tsv, cells.tsv
            dating/           the overlap dating of every list (no graph)
            routes/           per list and route: each column's answer (one schema, routes.COLUMNS)
            answers/          IDTrack's answers, named by the package's version
            labels/           the classifier's labels per cell, route and model
            tables/           the experiment's tables

Steps read the other experiments' stores and the truth folder of the benchmarks' data root through `shared`
(`--shared`, by default the same data root): `<shared>/experiments/vocabularies/` (the models' vocabularies, the
portal's pinned gene tables, the presence tables of every release), `<shared>/experiments/authority_record/tables/`
(the committee's dated symbols) and `<shared>/truth/<organism>/` (Ensembl's gene tables and history).
"""
import hashlib
import os

FOLD_SALT = "idtrack-fold-2026-11-30:"


def fold_of(unit):
    """`sealed` when the first eight hexadecimal digits of sha256(salt + unit) are odd, else `open`."""
    return "sealed" if int(hashlib.sha256((FOLD_SALT + unit).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"


def pair_fold(*units):
    """A pair (a model and a deposit, two deposits) is sealed when either member is."""
    return "sealed" if any(fold_of(u) == "sealed" for u in units) else "open"


class Layout:
    def __init__(self, data, shared=None):
        self.data = os.path.abspath(data)
        self.shared = os.path.abspath(shared or data)
        self.base = os.path.join(self.data, "experiments", "uc_models")

    def raw(self, *parts):
        return os.path.join(self.base, "raw", *[str(p) for p in parts])

    def derived(self, *parts):
        p = os.path.join(self.base, "derived", *[str(p) for p in parts])
        os.makedirs(os.path.dirname(p), exist_ok=True)
        return p

    def vocab(self, *parts):
        return os.path.join(self.shared, "experiments", "vocabularies", *[str(p) for p in parts])

    def authority(self, *parts):
        return os.path.join(self.shared, "experiments", "authority_record", "tables", *[str(p) for p in parts])

    def truth(self, *parts):
        return os.path.join(self.shared, "truth", *[str(p) for p in parts])


def add_arguments(ap):
    ap.add_argument("--data", required=True, help="the data root that holds experiments/uc_models/")
    ap.add_argument("--shared", help="the data root that holds the other experiments' stores and truth/ (default: --data)")


def from_args(a):
    return Layout(a.data, a.shared)
