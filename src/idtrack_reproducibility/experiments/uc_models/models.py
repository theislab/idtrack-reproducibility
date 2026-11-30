"""Read every model of the classifier's registry with the classifier's own loader: its features, classes and weights.

    python -m idtrack_reproducibility.experiments.uc_models.models --data <data> [--shared <root>]   # exp_uc_models.yml

Writes `derived/models/<model>.npz` (features, cell types, the coefficient matrix of the linear model, the scaler's
mean and scale) and `derived/models/models.tsv`: one row per registry entry, with its organism (`organism_of`), the
number of features and cell types, the date and version the registry gives, and the fold of its name.
"""
import argparse
import csv

import numpy as np

from idtrack_reproducibility.experiments.uc_models import layout as LY
from idtrack_reproducibility.experiments.uc_models import sources as S

COLUMNS = ["model", "organism", "features", "cell_types", "date", "version", "details", "source", "fold", "sha256"]


def organism_of(name):
    """The organism a model was trained on, from its name in the registry: models of mouse, pig or macaque cells name
    the species; every other model is of human cells."""
    n = name.lower()
    if "mouse" in n:
        return "mus_musculus"
    if "pig" in n:
        return "sus_scrofa"
    if "macaque" in n:
        return "macaca"
    return "homo_sapiens"


def main(argv=None):
    from celltypist import models as CM
    from idtrack_reproducibility.experiments.uc_models import store as ST
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    LY.add_arguments(ap)
    a = ap.parse_args(argv)
    L = LY.from_args(a)
    rows = []
    for r in S.registry(L):
        name = S.model_name(r)
        path = S.file_of(L, r["url"])
        m = CM.Model.load(path)
        coef = np.asarray(m.classifier.coef_, dtype=np.float32)
        np.savez_compressed(L.derived("models", f"{name}.npz"), features=np.asarray(m.features, dtype=str),
                            cell_types=np.asarray(m.cell_types, dtype=str), coef=coef,
                            mean=np.asarray(m.scaler.mean_, dtype=np.float32),
                            scale=np.asarray(m.scaler.scale_, dtype=np.float32))
        rows.append(dict(model=name, organism=organism_of(name), features=len(m.features), cell_types=len(m.cell_types),
                         date=r.get("date", ""), version=r.get("version", ""), details=r.get("details", ""),
                         source=r.get("source", ""), fold=LY.fold_of(name), sha256=ST.sha256(path)))
        print(name, rows[-1]["organism"], len(m.features), len(m.cell_types), flush=True)
    with open(L.derived("models", "models.tsv"), "w") as fh:
        w = csv.DictWriter(fh, COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
