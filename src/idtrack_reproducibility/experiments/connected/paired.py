"""IDTrack's routes less each route compared with them, paired on the same units, from the scored units.

    python -m idtrack_reproducibility.experiments.connected.paired <organism> <idtrack version>

Reads `derived/score/units_<organism>_idtrack-<version>.tsv.gz` (`score.py`: every unit with its truth, stratum,
cluster and every route's class) and writes `derived/score/paired_<organism>_idtrack-<version>.tsv` with its sealed
twin (`<name>_sealed.tsv`; `score.write_halves`: the open half's rows of an organism development read are published,
every other row lies in the twin).

**What a row is.** Per family, stratum, IDTrack's route (`route`: `idtrack_inferred`, `idtrack_recorded`), each other
route (`against`: `release_walk`, `today_table`) and half (`fold`: `fold.halves`, the sealed half and both without the
units on the list of what was seen, `seen_left_out`): on the units whose truth is a gene (each identifier one unit,
`judged_units`), the share right by the route less the share right by the route it is compared with (`difference`,
the one rule of `score.classify`), with a 95 % interval from a bootstrap over the clusters (the gene the identifier was
last attached to, else the identifier, as the summary's; 1,000 draws, seed 20261130, one stream per half), the shares
beside it (`route_right_share`, `against_right_share`) and the units right by one route alone (`right_only_route`,
`right_only_against`). The strata are the units' `stratum` (`main`, an old version of a current accession, a truth on
alternative loci), and, as strata of their own over the `main` units, each record status (`record_status:<status>`).

**Judged units.** The shares of the summaries are over the units whose truth is a gene (`truth_genes`); each unit is
one row of the scored units, so that count is the judged units of the genes' truth. This step stops where a family and
identifier repeat, so that a count of rows is never read as a count of units.

No module of a step imports this one, so a change here makes this step alone stale.
"""
import os
import sys

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import sealed_twin as ST
from idtrack_reproducibility.experiments.connected import common as C
from idtrack_reproducibility.experiments.connected import score as SC

ROUTES = ("idtrack_inferred", "idtrack_recorded")
"""IDTrack's routes, each compared with every route in `AGAINST`."""
AGAINST = ("release_walk", "today_table")
"""The routes compared with IDTrack's (`score.ROUTE_SOURCES`)."""
COLUMNS = ["family", "stratum", "route", "against", "fold", "organism", "units", "judged_units", "seen_left_out",
           "difference", "difference_low", "difference_high", "route_right_share", "against_right_share",
           "right_only_route", "right_only_against"]


def paired_boot(diff, clusters, rng, draws=SC.BOOT):
    """The 95 % interval of the mean of `diff` (one value per unit: 1, 0 or -1) by a bootstrap over `clusters` (each
    cluster drawn with all its units)."""
    df = pd.DataFrame({"d": diff, "c": clusters})
    g = df.groupby("c").d.agg(["sum", "count"])
    s, n = g["sum"].to_numpy(), g["count"].to_numpy()
    if len(s) == 0:
        return float("nan"), float("nan")
    idx = rng.integers(0, len(s), size=(draws, len(s)))
    means = s[idx].sum(1) / np.maximum(n[idx].sum(1), 1)
    return float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975))


def groups(units):
    """[(family, stratum, its units)]: each family by the units' stratum, and its `main` units by record status."""
    out = []
    for (fam, stratum), part in units.groupby(["family", "stratum"]):
        out.append((fam, stratum, part))
    main = units[units.stratum == "main"]
    for (fam, status), part in main.groupby(["family", "record_status"]):
        out.append((fam, f"record_status:{status}", part))
    return out


def one_unit_each(units):
    """Stop where a family and identifier repeat (the module's text, Judged units)."""
    twice = units.duplicated(["family", "identifier"]).sum()
    if twice:
        raise SystemExit(f"{twice} rows repeat a family and identifier: a row is not one unit")


def paired(units, organism):
    """The rows of the paired table (the module's text)."""
    one_unit_each(units)
    rngs = {h: np.random.default_rng(SC.SEED) for h in ("open", "sealed", "both")}
    rows = []
    for fam, stratum, whole in groups(units):
        for half, part, left in ST.frame_halves(whole, SC.EXPERIMENT, "identifier", "fold"):
            genes = part[part.truth_kind == "genes"]
            clusters = genes.cluster.where(genes.cluster != "", genes.identifier).to_numpy()
            for route in ROUTES:
                a = (genes[f"{route}_class"] == "right").to_numpy()
                for against in AGAINST:
                    b = (genes[f"{against}_class"] == "right").to_numpy()
                    n = len(genes)
                    lo, hi = paired_boot(a.astype(int) - b.astype(int), clusters, rngs[half])
                    rows.append(dict(family=fam, stratum=stratum, route=route, against=against, fold=half,
                                     organism=organism, units=len(part), judged_units=ST.judged(genes, "identifier"),
                                     seen_left_out=left,
                                     difference=(a.sum() - b.sum()) / n if n else float("nan"),
                                     difference_low=lo, difference_high=hi,
                                     route_right_share=a.sum() / n if n else float("nan"),
                                     against_right_share=b.sum() / n if n else float("nan"),
                                     right_only_route=int((a & ~b).sum()), right_only_against=int((b & ~a).sum())))
    return pd.DataFrame(rows, columns=COLUMNS)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    organism, version = argv[0], argv[1]
    sd = C.derived_dir("score")
    units = C.read_tsv(os.path.join(sd, f"units_{organism}_idtrack-{version}.tsv.gz"))
    pub = SC.write_halves(paired(units, organism), os.path.join(sd, f"paired_{organism}_idtrack-{version}.tsv"))
    print(f"paired: {len(pub)} published rows of {organism} written to {sd}", flush=True)


if __name__ == "__main__":
    main()
