"""The statements of experiments `record` and `joins`, read back from their tables (docs/experiments/record.md,
"Facts"): each with its count, its total, its interval and the table it comes from.

Usage: python -m idtrack_reproducibility.experiments.record.facts --organism <o> [--cohort <release>]

Writes `experiments/record/<organism>/facts.tsv` (statement, n, total, share, lo, hi, source) and prints it. IDTrack's
routes are read on the open half of the fold only.
"""
import argparse
import os

import pandas as pd

from idtrack_reproducibility.experiments.record import history as HI
from idtrack_reproducibility.harness import harness_lib as H

YEARS = (5, 10)


def rows_share(name, n, tot, source):
    lo, hi = H.wilson(n, tot) if tot else (float("nan"), float("nan"))
    return dict(statement=name, n=int(n), total=int(tot), share=round(n / tot, 4) if tot else "", lo=round(lo, 4),
                hi=round(hi, 4), source=source)


def fates_facts(d, cohort):
    f = pd.read_csv(os.path.join(d, "fates_summary.tsv"), sep="\t")
    out = []
    for unit in ("gene_id", "symbol"):
        for st in ("all", "protein_coding|names:named", "names:named", "studied:top1000", "studied:pubs_gt100",
                   "protein_coding|studied:top1000"):
            if unit == "gene_id" and st.startswith("protein_coding|names"):
                st = "group:protein_coding"
            x = f[(f.release == cohort) & (f.unit == unit) & (f.stratum == st)]
            for _, r in x.iterrows():
                out.append(rows_share(f"{unit}s of {cohort}, {st}: {r.fate} at {r.target}", r.n, r.total,
                                      "fates_summary.tsv"))
    return out


def joins_facts(org):
    import glob
    parts = sorted(glob.glob(os.path.join(HI.out_dir("joins", org), "pairs*.tsv.gz")))
    if not parts:
        return []
    x = pd.concat(pd.read_csv(p, sep="\t", usecols=["r1", "r2", "years_apart", "assembly_change", "list", "gene_set", "stratum",
                                         "route", "asked", "kept", "kept_with_others", "swapped", "kept_t2",
                                         "swapped_t2", "swapped_by_place", "harm", "restored"]) for p in parts)
    x = x[(x.list == "all") & (x.assembly_change == 0)]
    out = []
    for yrs in YEARS:
        w = x[(x.years_apart - yrs).abs() <= 0.5]
        for gs in ("all", "protein_coding"):
            for route in ("id", "symbol", "release_aware", "recipe", "idtrack"):
                st = "fold:open" if route.startswith("idtrack") else "all:all"
                s = w[(w.gene_set == gs) & (w.stratum == st) & (w.route == route)]
                if s.empty:
                    continue
                kept = (s.kept + s.kept_t2) / s.asked
                wrong = (s.swapped + s.swapped_t2 + s.kept_with_others + s.swapped_by_place) / s.asked
                out.append(dict(statement=f"within one assembly, {yrs}+-0.5 years apart, {gs}, route {route} ({st}): "
                                          f"kept share median {kept.median():.4f} (min {kept.min():.4f}, max "
                                          f"{kept.max():.4f}); wrong-row share median {wrong.median():.5f} (max "
                                          f"{wrong.max():.5f}); over {len(s)} pairs",
                                n=int(s.kept.sum() + s.kept_t2.sum()), total=int(s.asked.sum()), share="", lo="",
                                hi="", source="joins pairs.tsv.gz"))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--cohort", type=int, default=None)
    a = ap.parse_args(argv)
    d = HI.out_dir("record", a.organism)
    cohort = a.cohort or min(H.gtf_releases(a.organism))
    out = fates_facts(d, cohort) + joins_facts(a.organism)
    pd.DataFrame(out).to_csv(os.path.join(d, "facts.tsv"), sep="\t", index=False)
    for r in out:
        print(r["statement"], r["n"], r["total"], r["share"], sep="\t")


if __name__ == "__main__":
    main()
