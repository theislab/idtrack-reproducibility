"""The fine-tuning arms' inputs of two labels of IDTrack, compared row by row.

    python -m idtrack_reproducibility.experiments.uc_models.arms_compare --stored <label> --label <label>

The six fine-tuning runs are the costly part of the experiment (a GPU each). Whether the runs stored under one label of
IDTrack stand for another is decided by their inputs (docs/experiments/uc_models.md, "The fine-tuning arms"): this
step reads `derived/finetune/<stored>/arms.tsv` and `derived/finetune/<label>/arms.tsv` (`arms.py`) and

- stops where the two do not hold the same rows in the same order (by `line` and `gene_id`) or where the arm that does
  not read IDTrack (`exact`) differs on any row: the two are then not inputs of the same experiment;
- writes `derived/finetune/<label>/arms_against_<stored>.tsv`: every row where the arm that reads IDTrack (`read`)
  differs, with the gene's symbol, both tokens (`read_stored`, `read`), where each comes from (`read_from_stored`,
  `read_from`), whether the gene is a target and its perturbed cells;
- writes `derived/finetune/<label>/arms_against_<stored>_summary.tsv`, one row: the rows compared, the rows differing,
  the differing rows that are a target or carry perturbed cells, and whether every token of `read` is equal.

The stored runs stand where every token of `read` is equal; otherwise the list is the input of a decision recorded by
whoever runs the experiment, never taken here; the arm `exact` stands in every case.
"""
import argparse

from idtrack_reproducibility.experiments.uc_models import layout as LY
from idtrack_reproducibility.experiments.uc_models.arms import _tsv, _write

COLUMNS = ("line", "gene_id", "symbol", "read_stored", "read", "read_from_stored", "read_from", "target", "cells")


class NotTheSameExperiment(ValueError):
    """Two tables of the arms' inputs that are not inputs of the same experiment."""


def compare(stored, rows):
    """The rows of `rows` (the arms' inputs of a label) whose token in the arm `read` differs from `stored`'s (the
    inputs of the stored runs' label), and the summary. Raises `NotTheSameExperiment` where the two tables do not
    hold the same genes in the same order or where the arm `exact` differs on a row."""
    if len(stored) != len(rows):
        raise NotTheSameExperiment(f"not the same experiment: {len(stored)} rows against {len(rows)}")
    differ, exact = [], []
    for k, (a, b) in enumerate(zip(stored, rows)):
        if (a["line"], a["gene_id"]) != (b["line"], b["gene_id"]):
            raise NotTheSameExperiment(f"not the same experiment: row {k + 1} is {a['line']} {a['gene_id']} against "
                                       f"{b['line']} {b['gene_id']}")
        if a["exact"] != b["exact"]:
            exact.append(f"{b['line']} {b['gene_id']} {a['exact']!r} against {b['exact']!r}")
        if a["read"] != b["read"]:
            differ.append(dict(line=b["line"], gene_id=b["gene_id"], symbol=b["symbol"], read_stored=a["read"],
                               read=b["read"], read_from_stored=a["read_from"], read_from=b["read_from"],
                               target=b["target"], cells=b["cells"]))
    if exact:
        raise NotTheSameExperiment(f"not the same experiment: the arm exact differs on {len(exact)} rows (first: "
                                   f"{exact[0]})")
    weighty = sum(1 for r in differ if r["target"] == "yes" or int(r["cells"] or 0) > 0)
    summary = dict(rows=len(rows), differing=len(differ), differing_target_or_cells=weighty,
                   read_equal="yes" if not differ else "no")
    return differ, summary


def run(L, stored, label):
    differ, summary = compare(_tsv(L.derived("finetune", stored, "arms.tsv")),
                              _tsv(L.derived("finetune", label, "arms.tsv")))
    summary = dict(stored=stored, label=label, **summary)
    _write(L.derived("finetune", label, f"arms_against_{stored}.tsv"), differ, list(COLUMNS))
    _write(L.derived("finetune", label, f"arms_against_{stored}_summary.tsv"), [summary])
    print(f"{summary['rows']} rows compared, {summary['differing']} differ in the arm read, "
          f"{summary['differing_target_or_cells']} of them a target or with perturbed cells: "
          + ("the stored runs stand" if summary["read_equal"] == "yes" else
             "the stored runs of the arm read stand only by a recorded decision; the arm exact stands"))
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    LY.add_arguments(ap)
    ap.add_argument("--stored", required=True, help="the label of IDTrack's version of the stored runs")
    ap.add_argument("--label", required=True, help="the label of IDTrack's version of the arms' inputs compared")
    a = ap.parse_args(argv)
    try:
        run(LY.from_args(a), a.stored, a.label)
    except NotTheSameExperiment as e:
        raise SystemExit(str(e)) from None


if __name__ == "__main__":
    main()
