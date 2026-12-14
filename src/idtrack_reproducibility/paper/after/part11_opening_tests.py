"""Part 5.11 of the table of analyses made after the opening: the opening example under the toolkits' default tests
(row 11.1 of the paper's note, the case the paper opens on; row 11.2, the instance the census's rule chooses), from
the analysis `experiments.survey.opening_tests`, whose docstring is the rule (docs/experiments/survey.md, "The opening
example under the toolkits' default tests").

The part stores two tables under `results/paper/after/` (`tables`), made from the analysis' stored files
(`<store>/survey/records/census/opening_tests_<series>.json`, `experiments.after_store`), each checked against the
survey's record of the instance: `opening_tests.tsv`, the 50 top genes of every test, setting and order under each
join, one per line, with what the rule judges of each, and `opening_tests_counts.tsv`, the cells of each sample and
what the intersection join drops. The rows, per series:

- per test, setting and order (`RANKINGS`), under the join by name, the 50 top genes that are one gene under two names
  (`count`, k of 50) and their names (`text`); under the join by gene id, the 50 top genes renamed between the two
  lists (`count`);
- the intersection join: of the names the instance's fold ranking marks as one gene under two names among its 50, those
  it drops; the names it drops of the union's;
- the cells of each sample (barcodes with at least 200 detected features) of its barcodes.
"""

from __future__ import annotations

import json

from idtrack_reproducibility.experiments.survey import case as CASE
from idtrack_reproducibility.paper.after.base import Row
from idtrack_reproducibility.paper.after.common import REPOSITORY, count, read_tsv, row

PART = "5.11"
EXPERIMENT = "survey"
GENES = "results/paper/after/opening_tests.tsv"
COUNTS = "results/paper/after/opening_tests_counts.tsv"
STORED = (GENES, COUNTS)
SERIES = ((CASE.SERIES, "11.1", "the case the paper opens on"),
          ("GSE243981", "11.2", "the instance the census's rule chooses"))
RANKINGS = (("wilcoxon.seurat4.abs", "Wilcoxon's rank-sum test with Seurat 4's default filters, ordered by P value "
                                     "and, among ties, by absolute log fold change"),
            ("wilcoxon.seurat4.signed", "Wilcoxon's rank-sum test with Seurat 4's default filters, ordered by P "
                                        "value and, among ties, by log fold change as Seurat orders its table"),
            ("wilcoxon.seurat5.abs", "Wilcoxon's rank-sum test with Seurat 5's default filters, ordered by P value "
                                     "and, among ties, by absolute log fold change"),
            ("wilcoxon.seurat5.signed", "Wilcoxon's rank-sum test with Seurat 5's default filters, ordered by P "
                                        "value and, among ties, by log fold change as Seurat orders its table"),
            ("ttest.10000.older", "the t-test of scanpy's default, the older sample's list"),
            ("ttest.10000.newer", "the t-test of scanpy's default, the newer sample's list"),
            ("ttest.10000.abs", "the t-test of scanpy's default, both samples by the absolute statistic"),
            ("ttest.median.older", "the t-test of scanpy's default at its default target, the older sample's list"),
            ("ttest.median.newer", "the t-test of scanpy's default at its default target, the newer sample's list"),
            ("ttest.median.abs", "the t-test of scanpy's default at its default target, both samples by the "
                                 "absolute statistic"))
GENE_COLUMNS = ("series", "join", "ranking", "rank", "key", "flag", "other_names", "p", "lfc", "pct1", "pct2", "t")
"""One gene of a ranking's 50: its name (join by name) or id (join by gene id), `flag` 1 where it is one gene under two
names (by name) or renamed between the two lists (by gene id), the other names, and its statistics."""


def _store_json(series: str) -> dict:
    from idtrack_reproducibility.experiments.survey import opening_tests as OT

    with open(OT.out_path(series), encoding="utf-8") as fh:
        return json.load(fh)


def _check(series: str, got: dict) -> None:
    """The analysis' file against the survey's record of the instance (`records/census/instance_<series>.json` in the
    data root): the two samples, their rows and molecules, and the fold ranking's count."""
    from idtrack_reproducibility.experiments.survey import census as CE

    with open(CE.rec(f"instance_{series}.json"), encoding="utf-8") as fh:
        record = json.load(fh)
    for role in ("older", "newer"):
        want, have = record["lists"][role], got["samples"][role]
        if (want["sample"], want["rows"], float(want["molecules"])) != (have["sample"], have["rows"],
                                                                         float(have["molecules"])):
            raise ValueError(f"{series} {role}: the analysis' sample is not the instance's")
    if got["checked"]["fold_ranking_one_gene_two_names"] != record["measures"]["log2_ratio"]["one_gene_two_names"]:
        raise ValueError(f"{series}: the fold ranking's count is not the instance's")


def _num(x) -> str:
    return "" if x is None else repr(float(x)) if isinstance(x, float) else str(x)


def tables() -> dict[str, str]:
    """{path in the repository: text} of `STORED`, from the analysis' stored files, each checked (`_check`)."""
    genes, counts = ["\t".join(GENE_COLUMNS)], ["series\twhat\tk\tn"]
    for series, _row, _what in SERIES:
        got = _store_json(series)
        _check(series, got)
        for join in ("name", "id"):
            for ranking, _ in RANKINGS:
                for g in got["joins"][join]["tests"][ranking]["top"]:
                    flag = g["one_gene_two_names"] if join == "name" else g["renamed"]
                    other = g["other_names"] if join == "name" else [n for n in g["names"] if n]
                    genes.append("\t".join([series, join, ranking, str(g["rank"]), g["name"] if join == "name" else
                                            g["id"], str(int(flag)), ";".join(other), _num(g.get("p")),
                                            _num(g.get("lfc")), _num(g.get("pct1")), _num(g.get("pct2")),
                                            _num(g.get("t"))]))
        for role in ("older", "newer"):
            s = got["samples"][role]
            counts.append(f"{series}\tcells.{role}\t{s['cells']}\t{s['barcodes']}")
        x = got["intersection"]
        counts.append(f"{series}\tintersection.marked_dropped\t{x['fold_ranking_marked_dropped']}\t"
                      f"{x['fold_ranking_marked']}")
        counts.append(f"{series}\tintersection.names_dropped\t{x['names_dropped']}\t{x['names_union']}")
        for role in ("older", "newer"):
            counts.append(f"{series}\tintersection.rows_dropped.{role}\t{x['rows_dropped'][role]}\t"
                          f"{got['samples'][role]['rows']}")
    return {GENES: "\n".join(genes) + "\n", COUNTS: "\n".join(counts) + "\n"}


def rows() -> list[Row]:
    genes = read_tsv(REPOSITORY / GENES)
    counts = {(r["series"], r["what"]): r for r in read_tsv(REPOSITORY / COUNTS)}
    out = []
    for series, row_, what in SERIES:
        s = series.lower()
        base = f"the two samples of {series} ({what}), joined"
        for ranking, says in RANKINGS:
            name = ranking.replace(".", "_")
            top = [g for g in genes if (g["series"], g["join"], g["ranking"]) == (series, "name", ranking)]
            hits = [g["key"] for g in top if g["flag"] == "1"]
            out.append(count(PART, row_, f"after.survey.opening_tests.{s}.name.{name}", EXPERIMENT, "open", len(hits),
                             len(top), f"{base} by name on the union of their names, compared cell by cell by {says}: "
                             "the 50 top genes that are one gene under two names", GENES))
            out.append(row(PART, row_, f"after.survey.opening_tests.{s}.name.{name}.genes", EXPERIMENT, "open", "text",
                           "; ".join(hits), f"{base} by name on the union of their names, compared cell by cell by "
                           f"{says}: the names of the 50 top genes that are one gene under two names, in rank order",
                           GENES))
            top_id = [g for g in genes if (g["series"], g["join"], g["ranking"]) == (series, "id", ranking)]
            out.append(count(PART, row_, f"after.survey.opening_tests.{s}.id.{name}", EXPERIMENT, "open",
                             sum(1 for g in top_id if g["flag"] == "1"), len(top_id),
                             f"{base} by gene id, compared cell by cell by {says}: the 50 top genes whose two lists "
                             "give them different names", GENES))
        c = counts[(series, "intersection.marked_dropped")]
        out.append(count(PART, row_, f"after.survey.opening_tests.{s}.intersection.marked_dropped", EXPERIMENT, "open",
                         int(c["k"]), int(c["n"]), f"{base} on the names both carry: of the names the fold ranking "
                         "marks as one gene under two names among its 50 largest differences, those dropped", COUNTS))
        c = counts[(series, "intersection.names_dropped")]
        out.append(count(PART, row_, f"after.survey.opening_tests.{s}.intersection.names_dropped", EXPERIMENT, "open",
                         int(c["k"]), int(c["n"]), f"{base} on the names both carry: the names of the union dropped",
                         COUNTS))
        for role in ("older", "newer"):
            c = counts[(series, f"cells.{role}")]
            out.append(count(PART, row_, f"after.survey.opening_tests.{s}.cells.{role}", EXPERIMENT, "open",
                             int(c["k"]), int(c["n"]), f"the {role} sample of {series}: its barcodes with at least "
                             "200 detected features, the cells compared", COUNTS))
    return out
