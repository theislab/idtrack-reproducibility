"""Part 5.15 of the table of analyses made after the opening: the opening example through the toolkits as shipped
(row 15.1 of the paper's note, the case the paper opens on; row 15.2, the instance the census's rule chooses), from the
analysis `experiments.survey.opening_toolkits`, whose docstring is the rule (docs/experiments/survey.md, "The opening
example through the toolkits as shipped").

The part stores one table under `results/paper/after/` (`tables`), made from the analysis' stored files
(`<store>/survey/records/census/opening_toolkits_<series>.json`, `experiments.after_store`), each checked against the
survey's record of the instance as part 5.11 checks the default tests' (`part11_opening_tests._check`): the 50 top
features of every toolkit's list under each join, one per line, with what the rule judges of each. The rows, per
series:

- per toolkit list (`LISTS`), under the join by name, the 50 top genes that are one gene under two names (`count`, k
  of 50) and their names (`text`); under the join by gene id, the 50 top genes renamed between the two lists; under
  each join, the toolkit's 50 that are among the 50 of the default test written out that it follows;
- the versions run, and the method Scanpy's `rank_genes_groups` took by default (`text`).
"""

from __future__ import annotations

import json

from idtrack_reproducibility.paper.after.base import Row
from idtrack_reproducibility.paper.after.common import REPOSITORY, count, read_tsv, row
from idtrack_reproducibility.paper.after.part11_opening_tests import SERIES

PART = "5.15"
EXPERIMENT = "survey"
GENES = "results/paper/after/opening_toolkits.tsv"
RUNS = "results/paper/after/opening_toolkits_runs.tsv"
STORED = (GENES, RUNS)
ROWS = {"11.1": "15.1", "11.2": "15.2"}
"""Each series' row of part 5.11 and its row here."""
LISTS = (("scanpy.10000.older", "Scanpy's rank_genes_groups by default after normalize_total to 10,000 and log1p, "
                                "the older sample's list"),
         ("scanpy.10000.newer", "Scanpy's rank_genes_groups by default after normalize_total to 10,000 and log1p, "
                                "the newer sample's list"),
         ("scanpy.median.older", "Scanpy's rank_genes_groups by default after normalize_total at its default "
                                 "target and log1p, the older sample's list"),
         ("scanpy.median.newer", "Scanpy's rank_genes_groups by default after normalize_total at its default "
                                 "target and log1p, the newer sample's list"),
         ("seurat.findmarkers", "Seurat's FindMarkers by default after merge, NormalizeData and JoinLayers, in "
                                "the table's order"))
GENE_COLUMNS = ("series", "join", "list", "rank", "key", "flag", "other_names", "beside", "beside_count",
                "in_beside")
"""One feature of a list's 50: its name (join by name) or id (join by gene id), `flag` 1 where it is one gene under
two names (by name) or renamed between the two lists (by gene id), the other names, the default test written out it
is set beside, that test's count, and whether the feature is among that test's 50."""


def _store_json(series: str) -> dict:
    from idtrack_reproducibility.experiments.survey import opening_toolkits as OK

    with open(OK.out_path(series), encoding="utf-8") as fh:
        return json.load(fh)


def tables() -> dict[str, str]:
    """{path in the repository: text} of `STORED` from the analysis' stored files, each checked against the
    instance's record: the 50 top features of every list (`GENES`) and what each run was (`RUNS`: the versions, the
    method and parameters Scanpy took by default, the features Seurat renamed, the messages it gave)."""
    from idtrack_reproducibility.experiments.survey import opening_tests as OT
    from idtrack_reproducibility.paper.after.part11_opening_tests import _check

    genes, runs = ["\t".join(GENE_COLUMNS)], ["series\twhat\tvalue"]
    for series, _row, _what in SERIES:
        got = _store_json(series)
        with open(OT.out_path(series), encoding="utf-8") as fh:
            tests = json.load(fh)
        _check(series, got)
        runs.append(f"{series}\tversions\t" + "; ".join(f"{k} {v}" for k, v in sorted(got["versions"].items())))
        for join in ("name", "id"):
            sc, se = got["joins"][join]["scanpy"], got["joins"][join]["seurat"]
            v = se["session"]["versions"]
            runs.append(f"{series}\tseurat.{join}\tR {v['R']}; Seurat {v['Seurat']}; SeuratObject "
                        f"{v['SeuratObject']}; Matrix {v['Matrix']}; presto {v['presto']}; limma {v['limma']}; "
                        f"rows {se['rows']}; features renamed {se['renamed_n']}; names read back ambiguously "
                        f"{len(se['ambiguous'])}; messages and warnings {len(se['session']['said'])}")
            for target in sorted(sc):
                prm = sc[target]["params"]
                runs.append(f"{series}\tscanpy.{join}.{target}\tmethod {prm.get('method')}; reference "
                            f"{prm.get('reference')}; features {sc[target]['features']}; cells "
                            + ", ".join(f"{r} {n}" for r, n in sorted(sc[target]['cells'].items()))
                            + f"; values {sc[target]['dtype']}")
        for join in ("name", "id"):
            for name, _ in LISTS:
                res = got["joins"][join]["lists"][name]
                beside = tests["joins"][join]["tests"][res["beside"]]["top"]
                theirs = {g["name"] if join == "name" else g["id"] for g in beside}
                for g in res["top"]:
                    key = g["name"] if join == "name" else g["id"]
                    flag = g["one_gene_two_names"] if join == "name" else g["renamed"]
                    other = g["other_names"] if join == "name" else [n for n in g["names"] if n]
                    genes.append("\t".join([series, join, name, str(g["rank"]), key, str(int(flag)), ";".join(other),
                                            res["beside"], str(res["beside_count"]), str(int(key in theirs))]))
    return {GENES: "\n".join(genes) + "\n", RUNS: "\n".join(runs) + "\n"}


def rows() -> list[Row]:
    genes = read_tsv(REPOSITORY / GENES)
    out = []
    for series, row11, what in SERIES:
        row_ = ROWS[row11]
        s = series.lower()
        base = f"the two samples of {series} ({what}) given to the toolkit as shipped, joined by the toolkit"
        for name, says in LISTS:
            slug = name.replace(".", "_")
            for join, words in (("name", "by name on the union of their names"),
                                ("id", "by gene id on the union of their ids")):
                top = [g for g in genes if (g["series"], g["join"], g["list"]) == (series, join, name)]
                hits = [g["key"] for g in top if g["flag"] == "1"]
                flagged = ("one gene under two names" if join == "name"
                           else "whose two lists give them different names")
                out.append(count(PART, row_, f"after.survey.opening_toolkits.{s}.{join}.{slug}", EXPERIMENT, "open",
                                 len(hits), len(top), f"{base} {words}, ranked by {says}: the 50 top genes {flagged}",
                                 GENES))
                if join == "name":
                    out.append(row(PART, row_, f"after.survey.opening_toolkits.{s}.name.{slug}.genes", EXPERIMENT,
                                   "open", "text", "; ".join(hits), f"{base} {words}, ranked by {says}: the names "
                                   "of the 50 top genes that are one gene under two names, in rank order", GENES))
                beside = top[0]["beside"] if top else ""
                out.append(count(PART, row_, f"after.survey.opening_toolkits.{s}.{join}.{slug}.shared", EXPERIMENT,
                                 "open", sum(1 for g in top if g["in_beside"] == "1"), len(top),
                                 f"{base} {words}, ranked by {says}: the 50 top genes that are among the 50 of the "
                                 f"default test written out that it follows ({beside} of part 5.11)", GENES))
        runs = {r["what"]: r["value"] for r in read_tsv(REPOSITORY / RUNS) if r["series"] == series}
        out.append(row(PART, row_, f"after.survey.opening_toolkits.{s}.versions", EXPERIMENT, "open", "text",
                       f"{runs['versions']}; {runs['seurat.name']}", f"the versions of the toolkits and the run of "
                       f"Seurat on the two samples of {series} joined by name", RUNS))
        out.append(row(PART, row_, f"after.survey.opening_toolkits.{s}.scanpy_default", EXPERIMENT, "open", "text",
                       runs["scanpy.name.10000"], f"what Scanpy's rank_genes_groups took by default on the two "
                       f"samples of {series} joined by name", RUNS))
    return out
