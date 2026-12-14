"""Part 5.7 of the table of analyses made after the opening: one call across modalities (rows 7.1 to 7.7 of the
paper's note), from the experiment `crossmodal`'s published tables and sealed twins and, for the mutation tables by
kind of row, its per-unit verdicts.

One call is IDTrack's default reading (`design.tsv`, route `idtrack`); the sources in turn are the coalesced route
(role `coalesced`). A paired difference is the one the experiment stores (`paired.tsv`, `paired_sealed.tsv`): rows
right by one call less rows right by the other route on the same held-out rows (`right_diff`, the measure of the stated
keys `crossmodal.paired.<task>.<route>.right`), with the experiment's bootstrap over the fold's units and, for the
pooled table of a task, over its tables (`_cluster`). A difference is written in points (100 times the difference of
the shares); a table's name enters a row's name in lower case, other characters than letters and digits made one
underscore (`common.slug`).
"""

from __future__ import annotations

import collections

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.paper.after.base import Row
from idtrack_reproducibility.paper.after.common import REPOSITORY, data_root, iter_tsv, one, points, read_tsv, row, slug
from idtrack_reproducibility.paper.sources import LABEL

PART = "5.7"
OPEN = f"results/experiments/crossmodal/scores/{LABEL}"
SEALED = f"results/experiments/sealed/crossmodal/scores/{LABEL}"
PAIRED = f"{SEALED}/paired_sealed.tsv"
MUTATIONS = f"experiments/crossmodal/scores/{LABEL}/mutations/lines.tsv.gz"
"""The mutation tables' per-unit verdicts (both halves), relative to the data root."""
NETWORK_TABLE = "v11.0:homo_sapiens"
"""The network's table the stated numbers read (`paper.keys.use.NETWORK_TABLE`)."""
SINGLE = ("usual", "usual_fair", "source", "own_key")
"""The roles of the routes that read one existing source (`design.tsv`), the composed ones aside."""
POINT = 0.01
"""One point of a share."""


def within(diffs: list[float], points: float) -> int:
    """The differences (shares) whose size is at most `points` points."""
    return sum(abs(d) <= points * POINT + 1e-12 for d in diffs)


def below_zero(rows: list[dict], column: str = "right_diff") -> list[dict]:
    """The rows whose interval over the fold's units lies wholly below zero."""
    return [r for r in rows if r[f"{column}_high_unit"] not in ("", "nan") and float(r[f"{column}_high_unit"]) < 0]


def has_ncbi_id(row_key: str) -> bool:
    """Whether a mutation row's key (`symbol|NCBI gene id`) carries an NCBI gene id (an id of `0` or empty is none)."""
    parts = row_key.split("|")
    return len(parts) > 1 and parts[1] not in ("", "0")


def best_single(rows: list[dict], column: str = "right_share") -> dict:
    """The route of one existing source with the highest `column` among `rows` (one task's routes)."""
    single = [r for r in rows if r["role"] in SINGLE]
    return max(single, key=lambda r: float(r[column]))


# --- row 7.1: probe sets whose gene id NCBI withdrew -----------------------------------------------------------------


def withdrawn_rows() -> list[Row]:
    """Row 7.1: the held-out probe sets whose gene id NCBI has withdrawn (`crossmodal.withdrawn_probe_sets`), per
    route: answered, judged by the probes, right, on another gene."""
    src = f"{SEALED}/withdrawn_sealed.tsv"
    rows = read_tsv(REPOSITORY / src)
    out = []
    for route, words in (("idtrack", "one call"), ("coalesced", "the sources in turn")):
        r = one(rows, task="arrays", id_db="ncbi_gene", id_status="withdrawn", route=route, half="sealed")
        units, answered = int(r["units"]), int(r["answered"])
        judged = int(r["right"]) + int(r["tie"]) + int(r["another"])
        pop = "the held-out probe sets whose gene id NCBI has withdrawn (crossmodal.withdrawn_probe_sets)"
        out.append(row(PART, "7.1", f"after.crossmodal.withdrawn.{route}.answered", "crossmodal", "sealed", "count",
                       answered, f"{pop}: those {words} answers", src, k=answered, n=units))
        out.append(row(PART, "7.1", f"after.crossmodal.withdrawn.{route}.judged", "crossmodal", "sealed", "count",
                       judged, "of them, the answers the probes judge (right, a tie or another gene)", src, k=judged,
                       n=answered))
        out.append(row(PART, "7.1", f"after.crossmodal.withdrawn.{route}.right", "crossmodal", "sealed", "count",
                       int(r["right"]), "of the judged answers, those right by the probes", src, k=int(r["right"]),
                       n=judged))
        out.append(row(PART, "7.1", f"after.crossmodal.withdrawn.{route}.another", "crossmodal", "sealed", "count",
                       int(r["another"]), "of the judged answers, those on another gene", src, k=int(r["another"]),
                       n=judged))
    return out


# --- rows 7.2 and 7.3: one call beside the sources in turn, every table ----------------------------------------------


def _tables() -> list[dict]:
    return [r for r in read_tsv(REPOSITORY / PAIRED) if r["half"] == "sealed" and r["idtrack"] == "idtrack"
            and r["other"] == "coalesced" and r["table"] != "all"]


def tables_rows() -> list[Row]:
    """Row 7.2: of every table of every task with a held-out paired difference of one call less the sources in turn
    on rows right, those within one and within two points; the tasks in which one call is at or above the best route
    of one existing source. Row 7.3: the tables of 7.2 whose interval lies wholly below zero, each named."""
    tabs = _tables()
    diffs = [float(r["right_diff"]) for r in tabs]
    pop = ("the tables of every task with a held-out paired difference of one call less the sources in turn on rows "
           "right")
    out = [row(PART, "7.2", f"after.crossmodal.tables_within_{p}", "crossmodal", "sealed", "count", within(diffs, p),
               f"{pop}: those within {p} point{'s' if p > 1 else ''}", PAIRED, k=within(diffs, p), n=len(tabs))
           for p in (1, 2)]
    rates = [r for r in read_tsv(REPOSITORY / f"{OPEN}/rates.tsv") + read_tsv(REPOSITORY / f"{SEALED}/rates_sealed.tsv")
             if r["half"] == "sealed" and r["table"] == "all" and r["per"] == "row"]
    tasks = sorted({r["task"] for r in rates})
    ahead = []
    for task in tasks:
        mine = {r["route"]: r for r in rates if r["task"] == task}
        best = best_single(list(mine.values()))
        if float(mine["idtrack"]["right_share"]) >= float(best["right_share"]):
            ahead.append(task)
    src = f"{OPEN}/rates.tsv; {SEALED}/rates_sealed.tsv"
    out.append(row(PART, "7.2", "after.crossmodal.tasks_at_or_above_best_single", "crossmodal", "sealed", "count",
                   len(ahead), "the tasks in which one call's share of held-out rows right (every table) is at or "
                   "above that of the best route of one existing source (roles usual, usual_fair, source, own_key)",
                   src, k=len(ahead), n=len(tasks)))
    behind = below_zero(tabs)
    far = [r for r in behind if float(r["right_diff"]) < -POINT]
    out.append(row(PART, "7.3", "after.crossmodal.tables_below_zero", "crossmodal", "sealed", "count", len(behind),
                   f"{pop}: those whose interval over the fold's units lies wholly below zero", PAIRED, k=len(behind),
                   n=len(tabs)))
    out.append(row(PART, "7.3", "after.crossmodal.tables_below_zero_by_more_than_one_point", "crossmodal", "sealed",
                   "count", len(far), f"{pop}, of those whose interval lies wholly below zero: those more than "
                   "one point below", PAIRED, k=len(far), n=len(behind)))
    for r in sorted(behind, key=lambda r: float(r["right_diff"])):
        out.append(row(PART, "7.3", f"after.crossmodal.behind.{r['task']}.{slug(r['table'])}", "crossmodal",
                       "sealed", "points", points(r["right_diff"]),
                       f"{pop}, those whose interval lies wholly below zero: task {r['task']}, table {r['table']}, one "
                       "call less the sources in turn on rows right, in points", PAIRED, n=int(r["judged_units"]),
                       low=points(r["right_diff_low_unit"]), high=points(r["right_diff_high_unit"]),
                       interval="bootstrap over units"))
    return out


VERDICTS = ("ahead", "within", "between", "behind", "few")
"""Row 7.6: the scorecard's verdicts (`paper.scorecard.verdict`)."""
JUDGED = ("ahead", "within", "between", "behind")
"""Row 7.6: the verdicts at the margin; `few` is none."""


def verdict_rows() -> list[Row]:
    """Row 7.6: the tables of row 7.2 judged by the scorecard's own rule (`paper.scorecard.verdict`, at the scorecard's
    margin, on the difference's interval over the fold's units): those ahead or within the margin, and those ahead,
    within, between and behind (and with under thirty judged units, `few`), over every task and per task; and over
    every task, those with a verdict and, of them, those ahead or within the margin."""
    from idtrack_reproducibility.paper import scorecard as SCORE

    tabs = _tables()
    verdicts = [(r["task"], SCORE.verdict((float(r["right_diff"]), float(r["right_diff_low_unit"]),
                                           float(r["right_diff_high_unit"])), int(r["judged_units"]))) for r in tabs]
    pop = ("the tables of every task with a held-out paired difference of one call less the sources in turn on rows "
           "right, judged by the scorecard's rule at its margin")
    out = []
    for task in [None] + sorted({t for t, _ in verdicts}):
        mine = [v for t, v in verdicts if task is None or t == task]
        stem = "after.crossmodal.verdict" + ("" if task is None else f".{task}")
        tpop = pop if task is None else f"{pop}, task {task}"
        k = sum(v in ("ahead", "within") for v in mine)
        out.append(row(PART, "7.6", f"{stem}.level_or_ahead", "crossmodal", "sealed", "count", k,
                       f"{tpop}: those ahead or within the margin", PAIRED, k=k, n=len(mine)))
        if task is None:
            judged = sum(v in JUDGED for v in mine)
            out.append(row(PART, "7.6", f"{stem}.judged", "crossmodal", "sealed", "count", judged,
                           f"{tpop}: those with a verdict at the margin (under thirty judged units, none)", PAIRED,
                           k=judged, n=len(mine)))
            out.append(row(PART, "7.6", f"{stem}.level_or_ahead_of_judged", "crossmodal", "sealed", "count", k,
                           f"{tpop}, of those with a verdict at the margin: those ahead or within the margin", PAIRED,
                           k=k, n=judged))
        for v in VERDICTS:
            k = sum(x == v for x in mine)
            out.append(row(PART, "7.6", f"{stem}.{v}", "crossmodal", "sealed", "count", k,
                           f"{tpop}: those whose verdict is {v}", PAIRED, k=k, n=len(mine)))
    return out


# --- row 7.4: proteins shared by the network's halves ---------------------------------------------------------------


def network_rows() -> list[Row]:
    """Row 7.4: of the proteins of the links of the open half of the network's table the stated numbers read, those
    that also occur in a held-out link. A half's judged units are the distinct proteins of its links, both halves'
    their union (`network.edges`), so the shared proteins are open plus held out less both."""
    src = f"{OPEN}/network/edges.tsv"
    rows = [r for r in read_tsv(REPOSITORY / src) if r["table"] == NETWORK_TABLE and r["route"] == "id_target"]
    units = {r["half"]: int(r["judged_units"]) for r in rows}
    shared = units["open"] + units["sealed"] - units["both"]
    return [row(PART, "7.4", f"after.crossmodal.network_shared_proteins.{slug(NETWORK_TABLE)}", "crossmodal",
                "both", "count", shared, f"the proteins of the open half's links of the network's table "
                f"{NETWORK_TABLE} (score 700 or more): those that also occur in a held-out link", src, k=shared,
                n=units["open"])]


# --- row 7.5: the mutation tables by study and by kind of row --------------------------------------------------------


def mutations_rows() -> list[Row]:
    """Row 7.5: the paired difference `crossmodal.paired.mutations.coalesced.right` with the bootstrap over the
    studies; the held-out rows right per route by whether the row carries a symbol only or an NCBI gene id (rows the
    truth judges)."""
    from idtrack_reproducibility.experiments import unit_bootstrap as UB
    from idtrack_reproducibility.experiments.crossmodal import score as S

    r = one(read_tsv(REPOSITORY / PAIRED), task="mutations", table="all", half="sealed", idtrack="idtrack",
            other="coalesced")
    out = [row(PART, "7.5", "after.crossmodal.mutations_paired_over_studies", "crossmodal", "sealed", "points",
               points(r["right_diff"]), "held-out mutation rows right: one call less the sources in turn on the same "
               "rows (crossmodal.paired.mutations.coalesced.right), in points, with the interval of a bootstrap over "
               "the studies", PAIRED, n=int(r["clusters"]), low=points(r["right_diff_low_cluster"]),
               high=points(r["right_diff_high_cluster"]), interval="bootstrap over studies")]
    gone = FO.seen("crossmodal")
    cls = collections.defaultdict(dict)
    for x in iter_tsv(data_root() / MUTATIONS):
        if x["fold"] == "sealed" and x["unit"] not in gone and x["route"] in ("idtrack", "coalesced"):
            cls[(x["table"], x["row"], x["unit"])][x["route"]] = x["class"]
    every = len({k[0] for k in cls})
    for kind, words in ((False, "a symbol only"), (True, "an NCBI gene id")):
        mine = {k: v for k, v in cls.items() if has_ncbi_id(k[1]) == kind}
        tag = "ncbi_id" if kind else "symbol_only"
        studies = len({k[0] for k in mine})
        out.append(row(PART, "7.5", f"after.crossmodal.mutations_rows.{tag}", "crossmodal", "sealed", "count",
                       len(mine), f"held-out mutation rows: those that carry {words}", MUTATIONS, k=len(mine),
                       n=len(cls)))
        out.append(row(PART, "7.5", f"after.crossmodal.mutations_studies.{tag}", "crossmodal", "sealed", "count",
                       studies, f"the studies with held-out mutation rows: those with a row that carries {words}",
                       MUTATIONS, k=studies, n=every))
        judged = {k: v for k, v in mine.items() if v.get("idtrack") != "undecided"}
        for route, rwords in (("idtrack", "one call"), ("coalesced", "the sources in turn")):
            units = [unit for (_, _, unit) in judged]
            hits = [v.get(route) == "right" for v in judged.values()]
            k = sum(hits)
            lo, hi = UB.share_intervals(units, {"right": hits}, n=S.DRAWS, seed=S.SEED)["right"]
            out.append(row(PART, "7.5", f"after.crossmodal.mutations_right.{tag}.{route}", "crossmodal", "sealed",
                           "share", k / len(judged), f"held-out mutation rows that carry {words}, judged by the "
                           f"truth: the share {rwords} reads right", MUTATIONS, k=k, n=len(judged), low=lo, high=hi,
                           interval="bootstrap over units"))
    return out


LEGACY_ROUTES = (("idtrack", "one call"), ("symbol_exact", "a join by name"), ("coalesced", "the sources in turn"))
"""Row 7.7: the routes of the legacy tumour matrix the text names, by their names in `design.tsv`."""


def legacy_rows() -> list[Row]:
    """Row 7.7: the rows of the legacy tumour matrix (task legacy, every table, the sealed half), per route: those
    right, those on another gene and those with no gene, as the experiment's rates count them."""
    rates = read_tsv(REPOSITORY / f"{OPEN}/rates.tsv") + read_tsv(REPOSITORY / f"{SEALED}/rates_sealed.tsv")
    src = f"{OPEN}/rates.tsv; {SEALED}/rates_sealed.tsv"
    out = []
    for route, words in LEGACY_ROUTES:
        r = one(rates, task="legacy", table="all", per="row", half="sealed", route=route)
        n = int(r["units"])
        pop = f"the rows of the legacy tumour matrix of the sealed half ({r['undecided']} of them undecided)"
        for what, col, cwords in (("right", "right", "right"), ("another", "another", "on another gene"),
                                  ("none", "none", "with no gene")):
            out.append(row(PART, "7.7", f"after.crossmodal.legacy.{route}.{what}", "crossmodal", "sealed", "count",
                           int(r[col]), f"{pop}: those {words} reads {cwords}", src, k=int(r[col]), n=n))
    return out


def rows() -> list[Row]:
    """Every row of part 5.7, in the order of the note."""
    out = withdrawn_rows() + tables_rows() + network_rows() + mutations_rows() + verdict_rows() + legacy_rows()
    return sorted(out, key=lambda r: tuple(int(x) for x in r.row.split(".")))
