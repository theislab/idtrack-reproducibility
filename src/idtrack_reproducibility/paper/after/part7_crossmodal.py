"""Part 5.7 of the table of analyses made after the opening: one call across modalities (rows 7.1 to 7.5 of the
paper's note), from the experiment `crossmodal`'s published tables and sealed twins and, for the mutation tables by
kind of row, its per-unit verdicts.

One call is IDTrack's default reading (`design.tsv`, route `idtrack`); the sources in turn are the coalesced route
(role `coalesced`). A paired difference is the one the experiment stores (`paired.tsv`, `paired_sealed.tsv`): rows
right by one call less rows right by the other route on the same held-out rows (`right_diff`, the measure of the stated
keys `crossmodal.paired.<task>.<route>.right`), with the experiment's bootstrap over the fold's units and, for the
pooled table of a task, over its tables (`_cluster`).
"""

from __future__ import annotations

import collections
import csv
import gzip
from pathlib import Path

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.paper.after.base import Row

REPOSITORY = Path(__file__).resolve().parents[4]
LABEL = "0.2.0"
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
SEED = 20261130
DRAWS = 1000


def _read(path: Path) -> list[dict]:
    with (gzip.open(path, "rt", encoding="utf-8", newline="") if path.suffix == ".gz" else
          open(path, encoding="utf-8", newline="")) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _repo(rel: str) -> list[dict]:
    return _read(REPOSITORY / rel)


def _num(x) -> str:
    if isinstance(x, int):
        return str(x)
    return f"{float(x):.6f}".rstrip("0").rstrip(".")


def _row(row, name, half, unit, value, k="", n="", low="", high="", interval="", definition="", source="") -> Row:
    end = lambda x: "" if x in ("", None) else _num(x)  # noqa: E731
    return Row(PART, row, name, "crossmodal", half, unit, value if isinstance(value, str) else _num(value), end(k),
               end(n), end(low), end(high), interval, definition, source)


def one(rows: list[dict], **where) -> dict:
    hit = [r for r in rows if all(r[c] == v for c, v in where.items())]
    if len(hit) != 1:
        raise ValueError(f"{len(hit)} rows for {where}")
    return hit[0]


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


def unit_boot(units: dict[str, list[float]], seed: int = SEED, draws: int = DRAWS) -> tuple[float, float]:
    """The 95 % percentile interval of a share whose rows are grouped by unit (`units`: per unit, its rows' hits),
    from a bootstrap over the units."""
    import numpy as np

    sums = np.array([[sum(v), len(v)] for v in units.values()], dtype=float)
    rng = np.random.default_rng(seed)
    est = []
    for _ in range(draws):
        ix = rng.integers(0, len(sums), len(sums))
        s = sums[ix].sum(axis=0)
        est.append(s[0] / s[1])
    lo, hi = np.quantile(est, [0.025, 0.975])
    return float(lo), float(hi)


# --- row 7.1: probe sets whose gene id NCBI withdrew -----------------------------------------------------------------


def withdrawn_rows() -> list[Row]:
    """Row 7.1: the held-out probe sets whose gene id NCBI has withdrawn (`crossmodal.withdrawn_probe_sets`), per
    route: answered, judged by the probes, right, on another gene."""
    src = f"{SEALED}/withdrawn_sealed.tsv"
    rows = _repo(src)
    out = []
    for route, words in (("idtrack", "one call"), ("coalesced", "the sources in turn")):
        r = one(rows, task="arrays", id_db="ncbi_gene", id_status="withdrawn", route=route, half="sealed")
        units, answered = int(r["units"]), int(r["answered"])
        judged = int(r["right"]) + int(r["tie"]) + int(r["another"])
        pop = "the held-out probe sets whose gene id NCBI has withdrawn (crossmodal.withdrawn_probe_sets)"
        out.append(_row("7.1", f"after.crossmodal.withdrawn.{route}.answered", "sealed", "count", answered, answered,
                        units, definition=f"{pop}: those {words} answers", source=src))
        out.append(_row("7.1", f"after.crossmodal.withdrawn.{route}.judged", "sealed", "count", judged, judged,
                        answered, definition=f"of them, the answers the probes judge (right, a tie or another gene)",
                        source=src))
        out.append(_row("7.1", f"after.crossmodal.withdrawn.{route}.right", "sealed", "count", int(r["right"]),
                        int(r["right"]), judged, definition="of the judged answers, those right by the probes",
                        source=src))
        out.append(_row("7.1", f"after.crossmodal.withdrawn.{route}.another", "sealed", "count", int(r["another"]),
                        int(r["another"]), judged, definition="of the judged answers, those on another gene",
                        source=src))
    return out


# --- rows 7.2 and 7.3: one call beside the sources in turn, every table ----------------------------------------------


def _tables() -> list[dict]:
    return [r for r in _repo(PAIRED) if r["half"] == "sealed" and r["idtrack"] == "idtrack"
            and r["other"] == "coalesced" and r["table"] != "all"]


def tables_rows() -> list[Row]:
    """Row 7.2: of every table of every task with a held-out paired difference of one call less the sources in turn
    on rows right, those within one and within two points; the tasks in which one call is at or above the best route
    of one existing source. Row 7.3: the tables of 7.2 whose interval lies wholly below zero, each named."""
    tabs = _tables()
    diffs = [float(r["right_diff"]) for r in tabs]
    pop = ("the tables of every task with a held-out paired difference of one call less the sources in turn on rows "
           "right")
    out = [_row("7.2", f"after.crossmodal.tables_within_{p}", "sealed", "count", within(diffs, p), within(diffs, p),
                len(tabs), definition=f"{pop}: those within {p} point{'s' if p > 1 else ''}", source=PAIRED)
           for p in (1, 2)]
    rates = [r for r in _repo(f"{OPEN}/rates.tsv") + _repo(f"{SEALED}/rates_sealed.tsv")
             if r["half"] == "sealed" and r["table"] == "all" and r["per"] == "row"]
    tasks = sorted({r["task"] for r in rates})
    ahead = []
    for task in tasks:
        mine = {r["route"]: r for r in rates if r["task"] == task}
        best = best_single(list(mine.values()))
        if float(mine["idtrack"]["right_share"]) >= float(best["right_share"]):
            ahead.append(task)
    src = f"{OPEN}/rates.tsv; {SEALED}/rates_sealed.tsv"
    out.append(_row("7.2", "after.crossmodal.tasks_at_or_above_best_single", "sealed", "count", len(ahead), len(ahead),
                    len(tasks), definition="the tasks in which one call's share of held-out rows right (every table) is "
                                           "at or above that of the best route of one existing source (roles usual, "
                                           "usual_fair, source, own_key)", source=src))
    behind = below_zero(tabs)
    far = [r for r in behind if float(r["right_diff"]) < -POINT]
    out.append(_row("7.3", "after.crossmodal.tables_below_zero", "sealed", "count", len(behind), len(behind), len(tabs),
                    definition=f"{pop}: those whose interval over the fold's units lies wholly below zero",
                    source=PAIRED))
    out.append(_row("7.3", "after.crossmodal.tables_below_zero_by_more_than_one_point", "sealed", "count", len(far),
                    len(far), len(behind), definition=f"{pop}, of those whose interval lies wholly below zero: those "
                                                      "more than one point below", source=PAIRED))
    for r in sorted(behind, key=lambda r: float(r["right_diff"])):
        out.append(_row("7.3", f"after.crossmodal.behind.{r['task']}.{r['table']}", "sealed", "share",
                        float(r["right_diff"]), n=int(r["judged_units"]), low=r["right_diff_low_unit"],
                        high=r["right_diff_high_unit"], interval="bootstrap over units",
                        definition=f"{pop}, those whose interval lies wholly below zero: task {r['task']}, table "
                                   f"{r['table']}, one call less the sources in turn on rows right", source=PAIRED))
    return out


# --- row 7.4: proteins shared by the network's halves ---------------------------------------------------------------


def network_rows() -> list[Row]:
    """Row 7.4: of the proteins of the links of the open half of the network's table the stated numbers read, those
    that also occur in a held-out link. A half's judged units are the distinct proteins of its links, both halves'
    their union (`network.edges`), so the shared proteins are open plus held out less both."""
    src = f"{OPEN}/network/edges.tsv"
    rows = [r for r in _repo(src) if r["table"] == NETWORK_TABLE and r["route"] == "id_target"]
    units = {r["half"]: int(r["judged_units"]) for r in rows}
    shared = units["open"] + units["sealed"] - units["both"]
    return [_row("7.4", f"after.crossmodal.network_shared_proteins.{NETWORK_TABLE}", "both", "count", shared, shared,
                 units["open"], definition=f"the proteins of the open half's links of the network's table "
                                           f"{NETWORK_TABLE} (score 700 or more): those that also occur in a held-out "
                                           "link", source=src)]


# --- row 7.5: the mutation tables by study and by kind of row --------------------------------------------------------


def mutations_rows() -> list[Row]:
    """Row 7.5: the paired difference `crossmodal.paired.mutations.coalesced.right` with the bootstrap over the
    studies; the held-out rows right per route by whether the row carries a symbol only or an NCBI gene id (rows the
    truth judges)."""
    r = one(_repo(PAIRED), task="mutations", table="all", half="sealed", idtrack="idtrack", other="coalesced")
    out = [_row("7.5", "after.crossmodal.mutations_paired_over_studies", "sealed", "share", float(r["right_diff"]),
                n=int(r["clusters"]), low=r["right_diff_low_cluster"], high=r["right_diff_high_cluster"],
                interval="bootstrap over studies",
                definition="held-out mutation rows right: one call less the sources in turn on the same rows "
                           "(crossmodal.paired.mutations.coalesced.right), with the interval of a bootstrap over the "
                           "studies", source=PAIRED)]
    gone = FO.seen("crossmodal")
    cls = collections.defaultdict(dict)
    with gzip.open(Path(CFG.get().experiments).parent / MUTATIONS, "rt", encoding="utf-8", newline="") as fh:
        for x in csv.DictReader(fh, delimiter="\t"):
            if x["fold"] == "sealed" and x["unit"] not in gone and x["route"] in ("idtrack", "coalesced"):
                cls[(x["table"], x["row"], x["unit"])][x["route"]] = x["class"]
    every = len({k[0] for k in cls})
    for kind, words in ((False, "a symbol only"), (True, "an NCBI gene id")):
        mine = {k: v for k, v in cls.items() if has_ncbi_id(k[1]) == kind}
        tag = "ncbi_id" if kind else "symbol_only"
        studies = len({k[0] for k in mine})
        out.append(_row("7.5", f"after.crossmodal.mutations_rows.{tag}", "sealed", "count", len(mine), len(mine),
                        len(cls), definition=f"held-out mutation rows: those that carry {words}", source=MUTATIONS))
        out.append(_row("7.5", f"after.crossmodal.mutations_studies.{tag}", "sealed", "count", studies, studies, every,
                        definition=f"the studies with held-out mutation rows: those with a row that carries {words}",
                        source=MUTATIONS))
        judged = {k: v for k, v in mine.items() if v.get("idtrack") != "undecided"}
        for route, rwords in (("idtrack", "one call"), ("coalesced", "the sources in turn")):
            by_unit = collections.defaultdict(list)
            for (_, _, unit), v in judged.items():
                by_unit[unit].append(float(v.get(route) == "right"))
            k = int(sum(sum(v) for v in by_unit.values()))
            lo, hi = unit_boot(by_unit)
            out.append(_row("7.5", f"after.crossmodal.mutations_right.{'ncbi_id' if kind else 'symbol_only'}.{route}",
                            "sealed", "share", k / len(judged), k, len(judged), lo, hi, "bootstrap over units",
                            f"held-out mutation rows that carry {words}, judged by the truth: the share {rwords} "
                            "reads right", MUTATIONS))
    return out


def rows() -> list[Row]:
    """Every row of part 5.7, in the order of the note."""
    out = withdrawn_rows() + tables_rows() + network_rows() + mutations_rows()
    return sorted(out, key=lambda r: tuple(int(x) for x in r.row.split(".")))
