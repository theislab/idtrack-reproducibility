"""The numbers and tables the paper states, each read from the file that holds it (docs/paper.md, "Numbers").

`define` registers every value of the paper in a `values.Registry`; `registry` returns it filled. A figure that
states a number in its words takes it from here too (its `plain` text), so that the figure and the prose cannot
disagree. `tables` gives every generated table with its records.

Drafts (keys `draft.*`) are placeholders that prove the chain; they are not results of the paper.
"""
from __future__ import annotations

import csv
from pathlib import Path

from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.tables import Column, Table

__all__ = ["G_BY_DISTANCE", "define", "registry", "tables"]

G_BY_DISTANCE = "results/g/main/all/by_distance.tsv"
"""Family G's lines of families A and A* by their distance in releases to release 115, per subject and organism: n
(the lines kept), right, and the share right among the lines the truth decides (docs/families/g.md, "Tables")."""
SERVICE = "ensembl_rest"
"""The subject of family G that poses the question of history itself: Ensembl's ID History Converter (REST)."""


def define(reg: V.Registry) -> None:
    """Register the paper's values."""
    service = {"subject": SERVICE}
    reg.tsv("draft.distance.organisms", G_BY_DISTANCE, V.count(), column="distance",
            where=service | {"distance": "0-0"}, reduce="count", note="the organisms the service was asked for")
    reg.tsv("draft.distance.current.lowest", G_BY_DISTANCE, V.percent(0, "at_least"), column="rate",
            where=service | {"distance": "0-0"}, reduce="min",
            note="the lowest share right among the organisms, for identifiers of the current release")
    reg.tsv("draft.distance.oldest.range", G_BY_DISTANCE, V.span(V.percent(0)), column="rate",
            where=service | {"distance": "31+"}, reduce="range",
            note="the shares right among the organisms, for the oldest identifiers asked")
    reg.tsv("draft.distance.oldest.organisms", G_BY_DISTANCE, V.count(), column="rate",
            where=service | {"distance": "31+"}, reduce="count",
            note="the organisms with identifiers in the oldest band")
    reg.tsv("draft.distance.oldest.n", G_BY_DISTANCE, V.count(), column="n",
            where=service | {"distance": "31+"}, reduce="sum", note="the lines of the oldest band, all organisms")
    reg.tsv("draft.distance.n.range", G_BY_DISTANCE, V.span(V.count()), column="n", where=service, reduce="range",
            note="the lines behind each point of the draft panel")


def registry(repository: Path, data: Path | None = None) -> V.Registry:
    """The registry with every value of the paper read."""
    reg = V.Registry(Path(repository), Path(data) if data else None)
    define(reg)
    return reg


def _band_order(band: str) -> int:
    return int(band.split("-")[0].rstrip("+"))


def tables(repository: Path, data: Path | None = None) -> list[tuple[Table, list[dict[str, str]]]]:
    """Every generated table of the paper, with its records."""
    with open(Path(repository) / G_BY_DISTANCE, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["subject"] == SERVICE]
    rows.sort(key=lambda r: (r["organism"], _band_order(r["distance"])))
    for r in rows:
        r["organism_words"] = r["organism"].replace("_", " ").capitalize()
        r["band"] = r["distance"].replace("+", " or more").replace("-", "--") if r["distance"] != "0-0" else "0"
        r["rate"] = float(r["rate"]) if r["rate"] else ""
        r["n"], r["right"] = int(r["n"]), int(r["right"])
    draft = Table("draft_distance", (Column("organism_words", lambda r: "\\textit{" + r["organism_words"] + "}"),
                                     Column("band"), Column("n", V.count()), Column("right", V.count()),
                                     Column("rate", V.percent(1))),
                  V.Source(G_BY_DISTANCE, {"where": {"subject": SERVICE}, "column": ["organism", "distance", "n",
                                                                                     "right", "rate"]}))
    return [(draft, rows)]
