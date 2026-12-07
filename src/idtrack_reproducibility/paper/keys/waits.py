"""The numbers that wait on a step still to be written (`stated.Stated.waits`).

Each is declared on the names the step is to write (its file, its columns, the values of its rows), so that the step
and the list meet on one name. A rule here names what is to be written and which declarations wait on it, read from
their file, columns and filter, never key by key where the declaration says it. A rule that matches no declaration is
an error (`mark`): when the step exists, its rule is struck in the same change. Once a sealed half is opened nothing
may wait (`numbers.unregistered`)."""
from __future__ import annotations

import dataclasses
import json
from collections.abc import Callable

from idtrack_reproducibility.paper import stated as S


def _reads(s: S.Stated) -> set[str]:
    """Every column a declaration reads: its columns (a cell's part stripped), the beside columns, its judged units."""
    p = s.path if isinstance(s.path, dict) else {}
    cols = p.get("column") or []
    cols = [cols] if isinstance(cols, str) else list(cols)
    cols += list((p.get("beside") or {}).get("column") or [])
    return {c.split(":")[0] for c in cols} | ({s.judged} if s.judged else set())


def _file(name: str, experiment: str) -> Callable[[S.Stated], bool]:
    return lambda s: s.experiment == experiment and s.rel.endswith(name)


def _column(experiment: str, *columns: str) -> Callable[[S.Stated], bool]:
    return lambda s: s.experiment == experiment and bool(_reads(s) & set(columns))


def _filter(experiment: str, text: str) -> Callable[[S.Stated], bool]:
    return lambda s: s.experiment == experiment and text in json.dumps(s.path)


RULES: tuple[tuple[str, Callable[[S.Stated], bool]], ...] = (
    # Ensembl's record judged by sequence; the engine's reliability; the committees' and the connected identifiers'
    ("the sequence summary's pooled row of the tenths below 0.9 (decile `below_0.9`)",
     _filter("sequence", "below_0.9")),
    ("the sequence summary's table of gate 0, `item4_gate0.tsv`, written and declared", _file("item4_gate0.tsv",
                                                                                            "sequence")),
    ("the sequence summary's column `gate` of each held-out organism (`passed`, or the gate that failed)",
     _filter("sequence", '"gate"')),
    ("the sequence summary's integer count `<x>_k` beside `<x>_of`",
     _column("sequence", "idtrack_reaches_k", "idtrack_other_gene_k")),
    ("the reliability tables' integer count `right_exact` of units answered with exactly the truth's gene, and for "
     "the committees' truth the interval over the committee's id (`truth_unit_low`, `truth_unit_high`)",
     _column("reliability", "right_exact", "truth_unit_low")),
    ("the authority record's tables `committee_knows`, `committee_knows_paired` and `one_database`, with the wrong "
     "share's interval (`wrong_lo`, `wrong_hi`) by the resampling of committee ids",
     lambda s: s.experiment == "authority_record" and any(
         t in json.dumps(s.path) for t in ("committee_knows", "one_database"))),
    ("the connected identifiers' paired table and its sealed twin (`difference`, `difference_low`, "
     "`difference_high`)", _file("paired_homo_sapiens_idtrack-{label}_sealed.tsv", "connected")),
    ("the recount intervals' row pooled over every human library and its paired table",
     lambda s: s.experiment == "recount" and s.key.startswith("recount.pooled.")),
    ("the tools tables' column `block` (`history`, `no_history`, `at_earlier_release`, `all`) in `followed*.tsv` and "
     "`paired.tsv` and their twins, each block with the bootstrap over lineages", _filter("tools", '"block"')),
    # identifiers across modalities
    ("the crossmodal report's dating band as two numbers (`band_lo`, `band_hi`)",
     _column("crossmodal", "band_lo", "band_hi")),
    ("the crossmodal legacy cases' `half`, `rho_usual` and `rho_idtrack`", _column("crossmodal", "rho_usual",
                                                                                 "rho_idtrack")),
    ("the crossmodal arrays' table of platforms, `tables/arrays/platforms.tsv`, written and declared",
     _file("tables/arrays/platforms.tsv", "crossmodal")),
    ("the crossmodal network edges' `kept_right` with its share and interval, judged by protein units",
     _column("crossmodal", "kept_right_share")),
    ("the crossmodal graph-only summary's `table_rows` and `rows_share` with its interval",
     _column("crossmodal", "rows_share")),
    ("the crossmodal per-row rates' `none_share` with its interval over units", _column("crossmodal", "none_share")),
    # names in papers, deposits and lists
    ("the knowledge rates' stratum of years (`until_2010`, `since_2016`)", _filter("knowledge", '"year"')),
    ("the knowledge census's column `msigdb_sets` and the case's flag", _column("knowledge", "msigdb_sets")),
    ("the deposits' examples of one table (`one_table`, with `fold`, `route`, `n` and `right`)",
     _filter("uc_lists", "one_table")),
    ("the deposits' pooled table's `judged_units` as distinct series per half", _file("pooled_sealed.tsv",
                                                                                     "uc_lists")),
    ("the primer papers' signatures summary by stratum and its cases, published with `fold`",
     lambda s: s.experiment == "uc_lncrna" and (s.rel.startswith("signatures/") or s.rel.endswith("cases.tsv"))),
    ("the classifier's pooled table's `right` and `share_right` with its interval over deposits",
     _column("uc_models", "share_right")),
    # the paper's own stored cases
    ("the stored cases of Figure 1 written again (`idtrack-repro paper cases`): the half its rows are read on and the "
     "years of the lists' releases", lambda s: s.file.endswith("cases_fig1.json") and any(
         f in json.dumps(s.path) for f in ('"years"', '"read_half"'))),
)
"""What a step is still to write, and which declarations wait on it."""


def mark(declared: list[S.Stated]) -> list[S.Stated]:
    """The declarations with `waits` set by the first rule that matches each; an error where a rule matches none."""
    out, used = [], set()
    for s in declared:
        words = next((w for w, match in RULES if match(s)), "")
        used.add(words)
        out.append(dataclasses.replace(s, waits=words) if words else s)
    stale = [w for w, _ in RULES if w not in used]
    if stale:
        raise ValueError(f"a rule of what a step is still to write matches no declaration: {stale}")
    return out
