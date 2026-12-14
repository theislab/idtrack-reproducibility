"""Part 5.9 of the table of analyses made after the opening: the fold and the rules not applied (rows 9.1 to 9.4),
gene ids by era (row 9.5), the scorecard's verdicts at other margins (row 9.6), its rows item by item and its
verdicts with each database's own history file first (row 9.7), the bin of the stated share kept by gene id and the
fates of the genes a join loses (row 9.8), and the stated numbers whose halves differ (row 9.9).

Rows 9.1 and 9.2 measure how much of a held-out half the development set of questions names. That set is the modest
set of the accuracy harness's families A and A* (`<families>/<family>/panels/<organism>/modest_v<k>.parquet`), drawn
before the fold and not divided by it. An Ensembl gene id that one of its questions asks is taken to its lineage as the
fold drew it (`fold.lineage_units` on `fold.drawn_pairs`, Ensembl's record of `fold.RECORD_RELEASE`), the unit of the
record experiment's fold. Beside it stands a wider reading: every gene id the modest questions ask, together with every
gene id the accuracy harness's questions name, asked or expected (`<harness>/queries/<organism>/v<k>.jsonl.gz`).

Row 9.3 measures how the expression compendium's fold, drawn by gene id, splits the lineages of the same drawn record.
Row 9.4 reads, from the contests' sealed tables of judged units, what IDTrack 0.2.0's stored answer is on the units of
two rules it does not apply. The answers are the reliability of answers' stored answers, which ask IDTrack's default
call for every unit of the contests' reference.

Row 9.5 reads the joins of two releases' gene lists (`joins`, `results/experiments/joins/<organism>/<label>/
pairs.tsv.gz`: the join by gene id, protein-coding genes, every gene, the stratum of all genes), each pair's kept share
as the record experiment's statements make it (`record.facts.rates`: the genes kept by either tier of the record over
the genes asked), each release's assembly from the record experiment's table of events: the median kept share within
each assembly at distances in years (closed intervals), its least value and median over every pair on the newest
assembly with the largest distance, the pairs a user meets (`ERA_PAIRS`), and across the change from one assembly to
the next at the distance of the stated key (`ERA_YEARS`: five years, within half a year). Beside them, on the held-out
lineages across a change of assembly, each route's share pooled over the pairs IDTrack was asked, as the record
experiment's table of the joins pools them (`facts_<label>_joins_table`, basis `paired`; IDTrack's rows from its sealed
twin): the genes kept over the genes asked, IDTrack's in its three parts.

Row 9.6 gives the scorecard's verdicts (`paper.scorecard.verdict`, each row's sign of `design.SCORECARD`) at margins of
1, 2 and 3 points on each half, from the table of the halves (`results/paper/halves.tsv`): the rows ahead or within
the margin, and the rows behind. Row 9.7 reads each row's judged items of the sealed half from the experiment's
stored answers, taken as its own score takes them, and checks their number against the stated difference's judged
units where the item is the unit.

A share of lineages, each lineage counted once, takes the paper's Wilson interval (`paper.values.wilson`). A count of
lines takes none.
"""

from __future__ import annotations

import collections
import functools
import gzip
import json
import os
import re
from decimal import Decimal

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.paper.after.base import Row
from idtrack_reproducibility.paper.after.common import (REPOSITORY, count, data_root, iter_tsv, one, read_tsv, rel, row,
                                                        share, slug)
from idtrack_reproducibility.paper.sources import LABEL
from idtrack_reproducibility.target import TARGET

PART = "5.9"
ORGANISM = "homo_sapiens"
RECOUNT_CEILING = "oracle"
"""The recount's route whose per-gene table holds every gene of a pair, in the order the pooled genes are read in."""
FAMILIES = ("a", "astar")
"""The families of the development set of questions whose modest selections are read."""
GENE_ID = re.compile(r"ENS[A-Z]*G\d+")
RECORD_LINES = f"experiments/record/{ORGANISM}/agree_{LABEL}_lines.tsv.gz"
TOOLS = f"experiments/tools/runs/idtrack_{LABEL}_recorded/{ORGANISM}/outcomes.parquet"
EXPRESSION = "experiments/expression_twice/score/truth.tsv"
UNITS = f"results/experiments/sealed/contests/{LABEL}/units"
ANSWERS = f"experiments/reliability/{LABEL}/answers/{ORGANISM}.tsv.gz"


def asked_gene(qid: str) -> tuple[str, str, str] | None:
    """(the unversioned gene id, the release asked from, the release asked to) of a question whose asked id is an
    Ensembl gene id (`<kind>|<id>|<from>|<to>|...`); None for a question that asks another kind of id."""
    p = qid.split("|")
    if len(p) < 4 or not GENE_ID.fullmatch(p[1].split(".")[0]):
        return None
    return p[1].split(".")[0], p[2], p[3]


def named_genes(text: str) -> set[str]:
    """The unversioned Ensembl gene ids a text names."""
    return set(GENE_ID.findall(text))


def units_of(ids, lineage: dict) -> set[str]:
    """The lineage units of gene ids; an id the drawn record does not name is its own unit."""
    return {lineage.get(g, g) for g in ids}


def lineages_held(units, asked_units) -> int:
    """How many of `units` are among `asked_units`."""
    return len(set(units) & set(asked_units))


def split_lineages(genes) -> dict[str, set]:
    """{lineage: its genes} of the lineages that hold genes of both halves, from (gene, its lineage, its half)."""
    by = collections.defaultdict(set)
    for g, unit, half in genes:
        by[unit].add((g, half))
    return {u: {g for g, _ in s} for u, s in by.items() if len({h for _, h in s}) > 1}


def is_tie(genes: list[str]) -> bool:
    """Whether an answer names several genes."""
    return len(genes) > 1


def is_id_itself(genes: list[str], gene_id: str) -> bool:
    """Whether an answer is the id asked, alone."""
    return genes == [gene_id]


def is_record_tie(genes: list[str], record: list[str]) -> bool:
    """Whether an answer is the tie of exactly the record's genes."""
    return len(record) > 1 and sorted(genes) == sorted(record)


def units_whole(lines: list[tuple[str, bool]]) -> tuple[int, int]:
    """(units every line of which holds, units) of (unit, whether the line holds) pairs."""
    by = collections.defaultdict(list)
    for unit, hit in lines:
        by[unit].append(hit)
    return sum(all(v) for v in by.values()), len(by)


@functools.cache
def lineage() -> dict:
    """{gene id: its lineage unit} as the fold drew it."""
    return FO.lineage_units([], FO.drawn_pairs(ORGANISM))


def _modest():
    """The questions of the development set that ask a gene id (`asked_gene`), and the files read."""
    from pathlib import Path

    import pyarrow.parquet as pq

    from idtrack_reproducibility import config as CFG

    paths = sorted(p for fam in FAMILIES for p in (Path(CFG.get().families) / fam / "panels" / ORGANISM).glob(
        "modest_v*.parquet"))
    questions = [q for p in paths for q in pq.read_table(p, columns=["qid"]).column("qid").to_pylist()]
    return [x for x in map(asked_gene, questions) if x], [rel(p) for p in paths]


def _harness():
    """Every gene id the accuracy harness's questions name, asked or expected, and the files read."""
    from pathlib import Path

    from idtrack_reproducibility import config as CFG

    paths = sorted((Path(CFG.get().harness) / "queries" / ORGANISM).glob("v*.jsonl.gz"))
    ids = set()
    for p in paths:
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            for line in fh:
                ids |= named_genes(line)
    return ids, rel(Path(CFG.get().harness) / "queries" / ORGANISM) + "/v*.jsonl.gz"


def _halves(pairs, experiment):
    """{half: the units of (unit, fold) pairs on it}: the open half and the held-out half without the units seen
    before the freeze (`fold.halves`)."""
    pairs = sorted(set(pairs))
    return {h: {u for u, _ in part} for h, part, _ in FO.halves(pairs, experiment, lambda x: x[0], lambda x: x[1])
            if h in ("open", "sealed")}


def development_rows() -> list[Row]:
    """Rows 9.1 and 9.2."""
    import pandas as pd

    from idtrack_reproducibility.paper.values import wilson

    asked, modest_src = _modest()
    harness, harness_src = _harness()
    lin = lineage()
    by_question = units_of((g for g, _, _ in asked), lin)
    by_mention = by_question | units_of(harness, lin)
    halves = _halves(((r["unit"], r["fold"]) for r in iter_tsv(data_root() / RECORD_LINES)), "record")
    modest = "; ".join(modest_src)
    out = []
    for half, units in halves.items():
        words = "open" if half == "open" else "held-out (the units seen before the freeze left out)"
        for name, hit_units, what, src in (
                ("lineages_asked_by_development", by_question,
                 "an old gene id that a question of the development set asks (the modest selections of families A "
                 "and A*, a question whose asked id is an Ensembl gene id)", modest),
                ("lineages_named_by_development", by_mention,
                 "a gene id that a question of the development set asks, or that a question of the accuracy "
                 "harness names, asked or expected", f"{modest}; {harness_src}")):
            k, n = lineages_held(units, hit_units), len(units)
            lo, hi = wilson(k, n)
            out.append(row(PART, "9.1", f"after.record.{name}.{half}", "record", half, "share", share(k, n),
                           f"the {words} human lineages of the record experiment's fold: those that hold {what}, the "
                           "id taken to its lineage as the fold drew it", f"{RECORD_LINES}; {src}", k=k, n=n, low=lo,
                           high=hi, interval="wilson"))
    verbatim = set(asked)
    t = pd.read_parquet(data_root() / TOOLS, columns=["qid", "unit", "fold", "kept"])
    t = t[t["kept"]]
    lines = list(zip(t["unit"], t["fold"], t["qid"]))
    for h, part, _ in FO.halves(lines, "tools", lambda x: x[0], lambda x: x[1]):
        if h not in ("open", "sealed"):
            continue
        k = sum(1 for _, _, q in part if asked_gene(q) in verbatim)
        words = "open" if h == "open" else "held-out"
        out.append(count(PART, "9.2", f"after.tools.lines_asked_by_development.{h}", "tools", h, k, len(part),
                         f"the {words} human lines of the comparison with other tools (kept lines): those whose "
                         "question (the gene id, the release asked from, the release asked to) a question of the "
                         "development set asks as it stands (the modest selections of families A and A*)",
                         f"{TOOLS}; {modest}"))
    return out


def expression_rows() -> list[Row]:
    """Row 9.3."""
    lin = lineage()
    genes = []
    for r in read_tsv(data_root() / EXPRESSION):
        if r["evaluable"] == "True":
            g = r["id"].replace("_PAR_Y", "")
            genes.append((r["id"], lin.get(g, g), r["fold"]))
    split = split_lineages(genes)
    lineages = len({u for _, u, _ in genes})
    inside = sum(len(v) for v in split.values())
    what = ("the evaluable genes of the expression compendium (rows of the earlier table, its unit the unversioned "
            "gene id), each taken to its lineage as the fold drew it on Ensembl's record of release "
            f"{FO.RECORD_RELEASE}")
    return [count(PART, "9.3", "after.expression_twice.lineages_split_by_fold", "expression_twice", "both",
                  len(split), lineages, f"the lineages of {what}: those that hold evaluable genes of both halves",
                  EXPRESSION),
            count(PART, "9.3", "after.expression_twice.genes_in_split_lineages", "expression_twice", "both", inside,
                  len(genes), f"{what}: those in a lineage that holds evaluable genes of both halves", EXPRESSION)]


def contests_rows() -> list[Row]:
    """Row 9.4."""
    from idtrack_reproducibility.experiments.reliability import tables as RT

    answers = {(r["set"], r["gene_id"], str(r["read"])): r
               for r in RT.read_answers(data_root() / ANSWERS)}

    def genes_of(key):
        a = answers.get(key)
        if a is None:
            raise ValueError(f"{key}: no stored answer of IDTrack")
        return [g for g in a["genes"].split(";") if g]

    def table(contest):
        rel_ = f"{UNITS}/{contest}_sealed.tsv"
        return [r for r in read_tsv(REPOSITORY / rel_) if r["organism"] == ORGANISM and r["half"] == "sealed"], rel_

    out = []
    first, src1 = table("first_exception")
    cases = (
        ("first_exception", "same", "idtrack_tie", [r for r in first if r["relation"] == "same" and
                                                    r["truth"] == "molecules"], "listed",
         lambda r, g: is_tie(g), "the rule of the first exception (an id listed at the release read and at the "
         "target while content names one other gene), within one assembly, judged by the molecules",
         "IDTrack's answer is a tie", src1),
        ("first_exception", "chain", "idtrack_id_itself", [r for r in first if r["relation"] == "chain" and
                                                           r["truth"] == "molecules"], "listed",
         lambda r, g: is_id_itself(g, r["gene_id"]), "the rule of the first exception, through a change of assembly, "
         "judged by the molecules", "IDTrack's answer is the id itself", src1),
    )
    separator, src2 = table("content_as_separator")
    cases += (
        ("content_as_separator", "chain", "idtrack_record_tie",
         [r for r in separator if r["relation"] == "chain" and r["truth"] == "sequence" and r["cls"] == "as_worded"],
         "retired", lambda r, g: is_record_tie(g, [x for x in r["record"].split(";") if x]),
         "the rule that separates the record's successors by content (the record names several genes and content names "
         "one of them, as the rule words it), through a change of assembly, judged by the sequence",
         "IDTrack's answer is the tie of exactly the record's genes", src2),
    )
    for contest, relation, stem, lines, set_, hit, rule, what, src in cases:
        hits = [(r["unit"], hit(r, genes_of((set_, r["gene_id"], r["read"])))) for r in lines]
        k = sum(h for _, h in hits)
        ku, nu = units_whole(hits)
        base = (f"the judged held-out human lines of {rule} (the contests' sealed table of judged units), with "
                "IDTrack's stored answer (the reliability of answers, IDTrack's default call)")
        source = f"{src}; {ANSWERS}"
        out.append(count(PART, "9.4", f"after.contests.{contest}.{relation}.{stem}.lines", "contests", "sealed", k,
                         len(hits), f"{base}: the lines on which {what}", source))
        out.append(count(PART, "9.4", f"after.contests.{contest}.{relation}.{stem}.units", "contests", "sealed", ku,
                         nu, f"{base}: the judged units on every line of which {what}", source))
    return out


# --- row 9.5: gene ids by era -----------------------------------------------------------------------------------------


JOINS = f"results/experiments/joins/{ORGANISM}/{LABEL}/pairs.tsv.gz"
EVENTS = f"results/experiments/record/{ORGANISM}/facts_{LABEL}_events.tsv"
JOINS_TABLE = f"results/experiments/record/{ORGANISM}/facts_{LABEL}_joins_table.tsv"
JOINS_TABLE_S = f"results/experiments/sealed/record/{ORGANISM}/facts_{LABEL}_joins_table_sealed.tsv"
ERA_DISTANCES = ((1, 2), (3, 4), (4, 5.5))
"""Row 9.5: the distances in years (closed intervals) at which the median within one assembly is given."""
ERA_YEARS = 5
"""Row 9.5: the distance of the stated key (`joins.id_kept_share`: five years, within half a year), at which the join
across a change of assembly is given."""
ERA_PAIRS = ((55, 75), (75, 76), (75, 98), (93, TARGET), (98, TARGET), (84, TARGET))
"""Row 9.5: pairs of releases a user meets: the first and the last release on GRCh37, the last on GRCh37 and the first
on GRCh38, and the releases of the vendor's references (84, 93, 98) with each other and with the target."""
ACROSS_ROUTES = (("id", "a join by gene id", ("kept_gene_record",)),
                 ("release_aware", "Ensembl's gene history walked", ("kept_gene_record",)),
                 ("symbol", "a join by name", ("kept_gene_record", "kept_transcript_record")),
                 ("idtrack", "IDTrack", ("kept_gene_record", "kept_transcript_record",
                                         "matched_without_record_same_place")))
"""Row 9.5: the routes across a change of assembly and the columns of the joins' table whose genes each keeps (a join
by name, as the stated key `joins.across_symbol_kept_share` adds them, by either tier)."""
IDTRACK_PARTS = (("gene_history", "kept_gene_record", "by Ensembl's gene history"),
                 ("transcripts", "kept_transcript_record", "by the successor by transcripts"),
                 ("same_place", "matched_without_record_same_place", "at the identical place"))


def era_rows() -> list[Row]:
    """Row 9.5 (the pairs of every release on the human graph; the held-out lineages across a change of assembly)."""
    import pandas as pd

    from idtrack_reproducibility.experiments.record import facts as RF

    p = pd.read_csv(REPOSITORY / JOINS, sep="\t")
    p = RF.rates(p[(p.route == "id") & (p.gene_set == "protein_coding") & (p.list == "all") & (p.stratum == "all:all")])
    events = pd.read_csv(REPOSITORY / EVENTS, sep="\t")
    assembly = dict(zip(events.release, events.assembly))
    p = p.assign(a1=p.r1.map(assembly), a2=p.r2.map(assembly))
    src = f"{JOINS}; {EVENTS}"
    pop = "the pairs of releases of the human graph, protein-coding genes, joined by gene id"
    out = []
    order = list(dict.fromkeys(events.sort_values("release").assembly))
    newest = order[-1]
    for asm in order[1:]:  # the oldest assembly's releases precede the release the joins start from
        within = p[(p.a1 == asm) & (p.a2 == asm)]
        for lo, hi in ERA_DISTANCES:
            w = within[(within.years_apart >= lo) & (within.years_apart <= hi)]
            if w.empty:
                continue
            out.append(row(PART, "9.5", f"after.joins.id_kept.{asm.lower()}.years_{str(lo).replace('.', '_')}_"
                           f"{str(hi).replace('.', '_')}", "joins", "both", "share", float(w.kept_all_share.median()),
                           f"{pop}, both releases on {asm}, {lo} to {hi} years apart: the median share of the genes of "
                           "the older list the join keeps", src, n=len(w)))
        if asm == newest:
            for name, value, words in (("min", within.kept_all_share.min(), "the least share kept"),
                                       ("median", within.kept_all_share.median(), "the median share kept")):
                out.append(row(PART, "9.5", f"after.joins.id_kept.{asm.lower()}.{name}", "joins", "both", "share",
                               float(value), f"{pop}, both releases on {asm}, every such pair: {words}", src,
                               n=len(within)))
            out.append(row(PART, "9.5", f"after.joins.id_kept.{asm.lower()}.max_years", "joins", "both", "count",
                           float(within.years_apart.max()), f"{pop}, both releases on {asm}: the largest distance in "
                           "years between two such releases", src, n=len(within)))
    for r1, r2 in ERA_PAIRS:
        x = p[(p.r1 == r1) & (p.r2 == r2)]
        if len(x) != 1:
            raise ValueError(f"{len(x)} rows of the joins for the pair {r1} to {r2}")
        x = x.iloc[0]
        out.append(row(PART, "9.5", f"after.joins.id_kept.pair_{r1}_{r2}", "joins", "both", "share",
                       float(x.kept_all_share), f"{pop}: release {r1} ({x.a1}) to release {r2} ({x.a2}), "
                       f"{x.years_apart} years apart: the share of the genes of the older list the join keeps", src,
                       k=int(x.kept_all), n=int(x.asked)))
    for a, b in zip(order[1:], order[2:]):
        w = p[(p.a1 == a) & (p.a2 == b) & ((p.years_apart - ERA_YEARS).abs() <= 0.5)]
        out.append(row(PART, "9.5", f"after.joins.id_kept.across_{a.lower()}_{b.lower()}.years_{ERA_YEARS}", "joins",
                       "both", "share", float(w.kept_all_share.median()), f"{pop}, the older release on {a} and the "
                       f"newer on {b}, {ERA_YEARS} years apart within half a year: the median share of the genes of "
                       "the older list the join keeps", src, n=len(w)))
    table = [r for r in read_tsv(REPOSITORY / JOINS_TABLE) + read_tsv(REPOSITORY / JOINS_TABLE_S)
             if r["basis"] == "paired" and r["list"] == "all" and r["assembly_change"] == "1"
             and r["gene_set"] == "protein_coding" and r["fold"] == "sealed"]
    pick = {r["route"]: r for r in table}
    pairs = int(pick["idtrack"]["pairs"])
    pop = (f"the held-out lineages, the {pairs} pairs of releases across a change of assembly on which IDTrack was "
           "asked, protein-coding genes, pooled over the pairs")
    src = f"{JOINS_TABLE}; {JOINS_TABLE_S}"
    for route, words, columns in ACROSS_ROUTES:
        r = pick[route]
        if int(r["pairs"]) != pairs:
            raise ValueError(f"{route}: pooled over {r['pairs']} pairs, not {pairs}")
        k, n = sum(int(r[c]) for c in columns), int(r["genes"])
        out.append(row(PART, "9.5", f"after.joins.across_sealed.{route}", "joins", "sealed", "share", share(k, n),
                       f"{pop}: the share of the genes of the older list {words} keeps", src, k=k, n=n))
    r = pick["idtrack"]
    for name, column, words in IDTRACK_PARTS:
        k, n = int(r[column]), int(r["genes"])
        out.append(row(PART, "9.5", f"after.joins.across_sealed.idtrack.{name}", "joins", "sealed", "share",
                       share(k, n), f"{pop}: the share of the genes of the older list IDTrack keeps {words}", src, k=k,
                       n=n))
    return out


# --- row 9.6: the scorecard's verdicts at other margins ---------------------------------------------------------------


HALVES = "results/paper/halves.tsv"
MARGINS = (1, 2, 3)
"""Row 9.6: the margins in points at which the scorecard's verdicts are given again."""
HALF_WORDS = {"sealed": "the sealed half", "open": "the open half", "both": "both halves"}


def tally_rows() -> list[Row]:
    """Row 9.6: per margin and half, of the scorecard's rows with a paired difference, those ahead of the careful route
    or within the margin, and those behind it, by the scorecard's own verdict."""
    from idtrack_reproducibility.paper import design
    from idtrack_reproducibility.paper import scorecard as SCORE

    halves = {r["key"]: r for r in read_tsv(REPOSITORY / HALVES)}
    out = []
    for m in MARGINS:
        for half in ("sealed", "open", "both"):
            verdicts = []
            for r in design.SCORECARD["rows"]:
                if not r.get("difference"):
                    continue
                h = halves[r["difference"]]
                sign = r.get("sign", 1)
                est, lo, hi = (float(h[f"{half}_{c}"]) for c in ("estimate", "low", "high"))
                d = (sign * est, *sorted((sign * lo, sign * hi)))
                verdicts.append(SCORE.verdict(d, int(h[f"{half}_units"]), m / 100))
            judged = [v for v in verdicts if v in ("ahead", "within", "between", "behind")]
            for name, test, words in (("level_or_ahead", lambda v: v in ("ahead", "within"),
                                       "IDTrack ahead of the careful route or within the margin"),
                                      ("behind", lambda v: v == "behind", "IDTrack behind the careful route")):
                k = sum(map(test, judged))
                out.append(count(PART, "9.6", f"after.scorecard.{name}.margin_{m}.{half}", "scorecard", half, k,
                                 len(judged), f"the scorecard's rows with a verdict, read on {HALF_WORDS[half]} at a "
                                 f"margin of {m} points by its own rule: those with {words}", HALVES))
    return out


# ---- row 9.7: the scorecard's rows item by item, and the tally with each database's own file first -----------------



def answer_set(text: str) -> frozenset:
    """An answer as a set of genes, whatever separator its file writes between them (`;`, `|` or `,`); none is the
    empty set."""
    return frozenset(t for t in re.split(r"[;|,]", text or "") if t)


def discordance(pairs) -> tuple[int, int, int, int]:
    """(items, identical answers, right by IDTrack alone, right by the careful route alone) of `pairs`, each item as
    (IDTrack's answer, the careful route's answer, IDTrack right, the careful route right); answers are sets of
    genes."""
    pairs = list(pairs)
    return (len(pairs), sum(a == b for a, b, _, _ in pairs), sum(x and not y for _, _, x, y in pairs),
            sum(y and not x for _, _, x, y in pairs))


def _recount(pair: dict):
    """The genes of a recount row of the scorecard (`pair`: the stated keys' rule and releases, `paper.keys.routes`),
    pooled over every library of the organism, part main, the sealed half as the recount's intervals pool them (the
    per-gene tables are read here, each with its sealed twin, in the order of the ceiling's table: the module of the
    intervals is a step that no other module imports): per gene the two routes' answers, and which route places more
    of its molecules right (the difference is weighted by molecules)."""
    import pandas as pd

    from idtrack_reproducibility.experiments import sealed_twin as ST
    from idtrack_reproducibility.experiments.recount import layout as LY
    from idtrack_reproducibility.experiments.recount import score as SC
    from idtrack_reproducibility.experiments.recount import sources as S

    def genes(folder, route):
        """A route's per-gene table of one library, with its sealed twin beside it, read as one table."""
        path = os.path.join(folder, f"genes_{route}.tsv")
        parts = [pd.read_csv(q, sep="\t", keep_default_na=False, low_memory=False)
                 for q in (path, ST.twin_path(path)) if os.path.exists(q)]
        return pd.concat(parts, ignore_index=True).set_index("a_gene")

    idt, care = f"idtrack_{LABEL}", "release_aware_tiers"
    rule, a, b = pair["rule"], pair["a"], pair["b"]
    loaded = []
    for lib, s in S.LIBRARIES.items():
        if s["organism"] != ORGANISM:
            continue
        td = LY.path("truth", lib, rule, f"{a}_{b}")
        if os.path.exists(os.path.join(td, f"scores_{LABEL}.tsv")):
            base = genes(td, RECOUNT_CEILING)
            frame = base.reset_index()
            for route in (idt, care):
                table = genes(td, route)
                if len(table) != len(base) or not table.index.isin(base.index).all():
                    raise ValueError(f"{td}: the genes of {route} are not those of the ceiling's table")
                frame[f"right:{route}"] = table["right"].reindex(base.index).to_numpy(dtype=float)
            loaded.append(frame)
    x = pd.concat([SC.part(frame, "main") for frame in loaded], ignore_index=True)
    sealed = {h: y for h, y, _ in SC.halves(x)}["sealed"]
    g = sealed.groupby("a_gene", sort=True)[[f"right:{idt}", f"right:{care}"]].sum()
    answers = {}
    for route in (idt, care):
        t = pd.read_csv(LY.path("routes", ORGANISM, f"{a}_{b}", f"{route}.tsv"), sep="\t", dtype=str,
                        keep_default_na=False)
        answers[route] = dict(zip(t["a_gene"], t["answers"]))
    src = (f"experiments/recount/truth/<library>/{rule}/{a}_{b}/genes_<route>.tsv; "
           f"experiments/recount/routes/{ORGANISM}/{a}_{b}/<route>.tsv")
    return [(answer_set(answers[idt].get(gene, "")), answer_set(answers[care].get(gene, "")), ri > rc, rc > ri)
            for gene, ri, rc in zip(g.index, g[f"right:{idt}"], g[f"right:{care}"])], src


def _tools():
    """The kept lines of the scorecard's row of retired gene ids (task history, families A1 and A*, the sealed half as
    `tools.score.paired` takes it): IDTrack on recorded links against Ensembl's service followed to its end."""
    import pandas as pd

    from idtrack_reproducibility.experiments import sealed_twin as ST
    from idtrack_reproducibility.experiments.tools import score as SC

    idt, care = f"idtrack_{LABEL}_recorded", "rest_followed"
    runs = f"experiments/tools/runs/{{route}}/{ORGANISM}/outcomes.parquet"
    frames = []
    for route in (idt, care):
        d = pd.read_parquet(data_root() / runs.format(route=route))
        frames.append(d[d["kept"] & (d["block"] == "history")].assign(route=route))
    df = pd.concat(frames, ignore_index=True)
    sealed = {h: x for h, x, _ in ST.frame_halves(df, SC.EXPERIMENT, "unit", "fold")}["sealed"]
    a, b = (sealed[sealed["route"] == r].set_index("qid") for r in (idt, care))
    j = a.join(b[["kind", "got"]], rsuffix="_care", how="inner")
    return [(answer_set(str(x)), answer_set(str(y)), k == "right", kc == "right")
            for x, y, k, kc in zip(j["got"], j["got_care"], j["kind"], j["kind_care"])], runs.format(route="<route>")


def _connected(family: str):
    """The units of the scorecard's rows of other databases' identifiers (stratum main, the sealed half, truth a
    gene): IDTrack's default call against the release's table walked."""
    from idtrack_reproducibility.experiments import sealed_twin as ST
    from idtrack_reproducibility.experiments.connected import common as C
    from idtrack_reproducibility.experiments.connected import score as SC

    path = f"{C.derived_dir('score')}/units_{ORGANISM}_idtrack-{LABEL}.tsv.gz"
    units = C.read_tsv(path)
    whole = units[(units["family"] == family) & (units["stratum"] == "main")]
    part = {h: d for h, d, _ in ST.frame_halves(whole, SC.EXPERIMENT, "identifier", "fold")}["sealed"]
    g = part[part["truth_kind"] == "genes"]
    return [(answer_set(x), answer_set(y), cx == "right", cy == "right") for x, y, cx, cy in
            zip(g["idtrack_inferred_answer"], g["release_walk_answer"], g["idtrack_inferred_class"],
                g["release_walk_class"])], rel(path)


def _committee():
    """The lines of the scorecard's row of symbols HGNC knows (reading truth, the changed symbols HGNC's file reads,
    the sealed half as `authority_record.score.paired` takes them): IDTrack against HGNC's table (`updater`). Every
    line is of the changed stratum, whose weight is one."""
    from idtrack_reproducibility.experiments.authority_record import score as SC
    from idtrack_reproducibility.experiments.authority_record import store as S
    from idtrack_reproducibility.experiments.authority_record.lines import read_gz

    by = collections.defaultdict(dict)
    for f in (f"symbols_{ORGANISM}.tsv.gz", f"symbols_{ORGANISM}_sealed.tsv.gz"):
        for r in read_gz(f"{S.exp_dir()}/scores/{f}"):
            r["updater_answers"] = int(r["updater_answers"] or 0)
            if r["reading"] == "truth" and SC.committee_knows(r) and r["outcome"] in SC.SCORED:
                by[r["qid"]][r["route"]] = r
    pairs = [(v["idtrack_inferred"], v["updater"]) for v in by.values() if "idtrack_inferred" in v and "updater" in v]
    sealed, _ = SC.halves(pairs, lambda p: p[0]["unit"], lambda p: p[0]["fold"])["sealed"]
    return [(answer_set(x["targets"]), answer_set(y["targets"]), x["outcome"] == "right", y["outcome"] == "right")
            for x, y in sealed], f"experiments/authority_record/scores/symbols_{ORGANISM}[_sealed].tsv.gz"


def _gwas(idtrack: str = "idtrack_date"):
    """The names of the scorecard's row of association papers (the changed names of the sealed half as
    `uc_gwas.score.halves` takes them): IDTrack (`idtrack`) against the authors' recipe of five sources, right
    within a megabase of the paper's lead variant."""
    import pandas as pd

    from idtrack_reproducibility.experiments.uc_gwas import paths as P
    from idtrack_reproducibility.experiments.uc_gwas import score as SC

    path = P.scores(LABEL, "lines.tsv.gz")
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    sealed = {s: d for s, d, _ in SC.halves(df)}["sealed"]
    d = dict(SC.subsets(sealed))["changed"]
    x, y = SC.flags(d, idtrack)["right_1mb"], SC.flags(d, "composite")["right_1mb"]
    return [(answer_set(a), answer_set(b), bool(p), bool(q)) for a, b, p, q in
            zip(d[idtrack], d["composite"], x, y)], rel(path)


def _primers():
    """The names printed with primers of the sealed half (`uc_lncrna.score.halves`): IDTrack given no release
    against the newest archived table, right by the primers."""
    from idtrack_reproducibility.experiments.uc_lncrna import paths as P
    from idtrack_reproducibility.experiments.uc_lncrna import score as SC

    path = P.scores(LABEL, "lines.tsv")
    lines = SC.read_tsv(path)
    sealed = {h: p for h, p, _ in SC.halves(lines)}["sealed"]
    by = collections.defaultdict(dict)
    for ln in sealed:
        if ln["truth"] == "primer":
            by[(ln["unit"], ln["name"])][ln["route"]] = ln
    return [(answer_set(v["idtrack_undated"]["answer"]), answer_set(v["newest"]["answer"]),
             v["idtrack_undated"]["outcome"] == "right", v["newest"]["outcome"] == "right")
            for v in by.values() if "idtrack_undated" in v and "newest" in v], rel(path)


def concordance_rows() -> list[Row]:
    """Row 9.7: per row of the scorecard with a paired difference, on its judged items of the sealed half, the items
    to which IDTrack and the careful route give the identical answer (the same genes, or both none), and the two
    discordant counts: items IDTrack reads right and the careful route does not, and the reverse, by the experiment's
    own outcome (in the recount, a gene of which one route places more molecules right). Each item count is checked
    against the judged units of the stated difference where the item is the unit. And for the association papers,
    IDTrack given no release against the recipe, as the experiment's paired table stores it."""
    from idtrack_reproducibility.paper import design

    halves = {r["key"]: r for r in read_tsv(REPOSITORY / HALVES)}
    from idtrack_reproducibility.paper.keys import routes as KR

    readers = {"within": lambda: _recount(KR.WITHIN), "across": lambda: _recount(KR.ACROSS),
               "retired": _tools, "uniprot": lambda: _connected("uniprot_unreviewed"), "committee": _committee,
               "gwas": _gwas, "primers": _primers, "ncbi": lambda: _connected("ncbi_gene")}
    item = {"within": "genes (each weighted by its molecules in the difference)", "across": "genes (each weighted by "
            "its molecules in the difference)", "retired": "lines", "uniprot": "accessions", "committee": "lines",
            "gwas": "names", "primers": "names", "ncbi": "gene ids"}
    judged = {"within": True, "across": True, "uniprot": True, "ncbi": True}
    words = {p["idtrack"]: p.get("concordance", ("",))[0] for p in design.SCORECARD_PRINTED}
    keyed = [(words.get(r["idtrack"], ""), r) for r in design.SCORECARD["rows"] if r.get("difference")]
    if sorted(w for w, _ in keyed) != sorted(readers):
        raise ValueError("the scorecard's rows with a difference are not those of row 9.7 "
                         "(`design.SCORECARD_PRINTED`, `concordance`)")
    out = []
    for word, r in keyed:
        pairs, src = readers[word]()
        n, same, idt, care = discordance(pairs)
        if judged.get(word) and n != int(halves[r["difference"]]["sealed_units"]):
            raise ValueError(f"{word}: {n} items, not the {halves[r['difference']]['sealed_units']} judged units")
        pop = f"the judged {item[word]} of the scorecard's row '{r['kind']}', the sealed half"
        stem = f"after.scorecard.concordance.{word}"
        out.append(row(PART, "9.7", f"{stem}.identical", "scorecard", "sealed", "share", share(same, n),
                       f"{pop}: those to which IDTrack and the careful route give the identical answer (the same "
                       "genes, or both none)", src, k=same, n=n))
        out.append(count(PART, "9.7", f"{stem}.idtrack_only", "scorecard", "sealed", idt, n,
                         f"{pop}: those IDTrack reads right and the careful route does not", src))
        out.append(count(PART, "9.7", f"{stem}.careful_only", "scorecard", "sealed", care, n,
                         f"{pop}: those the careful route reads right and IDTrack does not", src))
    src = f"results/experiments/sealed/uc_gwas/scores/{LABEL}/paired_sealed.tsv"
    p = one(read_tsv(REPOSITORY / src), scope="sealed", a="idtrack_none", b="composite", subset="changed")
    out.append(row(PART, "9.7", "after.scorecard.undated.gwas_minus_recipe", "uc_gwas", "sealed", "points",
                   100 * float(p["right_1mb_diff"]), "the changed names of association papers of the sealed half: the "
                   "share IDTrack given no release reads right (a gene within a megabase of the paper's lead variant) "
                   "less the share the authors' recipe of five sources reads right, paired, in points", src,
                   n=int(p["papers"]), low=100 * float(p["right_1mb_diff_lo"]),
                   high=100 * float(p["right_1mb_diff_hi"]), interval="bootstrap over papers"))
    return out


FILE_ROWS = {"table1.protein.margin": "uniprot_unreviewed", "table1.ncbi.margin": "ncbi"}
"""Row 9.7: the scorecard's rows whose database's own history file was read after the opening (part 5.4, rows 4.1
and 4.2), by the stated key of their difference and the word of the rows of part 5.4."""


def files_first_rows() -> list[Row]:
    """Row 9.7: the scorecard's verdicts with each database's own history file as the careful route of its two rows
    (part 5.4's route A, on the same units: IDTrack less the file read first) and the declared careful route of every
    other row, by the scorecard's own rule at its margin on the sealed half: the verdict of each of the two rows, and
    the rows ahead, within, between and behind, and ahead or within."""
    from idtrack_reproducibility.paper import design
    from idtrack_reproducibility.paper import scorecard as SCORE
    from idtrack_reproducibility.paper.after import part4_authority_connected as P4

    files = {r.name: r for r in P4.connected()}
    halves = {r["key"]: r for r in read_tsv(REPOSITORY / HALVES)}
    verdicts = []
    out = []
    for r in design.SCORECARD["rows"]:
        if not r.get("difference"):
            continue
        if r["difference"] in FILE_ROWS:
            word = FILE_ROWS[r["difference"]]
            d = files[f"after.connected.{word}.idtrack_minus_history_first"]
            v = SCORE.verdict((float(d.value) / 100, float(d.low) / 100, float(d.high) / 100), int(d.n))
            out.append(row(PART, "9.7", f"after.scorecard.files_first.{word}.verdict", "scorecard", "sealed", "text",
                           v, f"the scorecard's row '{r['kind']}' with the database's own history file read first as "
                           "its careful route (part 5.4): its verdict by the scorecard's rule at its margin", HALVES))
        else:
            h = halves[r["difference"]]
            sign = r.get("sign", 1)
            est, lo, hi = (float(h[f"sealed_{c}"]) for c in ("estimate", "low", "high"))
            v = SCORE.verdict((sign * est, *sorted((sign * lo, sign * hi))), int(h["sealed_units"]))
        verdicts.append(v)
    judged = [v for v in verdicts if v in ("ahead", "within", "between", "behind")]
    pop = ("the scorecard's rows with a verdict, on the sealed half at its margin, with each database's own history "
           "file as the careful route of the rows of NCBI gene ids and unreviewed UniProt accessions")
    for name, test, words in (("level_or_ahead", lambda v: v in ("ahead", "within"), "ahead or within the margin"),
                              ("ahead", lambda v: v == "ahead", "ahead"), ("within", lambda v: v == "within",
                                                                            "within the margin"),
                              ("between", lambda v: v == "between", "between"),
                              ("behind", lambda v: v == "behind", "behind")):
        k = sum(map(test, judged))
        out.append(count(PART, "9.7", f"after.scorecard.files_first.{name}", "scorecard", "sealed", k, len(judged),
                         f"{pop}: those with IDTrack {words}", f"{HALVES}; part 5.4, rows 4.1 and 4.2"))
    return out


# ---- row 9.8: the bin of the stated share kept by gene id, and the fates of the genes the join loses ----------------


JOINS_SEALED = f"results/experiments/sealed/joins/{ORGANISM}/{LABEL}/pairs_sealed.tsv.gz"
FATES = (("renamed", "lost_renamed"), ("other_version", "lost_other_version"), ("no_symbol", "lost_no_symbol"),
         ("replaced_gene_record", "lost_replaced"), ("replaced_transcript_record", "lost_replaced_t2"),
         ("retired_gene_there", "lost_retired_gene_there"), ("retired_no_gene_there", "lost_retired_no_gene_there"),
         ("retired_undecided", "lost_retired_undecided"), ("left_out_by_filter", "lost_left_out_by_filter"))
"""Row 9.8: the fates of a gene the join loses, by the joins' columns: the gene a later id holds by Ensembl's gene
history or by the successor by transcripts, or retired with or without a gene at its place in the newer release."""


def bin_rows() -> list[Row]:
    """Row 9.8: the pairs of releases the stated key `joins.id_kept_share` pools (protein-coding genes joined by gene
    id, both halves, no change of assembly, five years apart within half a year, as `record.facts` takes them): how
    many, the least and the most years apart, how many on each assembly, and the least share kept; and for each pair
    of row 9.5, the genes the join loses by their fate."""
    import pandas as pd

    from idtrack_reproducibility.experiments.record import facts as RF

    p = pd.concat([pd.read_csv(REPOSITORY / f, sep="\t") for f in (JOINS, JOINS_SEALED)], ignore_index=True)
    p = RF.rates(p[(p.route == "id") & (p.gene_set == "protein_coding") & (p.list == "all")])
    events = pd.read_csv(REPOSITORY / EVENTS, sep="\t")
    assembly = dict(zip(events.release, events.assembly))
    both = p[p.stratum == "fold:both"].assign(a1=lambda x: x.r1.map(assembly))
    w = both[((both.years_apart - ERA_YEARS).abs() <= 0.5) & (both.assembly_change == 0)]
    src = f"{JOINS}; {JOINS_SEALED}; {EVENTS}"
    pop = (f"the pairs of releases the stated share kept by gene id pools (protein-coding genes, both halves, both "
           f"releases on one assembly, {ERA_YEARS} years apart within half a year)")
    out = [row(PART, "9.8", "after.joins.id_kept_bin.pairs", "joins", "both", "count", len(w), pop, src, n=len(w)),
           row(PART, "9.8", "after.joins.id_kept_bin.years_least", "joins", "both", "count",
               float(w.years_apart.min()), f"{pop}: the least distance in years", src, n=len(w)),
           row(PART, "9.8", "after.joins.id_kept_bin.years_most", "joins", "both", "count",
               float(w.years_apart.max()), f"{pop}: the largest distance in years", src, n=len(w)),
           row(PART, "9.8", "after.joins.id_kept_bin.median", "joins", "both", "share",
               float(w.kept_all_share.median()), f"{pop}: the median share kept (the stated key)", src, n=len(w))]
    for asm, x in w.groupby("a1"):
        out.append(count(PART, "9.8", f"after.joins.id_kept_bin.{asm.lower()}", "joins", "both", len(x), len(w),
                         f"{pop}: those on {asm}", src))
    least = w.loc[w.kept_all_share.idxmin()]
    out.append(row(PART, "9.8", "after.joins.id_kept_bin.least", "joins", "both", "share",
                   float(least.kept_all_share), f"{pop}: the least share kept, of release {int(least.r1)} "
                   f"({least.a1}) to {int(least.r2)}, {least.years_apart} years apart", src, k=int(least.kept_all),
                   n=int(least.asked)))
    rest = w.drop(index=least.name)
    out.append(row(PART, "9.8", "after.joins.id_kept_bin.least_of_the_rest", "joins", "both", "share",
                   float(rest.kept_all_share.min()), f"{pop}, every pair but that of the least share: the least share "
                   "kept", src, n=len(rest)))
    allp = p[p.stratum == "all:all"]
    for r1, r2 in ERA_PAIRS:
        x = allp[(allp.r1 == r1) & (allp.r2 == r2)]
        if len(x) != 1:
            raise ValueError(f"{len(x)} rows of the joins for the pair {r1} to {r2}")
        x = x.iloc[0]
        lost = int(sum(int(x[c]) for _, c in FATES))
        out.append(count(PART, "9.8", f"after.joins.id_lost.pair_{r1}_{r2}", "joins", "both", lost, int(x.asked),
                         f"the protein-coding genes of release {r1} joined by gene id to release {r2}: those the "
                         "join loses", JOINS))
        for name, column in FATES:
            out.append(count(PART, "9.8", f"after.joins.id_lost.pair_{r1}_{r2}.{name}", "joins", "both",
                             int(x[column]), lost, f"the protein-coding genes of release {r1} the join by gene id to "
                             f"release {r2} loses: those of fate {column[5:]}", JOINS))
    return out


# ---- row 9.9: the stated numbers whose halves differ -----------------------------------------------------------------


STATED = "results/paper/stated.tsv"
DIFFERENCE_COLUMN = re.compile(r"(^|_)(diff|difference)(_|$)|^vs_")
"""Row 9.9: a stated number is a difference of two routes' shares when the column its estimate is read from
(the first of the list's `column`) names one: `diff` or `difference` as a word of it, or `vs_` at its start."""


def _points(x: str) -> float:
    """A share (or a difference of shares) in points, without the float's noise of a product."""
    return float(Decimal(x) * 100)


def halves_rows() -> list[Row]:
    """Row 9.9: of the stated numbers with an interval of the difference of their halves (`paper.halves`), those
    whose interval excludes zero; and for each of them its value on the open half and on the sealed half, and the
    difference, sealed less open, as `paper.halves` stores them: the difference in points, and each half's value in
    points where the stated number is itself a difference (`DIFFERENCE_COLUMN`), else as a share."""
    rows_ = read_tsv(REPOSITORY / HALVES)
    columns = {}
    for r in read_tsv(REPOSITORY / STATED):
        c = r["column"]
        columns[r["key"]] = json.loads(c)[0] if c.startswith("[") else c
    with_interval = [r for r in rows_ if r["difference_low"] not in ("", "nan")]
    differ = [r for r in with_interval if r["differs"] == "1"]
    out = [count(PART, "9.9", "after.halves.differ", "paper", "both", len(differ), len(with_interval),
                 "the stated numbers with an interval of the difference of their halves: those whose interval "
                 "excludes zero", HALVES)]
    for r in sorted(differ, key=lambda r: r["key"]):
        stem = f"after.halves.{slug(r['key'])}"
        pop = f"the stated number {r['key']} ({r['experiment']})"
        unit, value = (("points", _points) if DIFFERENCE_COLUMN.search(columns[r["key"]])
                       else ("share", float))
        out.append(row(PART, "9.9", f"{stem}.open", r["experiment"], "open", unit, value(r["open_estimate"]),
                       f"{pop}: its value on the open half (its interval as `paper.halves` stores it)", HALVES,
                       n=int(r["open_units"])))
        out.append(row(PART, "9.9", f"{stem}.sealed", r["experiment"], "sealed", unit, value(r["sealed_estimate"]),
                       f"{pop}: its value on the sealed half (its interval as `paper.halves` stores it)", HALVES,
                       n=int(r["sealed_units"])))
        out.append(row(PART, "9.9", f"{stem}.sealed_minus_open", r["experiment"], "both", "points",
                       _points(r["difference"]), f"{pop}: its value on the sealed half less that on the open half, "
                       "in points (its interval, from the two halves' intervals, as `paper.halves` stores it)", HALVES))
    return out


def rows() -> list[Row]:
    """Every row of part 5.9."""
    return (development_rows() + expression_rows() + contests_rows() + era_rows() + tally_rows()
            + concordance_rows() + files_first_rows() + bin_rows() + halves_rows())
