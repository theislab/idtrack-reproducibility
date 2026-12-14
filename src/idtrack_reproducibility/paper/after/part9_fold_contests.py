"""Part 5.9 of the table of analyses made after the opening: the fold and the rules not applied (rows 9.1 to 9.4),
gene ids by era (row 9.5) and the scorecard's verdicts at other margins (row 9.6).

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
the margin, and the rows behind.

A share of lineages, each lineage counted once, takes the paper's Wilson interval (`paper.values.wilson`). A count of
lines takes none.
"""

from __future__ import annotations

import collections
import functools
import gzip
import re

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.paper.after.base import Row
from idtrack_reproducibility.paper.after.common import REPOSITORY, count, data_root, iter_tsv, read_tsv, rel, row, share
from idtrack_reproducibility.paper.sources import LABEL
from idtrack_reproducibility.target import TARGET

PART = "5.9"
ORGANISM = "homo_sapiens"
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


def rows() -> list[Row]:
    """Every row of part 5.9."""
    return development_rows() + expression_rows() + contests_rows() + era_rows() + tally_rows()
