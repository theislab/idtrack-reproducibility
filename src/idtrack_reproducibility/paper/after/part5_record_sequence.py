"""Part 5.5 of the table of analyses made after the opening: the record, the sequence and the organisms (rows 5.1 to
5.9 of the paper's note), from the sequence experiment's scored lines and IDTrack's stored answers, the contests'
sealed outcomes and the reliability of answers.

Every population is read as the stated numbers of the same experiment read it: the retired gene ids on the primary
assembly at the target release; on an organism on which development read, the sealed half of the fold without the
lineages on the list of what was seen (`fold.halves`); on an organism on which nothing was developed, both halves
(every unit of it is held out). What decided an answer is IDTrack's own `decided_by` in the stored answer (the one
asked with inferred links allowed, the answer the scored line reads). Shares of the sequence experiment carry the
experiment's own bootstrap over lineages (`sequence.score.boot`); shares of the contests and of the reliability of
answers carry Wilson's interval, as their tables do.

Row 5.7 reads the reliability of answers again unit by unit, which needs the truths of sequence and molecules: it is
computed by `engine_ties` and stored under `results/paper/after/` (`TIES`), and the row reads that table, so that the
table of analyses is written again without the truths. Row 5.8 sets its lines beside the reliability of answers' cell
of answers decided by content through a chain, judged by sequence, and judges them by that experiment's rule; both
need the truth of sequence, read once by `tier2_reliability` and stored as `TIER2_RELIABILITY`.
"""

from __future__ import annotations

import collections
import csv
import functools
import gzip
import json
import os
from pathlib import Path

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.paper.after.base import Row

REPOSITORY = Path(__file__).resolve().parents[4]
LABEL = "0.2.0"
PART = "5.5"
SEQ = "experiments/sequence/products/full"
"""The sequence experiment's products, relative to the data root."""
SUMMARY = "results/experiments/sequence/products/full/summary_0.2.0"
"""The sequence experiment's published summary, relative to the repository."""
CONTESTS = "results/experiments/sealed/contests/0.2.0/outcomes"
RELIABILITY = "results/experiments/sealed/reliability/0.2.0/tables/reliability_by_kind_sealed.tsv"
TIES = "results/paper/after/engine_ties.tsv"
"""The ties of the engine's two rows of ties, unit by unit (`engine_ties`), as `write_ties` stores them."""
DEVELOPED = ("homo_sapiens", "mus_musculus")
"""The development organisms whose answers by kind of evidence the note reads (rows 5.1, 5.2)."""
HELD_OUT = ("rattus_norvegicus", "callithrix_jacchus", "pan_troglodytes", "gorilla_gorilla", "oryctolagus_cuniculus",
            "microcebus_murinus", "danio_rerio")
"""The organisms on which nothing was developed, zebrafish last (rows 5.3, 5.4)."""
USER = ("callithrix_jacchus", "gorilla_gorilla")
"""The organisms of row 5.9: what a user receives per id."""
NAMED = ("one", "dominant")
"""The instrument's classes that name one gene (`sequence.instrument.NAMED`)."""
BAR = 0.90
"""The contests' bar (`contests.bar.BAR`)."""
MIN_UNITS = 30
"""The contests' least judged units of a cell (`contests.bar.MIN_UNITS`)."""


# --- the scored lines ----------------------------------------------------------------------------------------------


def _experiments() -> Path:
    return Path(CFG.get().experiments)


def _seq(org: str, *parts: str) -> str:
    """The path of a file of the organism's sequence products, relative to the data root."""
    return "/".join((SEQ, org) + parts)


def _data(rel: str) -> Path:
    """A path relative to the data root, made absolute."""
    return _experiments().parent / rel


@functools.cache
def decided(org: str) -> dict[tuple[str, str], str]:
    """{(gene id, release): what decided IDTrack's answer} of the stored answers asked with inferred links allowed."""
    out = {}
    with gzip.open(_data(_seq(org, f"answers_{LABEL}.jsonl.gz")), "rt", encoding="utf-8") as fh:
        for line in fh:
            a = json.loads(line)
            if a["bridges_allowed"]:
                out[(a["gene_id"], str(a["release"]))] = a.get("decided_by") or ""
    return out


@functools.cache
def lines(org: str) -> tuple[dict, ...]:
    """The organism's scored lines on the primary assembly (`scores_<label>/answers.tsv`), each with what decided
    IDTrack's answer (`decided_by`) and its counts of genes as integers."""
    by = decided(org)
    out = []
    with open(_data(_seq(org, f"scores_{LABEL}", "answers.tsv")), encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["region"] != "primary":
                continue
            for k in ("idtrack_n", "walk_n", "tier2_n"):
                r[k] = int(r[k] or 0)
            r["decided_by"] = by.get((r["gene_id"], r["release"]), "")
            out.append(r)
    return tuple(out)


def half_of(org: str) -> str:
    """The half the note reads of an organism: the sealed half where development read it, else both."""
    return "sealed" if FO.developed_on(org) else "both"


def held(org: str, rows) -> list[dict]:
    """The rows of the organism's half (`half_of`), without the lineages seen before the freeze."""
    want = half_of(org)
    return next(rr for h, rr, _ in FO.halves(list(rows), "sequence", lambda r: r["lineage"]) if h == want)


def one_gene(r: dict) -> bool:
    """Whether the instrument names exactly one gene of the target for the old gene's sequence."""
    return r["seq_class"] in NAMED and bool(r["seq_named"]) and ";" not in r["seq_named"]


def record_ends(r: dict) -> bool:
    """Whether neither tier of Ensembl's record names a successor."""
    return r["record"] == "none"


def inferred_answers(rows) -> list[dict]:
    """IDTrack's inferred answers where the record ends and the sequence names one gene: the population of the stated
    precision (`sequence.summary.precision`)."""
    return [r for r in rows if record_ends(r) and one_gene(r) and r["idtrack_n"] and r["idtrack_route"] == "inferred"]


def outcome(r: dict) -> str:
    """IDTrack's answer on a line whose sequence names one gene: `exact` (that gene alone), `tie` (several genes, that
    gene among them), `another` (any other answer: another gene, a gene holding part of the sequence, a tie without
    that gene) or `nothing`."""
    if not r["idtrack_n"] or r["idtrack_verdict"] in ("", "no_answer"):
        return "nothing"
    if r["idtrack_verdict"] == "same":
        return "exact" if r["idtrack_n"] == 1 else "tie"
    return "another"


def boot(rows, hit) -> tuple[int, int, float, float, float]:
    """(k, n, share, lower, upper) by the sequence experiment's own bootstrap over lineages."""
    from idtrack_reproducibility.experiments.sequence import score as SC

    k, n, rate, lo, hi = SC.boot(list(rows), lambda r: r["lineage"], hit)
    return k, n, rate, lo, hi


def wilson(k: float, n: int) -> tuple[float, float]:
    """The contests' Wilson interval (`contests.bar.wilson`)."""
    from idtrack_reproducibility.experiments.contests import bar as B

    return B.wilson(k, n)


# --- the rows -----------------------------------------------------------------------------------------------------


def _num(x) -> str:
    if isinstance(x, int):
        return str(x)
    return f"{x:.6f}".rstrip("0").rstrip(".") if x != "" else ""


def _end(x) -> str:
    return "" if x in ("", None) else _num(float(x))


def _row(row: str, name: str, experiment: str, half: str, unit: str, value, k="", n="", low="", high="",
         interval="", definition="", source="") -> Row:
    return Row(PART, row, name, experiment, half, unit, value if isinstance(value, str) else _num(value),
               _num(k) if k != "" else "", _num(n) if n != "" else "", _end(low), _end(high), interval, definition,
               source)


def _share(row, name, experiment, half, rows, hit, definition, source) -> Row:
    k, n, rate, lo, hi = boot(rows, hit)
    return _row(row, name, experiment, half, "share", k / n if n else "", k, n, lo, hi, "bootstrap over lineages",
                definition, source)


def _count(row, name, experiment, half, k, n, definition, source) -> Row:
    return _row(row, name, experiment, half, "count", k, k, n, definition=definition, source=source)


def _answers_source(org: str) -> str:
    return f"{_seq(org, f'scores_{LABEL}', 'answers.tsv')}; {_seq(org, f'answers_{LABEL}.jsonl.gz')}"


def by_evidence(org: str) -> list[Row]:
    """Rows 5.1 and 5.2 for one development organism: IDTrack's inferred answers by what decided them."""
    half, rows = half_of(org), inferred_answers(held(org, lines(org)))
    src = _answers_source(org)
    place = [r for r in rows if r["decided_by"] == "place"]
    shared = [r for r in rows if r["decided_by"] == "shared_identifier"]
    where = ("held-out inferred answers of IDTrack where neither tier of the record names a successor and the "
             "sequence names one gene")
    out = [
        _count("5.1", f"after.sequence.place_answers.{org}", "sequence", half, len(place), len(rows),
               f"{where}: those decided by the identical place, of all such answers", src),
        _count("5.1", f"after.sequence.place_answers_across.{org}", "sequence", half,
               sum(r["change"] == "across" for r in place), len(place),
               "of those decided by the identical place, the answers across a change of assembly", src),
        _share("5.1", f"after.sequence.place_exact.{org}", "sequence", half, place, lambda r: outcome(r) == "exact",
               "of those decided by the identical place, the share that is exactly the gene the sequence names "
               "(agreement: across a change of assembly the sequence does not judge independently of the place)", src),
    ]
    cell = _reliability(org, "place", "chain", "committees")
    if cell is not None:
        k, n = cell
        lo, hi = wilson(k, n)
        out.append(_row("5.1", f"after.reliability.place_committees.{org}", "reliability", "sealed", "share", k / n,
                        k, n, lo, hi, "wilson",
                        "held-out answers decided by the identical place through a change of assembly, judged by the "
                        "committees' records where the committee still pairs the id's symbol with a living gene: the "
                        "share named exactly the committee's gene", RELIABILITY))
    out.append(_share("5.2", f"after.sequence.shared_identifier_exact.{org}", "sequence", half, shared,
                      lambda r: outcome(r) == "exact",
                      f"{where}, decided by an identifier of another database shared by the old and the new gene: the "
                      "share that is exactly the gene the sequence names", src))
    return out


def _reliability(org: str, decided_by: str, relation: str, truth: str) -> tuple[int, int] | None:
    """(units named exactly the truth's gene, judged units) of a cell of the reliability by kind, the sealed half."""
    with open(REPOSITORY / RELIABILITY, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if (r["organism"], r["decided_by"], r["relation"], r["truth"], r["half"]) == (
                    org, decided_by, relation, truth, "sealed") and r["judged"]:
                return int(r["right_exact"]), int(r["judged"])
    return None


def organisms_rows(org: str) -> list[Row]:
    """Rows 5.3 and 5.4 for one organism on which nothing was developed: the ties among its inferred answers, the
    answers that hold the sequence's gene, and the answers decided by a shared identifier."""
    half, rows = half_of(org), inferred_answers(held(org, lines(org)))
    src = _answers_source(org)
    ties = [r for r in rows if r["idtrack_n"] > 1]
    pop = ("IDTrack's inferred answers where the record ends and the sequence names one gene (the denominator of "
           f"organisms.{org}.primary_share)")
    return [
        _share("5.3", f"after.sequence.ties.{org}", "sequence", half, rows, lambda r: r["idtrack_n"] > 1,
               f"{pop}: the share that is a tie of several genes", src),
        _count("5.3", f"after.sequence.ties_hold_gene.{org}", "sequence", half,
               sum(outcome(r) == "tie" for r in ties), len(ties),
               "of those ties, the ties that hold the gene the sequence names", src),
        _share("5.3", f"after.sequence.holds_gene.{org}", "sequence", half, rows,
               lambda r: outcome(r) in ("exact", "tie"),
               f"{pop}: the share that holds the gene the sequence names, alone or in a tie", src),
        _share("5.4", f"after.sequence.shared_identifier_exact.{org}", "sequence", half,
               [r for r in rows if r["decided_by"] == "shared_identifier"], lambda r: outcome(r) == "exact",
               f"{pop}, decided by an identifier of another database shared by the old and the new gene: the share "
               "that is exactly the gene the sequence names", src),
    ]


def user_rows(org: str) -> list[Row]:
    """Row 5.9 for one organism: per retired id where the record ends and the sequence names one gene (the
    denominator of `organisms.<organism>.reach`), what IDTrack's answer is, by any route."""
    half = half_of(org)
    rows = [r for r in held(org, lines(org)) if record_ends(r) and r["seq_class"] in NAMED]
    src = _answers_source(org)
    words = {"exact": "exactly that gene (the stated reach)", "tie": "a tie of several genes that holds it",
             "another": "another answer (another gene, a gene holding part of the sequence, or a tie without it)",
             "nothing": "nothing"}
    return [_share("5.9", f"after.sequence.user_{what}.{org}", "sequence", half, rows,
                   lambda r, what=what: outcome(r) == what,
                   f"retired ids where neither tier of the record names a successor and the sequence names one gene: "
                   f"the share IDTrack answers with {words[what]}", src)
            for what in ("exact", "tie", "another", "nothing")]


# --- row 5.5: the controls --------------------------------------------------------------------------------------


def lowest_control(rows: list[dict], column: str = "sens_same") -> dict | None:
    """The control pair of releases with the lowest value of `column` (`item4_controls.tsv`'s rows of one organism),
    a pair without a value left out."""
    have = [r for r in rows if r.get(column) not in ("", None)]
    return min(have, key=lambda r: float(r[column])) if have else None


def misses_by_group(rows: list[dict]) -> list[tuple[str, int, int]]:
    """[(group, controls missed, controls judged)] of one control pair's rows of kind `all` (`scores_<label>/
    controls.tsv`), most missed first: a judged control is missed where the instrument does not name its own gene."""
    out = [(r["group"], int(r["judged"]) - int(r["pos_same"]), int(r["judged"])) for r in rows
           if r["kind"] == "all" and r["group"] != "all" and int(r["judged"] or 0)]
    return sorted(out, key=lambda x: (-x[1], x[0]))


def _read(path: Path) -> list[dict]:
    with (gzip.open(path, "rt", encoding="utf-8", newline="") if path.suffix == ".gz" else
          open(path, encoding="utf-8", newline="")) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def controls_rows() -> list[Row]:
    """Row 5.5: for each organism on which nothing was developed whose lowest sensitivity of the controls is under
    the gate, the pair of releases of that control, its value and the group of genes missed most; for a pair where no
    judged control names its own gene, the gene models of the later release whose sequence the genome file the
    instrument aligns to for that assembly lacks (`foreign_models`)."""
    from idtrack_reproducibility.experiments.sequence import summary as SU

    bar = SU.GATES["gate1"]["sens_same"]
    table = _read(REPOSITORY / SUMMARY / "item4_controls.tsv")
    out = []
    for org in HELD_OUT:
        low = lowest_control([r for r in table if r["organism"] == org])
        if low is None or float(low["sens_same"]) >= bar:
            continue
        pair = f"{low['release']} to {low['target']}"
        src = f"{SUMMARY}/item4_controls.tsv"
        out.append(_row("5.5", f"after.sequence.control_lowest_pair.{org}", "sequence", "both", "text", pair,
                        definition="the pair of releases of the instrument's control with the lowest sensitivity on "
                                   "the control's own gene", source=src))
        out.append(_row("5.5", f"after.sequence.control_lowest_sensitivity.{org}", "sequence", "both", "share",
                        float(low["sens_same"]), definition="that control's sensitivity on its own gene (gate 1: at "
                                                            f"least {bar})", source=src))
        own = _seq(org, f"scores_{LABEL}", "controls.tsv")
        groups = misses_by_group([r for r in _read(_data(own)) if (r["release"], r["target"]) ==
                                  (low["release"], low["target"])])
        missed = sum(m for _, m, _ in groups)
        if groups and missed:
            g, m, j = groups[0]
            out.append(_row("5.5", f"after.sequence.control_missed_group.{org}", "sequence", "both", "text", g,
                            k=m, n=missed, definition="at that control, the group of genes with the most controls whose "
                                                      "own gene the instrument does not name (k of all such controls)",
                            source=own))
        if float(low["sens_same"]) == 0.0:
            out.extend(_foreign_rows(org, int(low["release"]), int(low["target"]), own))
    return out


def _foreign_rows(org: str, release: int, target: int, own: str) -> list[Row]:
    rows = [r for r in _read(_data(own)) if (int(r["release"]), int(r["target"])) == (release, target)
            and r["kind"] == "all" and r["group"] == "all"]
    out = []
    if rows:
        r = rows[0]
        out.append(_count("5.5", f"after.sequence.control_no_gene.{org}", "sequence", "both", int(r["pos_no_gene"]),
                          int(r["judged"]), f"at the control {release} to {target}, the judged controls the instrument "
                                            "places where the later release has no gene", own))
    k, n, genome, genes = foreign_models(org, target)
    out.append(_count("5.5", f"after.sequence.models_off_genome.{org}", "sequence", "both", k, n,
                      f"the gene models of release {target} whose sequence name is no sequence of the genome file the "
                      "instrument aligns to for that release's assembly", f"{genes}; {genome}"))
    return out


def foreign_models(org: str, release: int) -> tuple[int, int, str, str]:
    """(gene models of the release whose sequence name the genome file of its assembly lacks, gene models, the genome
    file and the gene table, relative to the data root): the genome is the one the instrument aligns to for the
    release's assembly (`sequence.pipeline.genome_of`)."""
    from idtrack_reproducibility.experiments.sequence import pipeline as P
    from idtrack_reproducibility.harness import harness_lib as H

    genome = Path(P.genome_of(org, P.assembly_of(org, release)))
    names = fasta_names(genome)
    genes = H.gtf_genes(org, release) or {}
    k = sum(1 for g in genes.values() if g["seqname"] not in names)
    root = _experiments().parent
    table = Path(H.truth_dir(org)) / "gtf" / f"genes_{release}.tsv.gz"
    return k, len(genes), _relative(genome, root), _relative(table, root)


def _relative(p: Path, root: Path) -> str:
    try:
        return str(p.resolve().relative_to(root.resolve()))
    except ValueError:
        return str(p)


def fasta_names(path: Path) -> set[str]:
    """The names of the sequences of a (gzipped) FASTA file: the first word of each header."""
    out = set()
    with (gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else open(path, encoding="utf-8")) as fh:
        for line in fh:
            if line.startswith(">"):
                out.add(line[1:].split()[0])
    return out


# --- row 5.6: the contest of the holder of the transcripts --------------------------------------------------------


ANSWERED = ("identical", "half", "overlap", "not_comparable")
"""The classes of the holder's place where IDTrack answers by the holder (the class `apart` it does not)."""


def bar_verdict(k: float, n: int, bar: float = BAR) -> str:
    """`holds` where Wilson's lower end is at least the bar, `fails` where the upper end is below it, else `short`."""
    lo, hi = wilson(k, n)
    return "holds" if lo >= bar else ("fails" if hi < bar else "short")


def holder_rows() -> list[Row]:
    """Row 5.6: the contest "content where the record is silent", judged by the committees, the sealed half: per
    organism, relation and class of the holder's place, the share right with Wilson's interval and the verdict at the
    bar for every cell of at least `MIN_UNITS` judged units; pooled over the classes IDTrack answers, per relation;
    the count of cells per verdict."""
    out, verdicts = [], collections.Counter()
    for relation, word in (("same", "within"), ("chain", "across")):
        rel = f"{CONTESTS}/content_where_record_silent_{relation}_sealed.tsv"
        rows = [r for r in _read(REPOSITORY / rel) if r["truth"] == "committees" and r["half"] == "sealed"]
        for org in DEVELOPED:
            mine = [r for r in rows if r["organism"] == org and r["cls"] in ANSWERED and int(r["judged"] or 0)]
            for r in mine:
                k, n = float(r["right"]), int(r["judged"])
                lo, hi = wilson(k, n)
                name = f"after.contests.holder.{org}.{word}.{r['cls']}"
                what = (f"held-out units of the contest of the holder of the transcripts where the record is silent, "
                        f"{word} one assembly, the holder at the class of place '{r['cls']}', judged by the committees: "
                        "the share right")
                out.append(_row("5.6", name, "contests", "sealed", "share", k / n, k, n, lo, hi, "wilson", what, rel))
                if n >= MIN_UNITS:
                    v = bar_verdict(k, n)
                    verdicts[v] += 1
                    out.append(_row("5.6", name + ".verdict", "contests", "sealed", "text", v,
                                    definition=f"the verdict at the bar of {BAR}: holds where Wilson's lower end is at "
                                               "least the bar, fails where the upper end is below it, else short",
                                    source=rel))
            if mine:
                k, n = sum(float(r["right"]) for r in mine), sum(int(r["judged"]) for r in mine)
                lo, hi = wilson(k, n)
                out.append(_row("5.6", f"after.contests.holder.{org}.{word}", "contests", "sealed", "share", k / n, k,
                                n, lo, hi, "wilson",
                                f"the same, {word} one assembly, pooled over the classes of place where IDTrack "
                                "answers by the holder", rel))
    src = f"{CONTESTS}/content_where_record_silent_same_sealed.tsv; {CONTESTS}/content_where_record_silent_chain_sealed.tsv"
    cells = sum(verdicts.values())
    out.extend(situations_rows())
    for v in ("holds", "short", "fails"):
        out.append(_count("5.6", f"after.contests.holder_cells_{v}", "contests", "sealed", verdicts[v], cells,
                          f"of the cells of human and mouse with at least {MIN_UNITS} judged units, those whose "
                          f"verdict at the bar is '{v}'", src))
    return out


SITUATIONS = (("content_where_record_silent", "content", "the holder of the transcripts where the record is silent"),
              ("identical_place", "ends", "the identical place where the record ends"))
"""The two situations IDTrack itself answers beyond the gene record, by their contests (row 5.6, second population)."""
SITUATION_TRUTHS = ("committees", "molecules")
"""The truths that judge them for accuracy."""
NOT_ANSWERED = ("apart",)
"""Declared classes where IDTrack does not answer by the situation's evidence (the holder lies apart from the old
place)."""


def situation_cells(rows: list[dict], least: int = MIN_UNITS) -> list[dict]:
    """The cells of a contest's sealed table (`rows`) that row 5.6's second population counts: the sealed half,
    human or mouse, a truth of `SITUATION_TRUTHS`, a class IDTrack answers, at least `least` judged units."""
    return [r for r in rows if r["half"] == "sealed" and r["organism"] in DEVELOPED and r["truth"] in SITUATION_TRUTHS
            and r["cls"] not in NOT_ANSWERED and int(r["judged_units"] or 0) >= least and int(r["judged"] or 0)]


def situations_rows() -> list[Row]:
    """Row 5.6, second population: on the sealed half, every declared class of the two situations IDTrack itself
    answers (content: the holder of the transcripts where the record is silent; ends: the identical place where the
    record ends), the class `apart` aside, under every truth that judges them for accuracy (the committees, the
    molecules), human and mouse, in every relation of the assemblies; each cell of at least `MIN_UNITS` judged units
    with its share right, Wilson's interval and its verdict at the bar; the count of cells per verdict."""
    out, verdicts, srcs = [], collections.Counter(), []
    for contest, short, words in SITUATIONS:
        for relation in ("same", "chain"):
            rel = f"{CONTESTS}/{contest}_{relation}_sealed.tsv"
            srcs.append(rel)
            for r in situation_cells(_read(REPOSITORY / rel)):
                k, n = float(r["right"]), int(r["judged"])
                lo, hi = wilson(k, n)
                v = bar_verdict(k, n)
                verdicts[v] += 1
                out.append(_row("5.6", f"after.contests.situations.{short}.{relation}.{r['cls']}.{r['organism']}."
                                f"{r['truth']}", "contests", "sealed", "text", v, k, n, lo, hi, "wilson",
                                f"the situation '{words}' ({contest}), "
                                f"{'within one assembly' if relation == 'same' else 'through a change of assembly'}, "
                                f"class '{r['cls']}', {r['organism']}, judged by the {r['truth']} "
                                f"({r['judged_units']} judged units): the verdict at the bar of {BAR} (holds where "
                                "Wilson's lower end is at least the bar, fails where the upper end is below it, else "
                                "short), with the answers right (k) of those judged (n)", rel))
    cells = sum(verdicts.values())
    for v in ("holds", "short", "fails"):
        out.append(_count("5.6", f"after.contests.situations_cells_{v}", "contests", "sealed", verdicts[v], cells,
                          "of the cells of the sealed half of the two situations IDTrack itself answers (content: the "
                          "holder of the transcripts where the record is silent; ends: the identical place where the "
                          "record ends), every declared class but 'apart', judged by the committees or the molecules, "
                          f"human and mouse, both relations, with at least {MIN_UNITS} judged units: those whose "
                          f"verdict at the bar of {BAR} is '{v}'", "; ".join(srcs)))
    return out


# --- row 5.7: the engine's two rows of ties -----------------------------------------------------------------------


TIE_CELLS = (("kept_id_moved", "molecules"), ("right_copy", "sequence"))
"""The engine's two rows of ties (`engine.kept_id_moved`, `engine.right_copy`): human answers decided by a tie within
one assembly, by the truth that judges each."""


def engine_ties(org: str = "homo_sapiens") -> list[dict]:
    """The judged units of the engine's two rows of ties, one row each: the reliability of answers' own cell
    (`reliability.tables.judge`, keys `decided_by` and `relation`) read again unit by unit, with whether the answer
    is a tie holding the truth's gene and its number of genes. Each cell is checked against the stored table."""
    from idtrack_reproducibility.experiments.contests import bar as B
    from idtrack_reproducibility.experiments.contests import contest as CT
    from idtrack_reproducibility.experiments.contests import truths as TR
    from idtrack_reproducibility.experiments.reliability import steps as RS
    from idtrack_reproducibility.experiments.reliability import tables as RT

    E = _experiments()
    answers = [r for r in RT.read_answers(E / "reliability" / LABEL / "answers" / f"{org}.tsv.gz")
               if r["decided_by"] == "tie" and r["relation"] == "same"]
    reference = CT.read_reference(E / "contests" / LABEL / "reference" / f"{org}.tsv.gz")
    (target,) = {u["target"] for u in reference if u["set"] == "retired"}
    lineage = TR.lineages(str(E / "sequence" / "products" / "full" / org / "queries.tsv.gz"))
    out = []
    for key, truth in TIE_CELLS:
        if truth == "sequence":
            t = TR.sequence(str(E / "sequence" / "products" / "full" / org / "sequence.tsv.gz"), target,
                            TR.Regions(org))
        else:
            t = TR.molecules(RS.MOLECULES.format(experiments=E), target,
                             TR.belongs_to({u["gene_id"] for u in reference}))
        rs = [r for r in answers if r["set"] == RT._SETS[truth]]
        if truth == "molecules":  # one unit per gene, its earliest release read with a truth row (as `judge`)
            best = {}
            for r in rs:
                k = (r["gene_id"], int(r["read"]), int(r["target"]))
                rank = (not (k in t.rows or k in t.sealed), int(r["read"]))
                if r["gene_id"] not in best or rank < best[r["gene_id"]][0]:
                    best[r["gene_id"]] = (rank, r)
            rs = [r for _, r in best.values()]
        parts, _ = CT.halves(rs, t, lineage, key=lambda r: (r["gene_id"], int(r["read"]), int(r["target"])))
        part = next(p for h, p, _, _ in parts if h == "sealed")
        right = 0.0
        for r in part:
            x = t.get((r["gene_id"], int(r["read"]), int(r["target"])))
            if x is None or x.kind != "one":
                continue
            genes = [g for g in r["genes"].split(";") if g]
            right += B.score(genes, x.gene)[0]
            out.append(dict(row=key, truth=truth, gene_id=r["gene_id"], read=r["read"], unit=x.unit, genes=len(genes),
                            holds=int(x.gene in genes), exact=int(set(genes) == {x.gene})))
        judged = sum(1 for o in out if o["row"] == key)
        stored = _reliability_right(org, "tie", "same", truth)
        if stored != (round(right, 2), judged):
            raise SystemExit(f"{key}: {round(right, 2)} right of {judged} judged, the stored table {stored}")
    return out


def _reliability_right(org, decided_by, relation, truth):
    with open(REPOSITORY / RELIABILITY, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if (r["organism"], r["decided_by"], r["relation"], r["truth"], r["half"]) == (
                    org, decided_by, relation, truth, "sealed"):
                return float(r["right"]), int(r["judged"])
    return None


def write_ties(path: Path | None = None) -> Path:
    """Store `engine_ties` at `TIES` (or `path`)."""
    path = path or REPOSITORY / TIES
    rows = engine_ties()
    os.makedirs(path.parent, exist_ok=True)
    cols = ["row", "truth", "gene_id", "read", "unit", "genes", "holds", "exact"]
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in sorted(rows, key=lambda r: (r["row"], r["gene_id"], int(r["read"]))):
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    return path


def ties_rows() -> list[Row]:
    """Row 5.7, from the stored table of the engine's ties (`TIES`)."""
    p = REPOSITORY / TIES
    if not p.is_file():
        return []
    rows = _read(p)
    out = []
    for key, truth in TIE_CELLS:
        mine = [r for r in rows if r["row"] == key]
        ties = [r for r in mine if int(r["genes"]) > 1]
        what = f"the judged held-out units of engine.{key} (human answers decided by a tie within one assembly, judged by {truth})"
        out.append(_count("5.7", f"after.reliability.{key}.ties_hold_gene", "reliability", "sealed",
                          sum(int(r["holds"]) for r in ties), len(mine),
                          f"{what}: the answers that are a tie holding the truth's gene", TIES))
        if ties:
            out.append(_row("5.7", f"after.reliability.{key}.tie_genes", "reliability", "sealed", "count",
                            sum(int(r["genes"]) for r in ties) / len(ties), n=len(ties),
                            definition=f"{what}: the mean number of genes of a tie", source=TIES))
    return out


# --- row 5.8: the record of transcripts walked plainly ------------------------------------------------------------


def tier2_lines(org: str = "homo_sapiens") -> list[dict]:
    """The lines of row 5.8: the retired ids across a change of assembly that the gene tier leaves without a successor
    and for which a walk of the second tier names one that the sequence judges (an equal copy left out): the
    population of `sequence.tier2_right_range_share`, every line, both halves, the lineages seen kept."""
    from idtrack_reproducibility.experiments.sequence import score as SC

    return [r for r in lines(org) if r["change"] == "across" and r["record"] == "transcript_or_translation"
            and r["tier2_verdict"] in SC.JUDGED and r["tier2_verdict"] != "copy"]


def is_holder(r: dict) -> bool:
    """Whether IDTrack answers a scored line by the holder of the transcripts (recorded, decided by content)."""
    return bool(r["idtrack_n"]) and r["idtrack_route"] == "recorded" and r["decided_by"] == "content"


def tier2_rows(org: str = "homo_sapiens") -> list[Row]:
    """Row 5.8: on the lines of `tier2_lines`, the instrument reading the walk's answer, the share whose successor is
    the gene of the old sequence; beside it, how many of those ids IDTrack answers, how many by the holder of the
    transcripts, and of these on the sealed half, how many are exactly the gene the sequence names; then the same
    lines split class by class (`_tier2_like_for_like`), judged by the rule of the reliability of answers
    (`_tier2_rule`), and set beside the reliability of answers' own cell (`_tier2_reconcile`)."""
    rows = tier2_lines(org)
    src = _seq(org, f"scores_{LABEL}", "answers.tsv")
    pop = ("retired human ids across a change of assembly that the gene tier leaves without a successor and for "
           "which a walk of the second tier names one that the sequence judges")
    k, n, rate, lo, hi = boot(rows, lambda r: r["tier2_verdict"] == "same")
    holder = [r for r in rows if is_holder(r)]
    sealed_holder = held(org, holder)
    one = [r for r in sealed_holder if one_gene(r)]
    return [
        _row("5.8", "after.sequence.tier2_walk_right.homo_sapiens", "sequence", "both", "share", k / n, k, n, lo, hi,
             "bootstrap over lineages", f"{pop}: the share whose successors include the gene the sequence names "
             f"(its verdict `same`). {TIERS_RULE}", src),
        _count("5.8", "after.sequence.tier2_walk_no_gene.homo_sapiens", "sequence", "both",
               sum(1 for r in rows if r["seq_class"] == "none"), n,
               f"{pop}: the ids whose old sequence lies in no gene of the target (the instrument's class 'none')", src),
        _count("5.8", "after.sequence.tier2_walk_idtrack_answers.homo_sapiens", "sequence", "both",
               sum(1 for r in rows if r["idtrack_n"]), n, f"{pop}: the ids IDTrack answers (any route)",
               _answers_source(org)),
        _count("5.8", "after.sequence.tier2_walk_idtrack_holder.homo_sapiens", "sequence", "both", len(holder), n,
               f"{pop}: the ids IDTrack answers by the holder of the transcripts (recorded, decided by content)",
               _answers_source(org)),
        _count("5.8", "after.sequence.tier2_walk_idtrack_equal.homo_sapiens", "sequence", "both",
               sum(1 for r in rows if r["idtrack_n"] and r["idtrack_best"] == r["tier2"]), n,
               f"{pop}: the ids IDTrack answers with exactly the walk's successors", _answers_source(org)),
        _share("5.8", "after.sequence.tier2_holder_exact.homo_sapiens", "sequence", "sealed", one,
               lambda r: outcome(r) == "exact",
               f"{pop}, held out, answered by IDTrack by the holder of the transcripts, the sequence naming one gene: "
               "the share that is exactly that gene", _answers_source(org)),
    ] + _tier2_like_for_like(org, rows, pop) + _tier2_rule(org, pop) + _tier2_reconcile(org)


CALL = ("IDTrack's stored answer of the run that the scored line reads: the default call, inferred links allowed "
        "(`answers_<label>.jsonl.gz`, `bridges_allowed` true; the call with recorded links alone is stored beside it "
        "in the same table, columns `history_*`, and not read here), judged by the same sequence instrument (`idtrack_verdict`)")
TIERS_RULE = ("The sequence experiment's rule of the second tier (`summary.tiers`, table `item4_b_tiers.tsv`, whose "
              "column `second_tier_exact` the stated key `sequence.tier2_right_range_share` reads) judges every line "
              "of these classes (same, part, touch, elsewhere, no_gene; an equal copy is not judged) and counts only "
              "`same` right; its column `second_tier_right` counts `same` and `part` right")
RELIABILITY_RULE = ("The rule of the reliability of answers (`reliability.tables.judge`, truth `sequence`) judges a "
                    "line only where the sequence names one gene (the instrument's classes one and dominant, on the "
                    "primary assembly); an answer there scores 1/k where that gene is among its k genes "
                    "(`contests.bar.score`), and is exact where it is that gene alone; every other line is left out "
                    "as `no_truth_one_gene`")
CLASSES = {
    "exact": ("exactly the gene the sequence names", "right and exact", "right"),
    "tie": ("a tie of several genes that holds it", "right by 1/k, not exact", "right"),
    "right": ("successors that include the gene the sequence names (verdict `same`, one gene or several)",
              "right by 1/k (exact where the walk names one gene)", "right"),
    "copy": ("a gene the instrument finds as one of equal copies, unable to choose (verdict `copy`)",
             "not judged (the sequence names copies or several genes)", "not judged"),
    "part": ("a gene that holds part of the old sequence and is not the gene it names (verdict `part`)",
             "judged wrong where the sequence names one gene, else not judged",
             "judged, not right (right in its column `second_tier_right`)"),
    "touch": ("a gene that holds some bases of the old sequence, below the share of `part` (verdict `touch`)",
              "judged wrong where the sequence names one gene, else not judged", "judged wrong"),
    "elsewhere": ("a gene that holds none of the old sequence, which lies in other genes (verdict `elsewhere`)",
                  "judged wrong where the sequence names one gene, else not judged", "judged wrong"),
    "no_gene": ("any answer on a line whose old sequence lies in no gene (the instrument's class `none`)",
                "not judged (no gene named)", "judged wrong"),
}
"""For each class of a split of row 5.8: (what it is, how the reliability of answers' rule counts it, how the
sequence experiment's rule of the second tier counts it)."""


def idtrack_split(r: dict) -> str:
    """IDTrack's answer on a line of row 5.8, by the sequence instrument: `no_gene` (the old sequence lies in no gene;
    whatever IDTrack answers), `exact` (the sequence's gene alone), `tie` (several genes holding it), else the
    instrument's verdict on the answer (`copy`, `part`, `touch`, `elsewhere`)."""
    if r["seq_class"] == "none":
        return "no_gene"
    if r["idtrack_verdict"] == "same":
        return "exact" if r["idtrack_n"] == 1 else "tie"
    return r["idtrack_verdict"]


def walk_split(r: dict) -> str:
    """The second tier's walk on a line of row 5.8, by the sequence instrument: `no_gene` (the old sequence lies in no
    gene), `right` (its successors hold the sequence's gene, verdict `same`), else its verdict (`part`, `touch`,
    `elsewhere`)."""
    if r["seq_class"] == "none":
        return "no_gene"
    return "right" if r["tier2_verdict"] == "same" else r["tier2_verdict"]


def _class_words(what: str) -> str:
    desc, reliability, tiers = CLASSES[what]
    return f"{desc}; the rule of the reliability of answers: {reliability}; the rule of the second tier: {tiers}"


def _judged_wrong(name: str, mine: list[dict], split, what: str, desc: str, src: str) -> list[Row]:
    """For a class that the reliability of answers' rule judges only where the sequence names one gene (`part`,
    `touch`, `elsewhere`): how many lines of the class it judges (wrong), the rest left out as `no_truth_one_gene`."""
    if what not in ("part", "touch", "elsewhere"):
        return []
    cls = [r for r in mine if split(r) == what]
    stem, org = name.rsplit(".", 1)
    return [_count("5.8", f"{stem}_judged_wrong.{org}", "sequence", "both", sum(1 for r in cls if r["seq_class"] in NAMED),
                   len(cls), f"{desc}: of the lines of the class `{what}`, those where the sequence names one gene "
                   "(the instrument's classes one and dominant), which the rule of the reliability of answers judges "
                   "wrong; it leaves the others out as `no_truth_one_gene`", src)]


def _tier2_like_for_like(org: str, rows: list[dict], pop: str) -> list[Row]:
    """Row 5.8, like for like: the walk where a gene exists, and the walk on every line split by the instrument's
    classes; IDTrack's answers on the same lines, split by the same instrument, for all it answers, those decided by
    the holder of the transcripts and those equal to the walk's successors, with the walk's own split on each of those
    groups; the walk on the lines IDTrack leaves unanswered."""
    src = _answers_source(org)
    gene = [r for r in rows if r["seq_class"] != "none"]
    k, n, rate, lo, hi = boot(gene, lambda r: walk_split(r) == "right")
    out = [_row("5.8", f"after.sequence.tier2_walk_right_where_gene.{org}", "sequence", "both", "share", k / n, k, n,
                lo, hi, "bootstrap over lineages",
                f"{pop}, the old sequence lying in a gene of the target: the share whose successors include the gene "
                "the sequence names", src)]
    walk = ("part", "touch", "elsewhere")
    for what in walk:
        out.append(_count("5.8", f"after.sequence.tier2_walk_{what}.{org}", "sequence", "both",
                          sum(1 for r in rows if walk_split(r) == what), len(rows),
                          f"{pop}: the lines where the walk names {_class_words(what)}", src))
        out += _judged_wrong(f"after.sequence.tier2_walk_{what}.{org}", rows, walk_split, what, pop, src)
    answered = [r for r in rows if r["idtrack_n"]]
    groups = (("answered", "answered by IDTrack (any route)", answered),
              ("holder", "answered by IDTrack by the holder of the transcripts (recorded, decided by content)",
               [r for r in answered if is_holder(r)]),
              ("equal", "answered by IDTrack with exactly the walk's successors",
               [r for r in answered if r["idtrack_best"] == r["tier2"]]))
    for tag, desc, mine in groups:
        for what in ("exact", "tie", "copy", "part", "touch", "elsewhere", "no_gene"):
            c = sum(1 for r in mine if idtrack_split(r) == what)
            out.append(_count("5.8", f"after.sequence.tier2_idtrack_{tag}_{what}.{org}", "sequence", "both", c,
                              len(mine), f"{pop}, {desc}: IDTrack's answers that are {_class_words(what)}. {CALL}",
                              src))
            out += _judged_wrong(f"after.sequence.tier2_idtrack_{tag}_{what}.{org}", mine, idtrack_split, what,
                                 f"{pop}, {desc}, IDTrack's answers", src)
        for what in ("right",) + walk + ("no_gene",):
            c = sum(1 for r in mine if walk_split(r) == what)
            out.append(_count("5.8", f"after.sequence.tier2_walk_on_{tag}_{what}.{org}", "sequence", "both", c,
                              len(mine), f"{pop}, {desc}: the lines where the walk names {_class_words(what)}", src))
            out += _judged_wrong(f"after.sequence.tier2_walk_on_{tag}_{what}.{org}", mine, walk_split, what,
                                 f"{pop}, {desc}, the walk", src)
    silent = [r for r in rows if not r["idtrack_n"]]
    for what in ("right",) + walk + ("no_gene",):
        c = sum(1 for r in silent if walk_split(r) == what)
        out.append(_count("5.8", f"after.sequence.tier2_idtrack_silent_walk_{what}.{org}", "sequence", "both", c,
                          len(silent), f"{pop}, IDTrack giving no answer: the lines where the walk names "
                          f"{_class_words(what)}. {CALL}", src))
        out += _judged_wrong(f"after.sequence.tier2_idtrack_silent_walk_{what}.{org}", silent, walk_split, what,
                             f"{pop}, IDTrack giving no answer, the walk", src)
    return out


# --- row 5.8 beside the reliability of answers ----------------------------------------------------------------------


TIER2_RELIABILITY = "results/paper/after/tier2_reliability.tsv"
"""The lines of row 5.8 and the units of the reliability of answers' cell of human answers decided by content through
a chain, judged by sequence, one row each (`tier2_reliability`), as `write_tier2_reliability` stores them."""
TIER2_COLUMNS = ("gene_id", "read", "target", "half", "in_cell", "in_lines", "holder", "decided_by", "relation",
                 "genes", "walk", "truth_kind", "truth_class", "truth_gene", "region", "record", "tier2_verdict",
                 "seq_class", "idtrack_verdict")
RELIABILITY_OPEN = "results/experiments/reliability/0.2.0/tables/reliability_by_kind.tsv"
"""The published open half of the reliability of answers by kind (`RELIABILITY` holds the sealed half and both)."""
CELL = ("content", "chain", "sequence")
"""The reliability of answers' cell set beside row 5.8: decided by content, through a chain, judged by sequence."""


def rule_score(genes: list[str], gene: str) -> tuple[float, int]:
    """(right, exact) of an answer of `genes` against the truth's one gene by the reliability of answers' rule: right
    is 1/k where the gene is among the k genes (`contests.bar.score`), exact 1 where it is that gene alone."""
    from idtrack_reproducibility.experiments.contests import bar as B

    genes = [g for g in genes if g]
    return B.score(genes, gene)[0], int(set(genes) == {gene})


def cell_counts(units: list[dict]) -> dict:
    """The reliability of answers' counts of a cell from rows of `TIER2_COLUMNS`: units, those with no truth of one
    gene, judged, right (by `rule_score`, rounded as the table rounds it) and right exactly."""
    judged = [u for u in units if u["truth_kind"] == "one"]
    scores = [rule_score(u["genes"].split(";"), u["truth_gene"]) for u in judged]
    return dict(units=len(units), no_truth_one_gene=len(units) - len(judged), judged=len(judged),
                right=round(sum(s[0] for s in scores), 2), right_exact=sum(s[1] for s in scores))


def _stored_cell(org: str, half: str) -> dict | None:
    path = REPOSITORY / (RELIABILITY_OPEN if half == "open" else RELIABILITY)
    for r in _read(path):
        if (r["organism"], r["decided_by"], r["relation"], r["truth"], r["half"]) == (org,) + CELL + (half,):
            return dict(units=int(r["units"]), no_truth_one_gene=int(r["no_truth_one_gene"]),
                        judged=int(r["judged"]), right=float(r["right"]), right_exact=int(r["right_exact"]))
    return None


def _scored_every_region(org: str) -> dict:
    with open(_data(_seq(org, f"scores_{LABEL}", "answers.tsv")), encoding="utf-8", newline="") as fh:
        return {(r["gene_id"], r["release"]): r for r in csv.DictReader(fh, delimiter="\t")}


def tier2_reliability(org: str = "homo_sapiens") -> list[dict]:
    """The lines of row 5.8 and the units of the reliability of answers' cell (`CELL`), one row each: IDTrack's answer
    as the reliability of answers stored it, the walk's successors, the sequence's truth as that experiment reads it
    (`contests.truths.sequence`, the primary assembly), the half of the truth's own unit (`contest.halves`) and what
    the scored line says of it. The cell is read again from these rows, half by half, and checked against the stored
    tables; IDTrack's genes on every line of row 5.8 are checked equal to the scored line's."""
    from idtrack_reproducibility.experiments.contests import contest as CT
    from idtrack_reproducibility.experiments.contests import truths as TR
    from idtrack_reproducibility.experiments.reliability import tables as RT

    E = _experiments()
    answers = [r for r in RT.read_answers(E / "reliability" / LABEL / "answers" / f"{org}.tsv.gz")
               if r["set"] == RT._SETS["sequence"]]
    by = {(r["gene_id"], r["read"]): r for r in answers}
    mine = {(r["gene_id"], r["release"]): r for r in tier2_lines(org)}
    every = _scored_every_region(org)
    for k, r in mine.items():
        a = by.get(k)
        if a is None or sorted(g for g in a["genes"].split(";") if g) != sorted(
                g for g in r["idtrack_best"].split(";") if g):
            raise SystemExit(f"{k}: the reliability of answers' answer differs from the scored line's")
    (target,) = {int(r["target"]) for r in answers}
    t = TR.sequence(str(E / "sequence" / "products" / "full" / org / "sequence.tsv.gz"), target, TR.Regions(org))
    lineage = TR.lineages(str(E / "sequence" / "products" / "full" / org / "queries.tsv.gz"))

    def key(r):
        return r["gene_id"], int(r["read"]), int(r["target"])

    def in_cell(r):
        return (r["decided_by"], r["relation"]) == CELL[:2]

    members = [r for r in answers if in_cell(r)] + [by[k] for k in mine if not in_cell(by[k])]
    parts, _ = CT.halves(members, t, lineage, key=key)
    half_of = {key(r): h for h, part, _, _ in parts if h in ("open", "sealed") for r in part}
    out = []
    for r in members:
        k2 = (r["gene_id"], r["read"])
        line, s, x = mine.get(k2), every.get(k2), t.get(key(r))
        out.append(dict(gene_id=r["gene_id"], read=r["read"], target=r["target"], half=half_of.get(key(r), ""),
                        in_cell=int(in_cell(r)), in_lines=int(line is not None),
                        holder=int(line is not None and is_holder(line)), decided_by=r["decided_by"],
                        relation=r["relation"], genes=r["genes"], walk=line["tier2"] if line else "",
                        truth_kind=x.kind if x else "", truth_class=x.detail if x else "",
                        truth_gene=x.gene if x else "", region=s["region"] if s else "",
                        record=s["record"] if s else "", tier2_verdict=s["tier2_verdict"] if s else "",
                        seq_class=s["seq_class"] if s else "", idtrack_verdict=s["idtrack_verdict"] if s else ""))
    for u in out:
        if not u["in_lines"]:
            continue
        line = mine[(u["gene_id"], u["read"])]
        if (u["truth_kind"] == "one") != (line["seq_class"] in NAMED) or (
                u["truth_kind"] == "one" and u["truth_gene"] != line["seq_named"]):
            raise SystemExit(f"{u['gene_id']}: the truth differs from the scored line's class")
        if u["truth_kind"] == "one" and (
                (u["truth_gene"] in line["tier2"].split(";")) != (line["tier2_verdict"] == "same")
                or (u["truth_gene"] in u["genes"].split(";")) != (line["idtrack_verdict"] == "same")):
            raise SystemExit(f"{u['gene_id']}: the truth's gene and the instrument's verdict disagree")
    cell = [u for u in out if u["in_cell"]]
    checked = []
    for half in ("open", "sealed", "both"):
        got = cell_counts([u for u in cell if u["half"] == half or (half == "both" and u["half"])])
        stored = _stored_cell(org, half)
        if stored != got:
            raise SystemExit(f"{half}: {got}, the stored table {stored}")
        checked.append(half)
    print("cell checked against the stored tables:", ", ".join(checked))
    return out


def write_tier2_reliability(path: Path | None = None) -> Path:
    """Store `tier2_reliability` at `TIER2_RELIABILITY` (or `path`)."""
    path = path or REPOSITORY / TIER2_RELIABILITY
    rows = tier2_reliability()
    os.makedirs(path.parent, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(TIER2_COLUMNS) + "\n")
        for r in sorted(rows, key=lambda r: (r["gene_id"], int(r["read"]))):
            fh.write("\t".join(str(r[c]) for c in TIER2_COLUMNS) + "\n")
    return path


def in_half(u: dict, half: str) -> bool:
    """Whether a row of `TIER2_COLUMNS` lies in a half: `both` is the open half and the sealed half together."""
    return u["half"] == half or (half == "both" and u["half"] in ("open", "sealed"))


def cell_line(u: dict) -> str:
    """What the scored lines say of a unit of the reliability of answers' cell: `lines` (a line of row 5.8),
    `not_primary` (no scored line on the primary assembly), `within` (one assembly by the scored line), `record_gene`
    (the gene tier names a successor), `record_none` (neither tier of the record names one), else `tier2_<verdict>`
    (the walk of the second tier names one that the sequence does not judge, or an equal copy)."""
    if u["in_lines"] == "1":
        return "lines"
    if u["region"] != "primary":
        return "not_primary"
    if u["record"] == "gene":
        return "record_gene"
    if u["record"] == "none":
        return "record_none"
    return f"tier2_{u['tier2_verdict']}"


CELL_LINES = {
    "lines": "lines of row 5.8",
    "not_primary": "ids with no scored line on the primary assembly (on a patch or a haplotype the sequence names "
                   "no truth)",
    "record_gene": "ids whose gene tier names a successor",
    "record_none": "ids for which neither tier of Ensembl's record names a successor (IDTrack's content reads the "
                   "genes of the target that hold the gene's transcripts, which no walk of the record reaches)",
}


def _cell_line_words(c: str) -> str:
    return CELL_LINES.get(c, f"ids whose walk of the second tier ends in the verdict `{c[6:]}`, which the second "
                             "tier's rule does not judge (an equal copy, or the instrument abstaining)")


def _tier2_reconcile(org: str) -> list[Row]:
    """Row 5.8 beside the reliability of answers' cell (`CELL`), from `TIER2_RELIABILITY`: the cell's units by what
    the scored lines say of them, and, for the cell, its units that are the holder's lines of row 5.8 and its other
    units, how many are judged, right and right exactly, half by half; the units left out by the truth's kind."""
    p = REPOSITORY / TIER2_RELIABILITY
    if not p.is_file():
        return []
    rows = _read(p)
    cell = [u for u in rows if u["in_cell"] == "1"]
    what = ("the units of the reliability of answers' cell of human retired ids decided by content through a chain, "
            "judged by sequence (`reliability_by_kind`, `content`/`chain`/`sequence`), read again unit by unit "
            f"and equal to the stored table in its counts. {RELIABILITY_RULE}")
    out = []
    holder = [u for u in rows if u["holder"] == "1"]
    out.append(_count("5.8", f"after.sequence.tier2_reliability.both.holder_in_cell.{org}", "reliability", "both",
                      sum(1 for u in holder if u["in_cell"] == "1"), len(holder),
                      "the lines of row 5.8 that IDTrack answers by the holder of the transcripts: those that are "
                      f"units of the cell; {what}", TIER2_RELIABILITY))
    for half in ("both", "sealed"):
        units = [u for u in cell if in_half(u, half)]
        c = collections.Counter(cell_line(u) for u in units)
        for line in sorted(c, key=lambda x: (x != "lines", x)):
            out.append(_count("5.8", f"after.sequence.tier2_reliability.{half}.cell_{line}.{org}", "reliability",
                              half, c[line], len(units), f"{what}: the units that are {_cell_line_words(line)}",
                              TIER2_RELIABILITY))
        for tag, desc, pop in (("cell", "every unit", units),
                               ("holder", "the units that are lines of row 5.8 (all answered by the holder of the "
                                          "transcripts)", [u for u in units if u["holder"] == "1"]),
                               ("other", "the units that are not lines of row 5.8",
                                [u for u in units if u["holder"] != "1"])):
            cc = cell_counts(pop)
            n = cc["judged"]
            base = f"{what}; {desc}"
            out.append(_count("5.8", f"after.sequence.tier2_reliability.{half}.{tag}_judged.{org}", "reliability",
                              half, n, cc["units"], f"{base}: the units judged (the sequence names one gene)",
                              TIER2_RELIABILITY))
            kinds = collections.Counter(u["truth_kind"] or "no_row" for u in pop if u["truth_kind"] != "one")
            for kind in ("several", "none", "no_row"):
                words = dict(several="the sequence names several genes or equal copies (classes several, "
                                     "below_share, copies)",
                             none="the old sequence lies in no gene (class none)",
                             no_row="the truth has no row on the primary assembly (a patch or a haplotype, or the "
                                    "instrument abstaining)")[kind]
                out.append(_count("5.8", f"after.sequence.tier2_reliability.{half}.{tag}_left_out_{kind}.{org}",
                                  "reliability", half, kinds[kind], cc["units"],
                                  f"{base}: the units left out as `no_truth_one_gene` because {words}",
                                  TIER2_RELIABILITY))
            out.append(_count("5.8", f"after.sequence.tier2_reliability.{half}.{tag}_right_exact.{org}",
                              "reliability", half, cc["right_exact"], n,
                              f"{base}: the judged units answered with exactly the truth's gene alone", TIER2_RELIABILITY))
            if n:
                lo, hi = wilson(cc["right"], n)
                out.append(_row("5.8", f"after.sequence.tier2_reliability.{half}.{tag}_right.{org}", "reliability",
                                half, "share", cc["right"] / n, cc["right"], n, lo, hi, "Wilson",
                                f"{base}: the expected share right of the judged units", TIER2_RELIABILITY))
    return out


def _tier2_rule(org: str, pop: str) -> list[Row]:
    """Row 5.8 judged by the rule of the reliability of answers, from `TIER2_RELIABILITY`: on the lines that rule
    judges, the walk's share right and its count right exactly, and IDTrack's beside it, for all its answers, those
    of the holder of the transcripts and those equal to the walk; both halves and the sealed half."""
    p = REPOSITORY / TIER2_RELIABILITY
    if not p.is_file():
        return []
    rows = [u for u in _read(p) if u["in_lines"] == "1"]
    out = []
    groups = (("lines", "every line", lambda u: True),
              ("answered", "the lines IDTrack answers (any route)", lambda u: bool(u["decided_by"])),
              ("holder", "the lines IDTrack answers by the holder of the transcripts", lambda u: u["holder"] == "1"),
              ("equal", "the lines IDTrack answers with exactly the walk's successors",
               lambda u: bool(u["decided_by"]) and sorted(u["genes"].split(";")) == sorted(u["walk"].split(";"))))
    for half in ("both", "sealed"):
        kept = [u for u in rows if in_half(u, half)]
        if half == "both":
            out.append(_count("5.8", f"after.sequence.tier2_rule.both.lines_in_a_half.{org}", "reliability", "both",
                              len(kept), len(rows), f"{pop}: the lines whose truth's unit lies in a half of the fold "
                              "(the open half or the sealed half without the units seen)", TIER2_RELIABILITY))
        for tag, desc, keep in groups:
            mine = [u for u in kept if keep(u)]
            judged = [u for u in mine if u["truth_kind"] == "one"]
            base = f"{pop}, {desc}, judged by the rule of the reliability of answers. {RELIABILITY_RULE}"
            out.append(_count("5.8", f"after.sequence.tier2_rule.{half}.{tag}_judged.{org}", "reliability", half,
                              len(judged), len(mine), f"{base}: the lines judged", TIER2_RELIABILITY))
            whos = (("walk", "the walk's successors", "walk"),) + (
                (("idtrack", f"IDTrack's answer ({CALL})", "genes"),) if tag != "lines" else ())
            for who, words, col in whos:
                s = [rule_score(u[col].split(";"), u["truth_gene"]) for u in judged]
                right, exact = sum(x[0] for x in s), sum(x[1] for x in s)
                out.append(_count("5.8", f"after.sequence.tier2_rule.{half}.{tag}_{who}_exact.{org}", "reliability",
                                  half, exact, len(judged), f"{base}: the judged lines where {words} is exactly the "
                                  "truth's gene alone", TIER2_RELIABILITY))
                if judged:
                    lo, hi = wilson(right, len(judged))
                    out.append(_row("5.8", f"after.sequence.tier2_rule.{half}.{tag}_{who}_right.{org}",
                                    "reliability", half, "share", right / len(judged), round(right, 2), len(judged),
                                    lo, hi, "Wilson", f"{base}: the expected share right of the judged lines, "
                                    f"{words}", TIER2_RELIABILITY))
    return out


# --- the part -----------------------------------------------------------------------------------------------------


def rows() -> list[Row]:
    """Every row of part 5.5, in the order of the note."""
    out: list[Row] = []
    for org in DEVELOPED:
        out.extend(by_evidence(org))
    for org in HELD_OUT:
        out.extend(organisms_rows(org))
    out.extend(controls_rows())
    out.extend(holder_rows())
    out.extend(ties_rows())
    out.extend(tier2_rows())
    for org in USER:
        out.extend(user_rows(org))
    return sorted(out, key=lambda r: tuple(int(x) for x in r.row.split(".")))
