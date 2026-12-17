"""The paper's four large tables as supplementary files, printed in the supplement: a page of summary of each of the
first three, the fourth whole (docs/paper.md, "Supplementary tables").

`paper supplementary --to <manuscript>` writes, from stored files alone (no data root):

- `supplementary/supplementary_table_1_stated_numbers.tsv`: every stated number of the list (`results/paper/stated.tsv`)
  with the text the paper prints for it (the manuscript's `generated/values.json`, written by `paper values`), its half,
  its experiment, what it is and where it is read from;
- `supplementary/supplementary_table_2_halves.tsv`: every accuracy of the list on the open half, on both halves and on
  the held-out half, and the held-out half less the open half (`results/paper/halves.tsv`);
- `supplementary/supplementary_table_3_after_opening.tsv`: the analyses made after the held-out half was opened
  (`results/paper/after_opening.tsv`), whole, with their definitions and sources;
- `supplementary/supplementary_table_4_tool_comparison.tsv`: the comparison with other tools, each tool by task and
  organism (`results/g/v0.2.0/all/tool_task.tsv`, family G's published table), whole, every number as stored, its
  columns named for agreement with Ensembl's tables (`TABLE4_NAMES`);
- `supplementary/README.txt`: what each file holds and what each of its columns is, how each printed column of the
  fourth is computed from them (`TABLE4_PRINTED`), the list of accessions of `paper.accessions` included;
- `generated/supp_table1_summary.tex` to `supp_table4_summary.tex`: the rows of the printed summary of each (by
  experiment, the count of numbers; by part of the third, what the part asks, its rows and how many are of the
  held-out half); the fourth is printed whole in the form each tool is asked in, by task, organism and tool: the share
  of the task's lines the tool can be asked, the lines scored, its agreement with Ensembl's tables by both tests (the
  ends of its interval rounded outwards) and IDTrack's answer on the same lines by both;
- `generated/supp_table4_reading.tex`: the rows of the fourth table's second part, family G's reading of its
  disagreements with IDTrack (`results/g/v0.2.0/all/reading_summary.tsv`), whole.

The files are tab-separated text in UTF-8 with one header row and nothing else, so that a spreadsheet, R or pandas
opens them as they are; the columns are described in the README beside them, not in a comment line that a reader's
tools would take for data. `check` writes them again in memory and names each file that is missing or differs.
"""
from __future__ import annotations

import csv
import io
import json
import re
from collections import Counter
from decimal import Decimal
from pathlib import Path

from idtrack_reproducibility.paper import halves
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.stated import LIST
from idtrack_reproducibility.paper.tables import latex_text

__all__ = ["CORRECTED", "FILES", "FOLDER", "LABELLED", "ORGANISMS", "PART_ASKS", "README", "READING",
           "READING_GROUPS", "READING_SUMMARY", "SUMMARIES", "TASK_WORDS", "TOOLS", "WORDS", "check", "labelled",
           "reader", "rows4", "rows4_reading", "write", "written"]

FOLDER = "supplementary"
"""The manuscript's folder of supplementary files."""
FILES = {1: "supplementary_table_1_stated_numbers.tsv", 2: "supplementary_table_2_halves.tsv",
         3: "supplementary_table_3_after_opening.tsv", 4: "supplementary_table_4_tool_comparison.tsv"}
"""Each supplementary table's file, by its number."""
README = "README.txt"
SUMMARIES = {n: f"supp_table{n}_summary.tex" for n in FILES}
"""Each table's printed summary's rows, in the manuscript's `generated/` folder."""
READING_SUMMARY = "supp_table4_reading.tex"
"""The printed rows of Supplementary Table 4's second part, the reading of the disagreements (`rows4_reading`)."""

HALF_WORDS = {"sealed": "held-out", "open": "open", "both": "both", "none": ""}
"""A half as a reader meets it."""

KIND_WORDS = {
    "accuracy": "an accuracy of IDTrack, or of a route the authors composed, on the held-out half",
    "comparator": "a route compared with IDTrack, on the same held-out units",
    "alone": "another route stated alone, on both halves",
    "no_idtrack": "a number without an answer of IDTrack",
    "instrument": "IDTrack as the measuring instrument, on both halves",
    "case": "a named case of the open half: a count, never a rate",
    "contest": "a rule chosen between candidates, measured once on the held-out half",
    "no_sealed": "an experiment without a held-out half: the open half",
    "spent": "a number of IDTrack whose held-out units were seen in development: the open half, a count",
    "organisms": "an organism on which nothing was developed: every unit is held out",
    "design": "a constant of the design, fixed before the held-out half was opened",
    "summary": "a count over the prespecified numbers themselves",
}
"""What a stated number is, by its kind on the list, in a reader's words."""

PART_ASKS = {
    "5.1": "the census of public data and the example of Fig. 1a: what the unmatched rows are, how genevintage and "
           "cbGenes, two published tools that estimate a list's release, fare, the census without the series that "
           "group others, the genes and lists of the example of Fig. 1a, and the census's statements, ages and "
           "arbiter in more detail; how often two series differ in release and what joining them loses",
    "5.2": "the recounted library and the census of symbols: where each route places the molecules it misplaces, and "
           "what symbol updaters change and why",
    "5.3": "retired gene IDs compared with Ensembl's REST service: where IDTrack and the REST service differ",
    "5.4": "the nomenclature authorities, NCBI and UniProt: what each database's own history decides, and where it "
           "gives no answer",
    "5.5": "Ensembl's record, the sequence and the organisms: how often each kind of answer agrees with the sequence, "
           "by organism",
    "5.6": "names matched through time: the primers, the association papers and the signatures, by kind of name, and "
           "how often the release dated from a paper's names changes the answer; the association papers by NCBI's "
           "symbol of their date",
    "5.7": "one call across data types: every table and task judged as the scorecard judges; the legacy tumor "
           "matrix, the mutation rows by the identifier they carry, and the probe sets whose NCBI gene ID was "
           "withdrawn, route by route",
    "5.8": "gene lists, CELLxGENE Discover, CellTypist, scGPT and pooled datasets: the deposits behind the count "
           "tables route by route, the lists of 10x Genomics, the models' vocabularies, the datasets' pairs by "
           "distance in releases and CELLxGENE Discover in mouse",
    "5.9": "the held-out halves and the rules IDTrack does not apply: how much of each half development saw; gene "
           "IDs by era and the fates of those a join loses; the scorecard's rows item by item and its verdicts at "
           "other margins and with each database's own file first; the prespecified numbers whose halves differ",
    "5.10": "names alone on the census's shared references: each route's rows right, on another gene, tied and with "
            "no gene, per reference and weighted by the series that carry it",
    "5.11": "the example of Fig. 1a under the toolkits' default tests: the top genes that are one gene under two "
            "names, and what a join on the shared names drops",
    "5.12": "contradicted statements of a release examined by hand: what each statement concerns",
    "5.13": "entries in which the patterns found no release, examined by hand: how many state one in other words, and "
            "what the heads of dense tables show",
    "5.14": "a random subsample of every tested shared reference: whether a subsampled list still dates, and each "
            "route's rows "
            "right, on another gene, tied and with no gene",
    "5.15": "the example of Fig. 1a through the toolkits as shipped: the top genes of Scanpy's and Seurat's own tests "
            "that are one gene under two names",
    "5.16": "the comparisons on further populations: each distinct gene list once, the rows by kind of name and the "
            "release found by hand; dating checked against known releases; the halves without repeated rows; retired "
            "IDs on one denominator; the recount's measured cost; HGNChelper's rows; every reported name; IDTrack's "
            "dating compared with genevintage and cbGenes; the network's held-out links and the Human Cell Atlas's "
            "rule",
    "5.17": "the comparison with 15 tools and services, summed up as the text states it: the comparisons in which "
            "a tool agrees less often than IDTrack, as often or more often, by either test, beside IDTrack's "
            "listing and with each side's undecided lines counted as not right; on names and other databases' IDs, "
            "each task's medians; the reading of the disagreements by task",
}
"""What each part of the table of analyses made after the opening asks, in a reader's words."""

WORDS = (
    ("the fold", "the division of every experiment's units into an open half and a held-out half (the repository's "
                 "sealed half), drawn on 2026-11-30 by the SHA-256 of a fixed salt and the unit; the rules of IDTrack "
                 "0.2.0 were chosen on the open half, and the held-out half is scored once, on the frozen package "
                 "(docs/fold.md)"),
    ("a family", "one of the repository's benchmark families, each measuring one subject of IDTrack's answers: A, "
                 "history travel; A*, the hardest lineages; B, names over time; C, external identifiers; D, "
                 "real-world inputs; and others (README, docs/families/); a modest selection is a family's part of "
                 "the modest set, the regression set against which every change of the package was checked "
                 "(docs/modest.md, docs/fold.md)"),
    ("the harness", "the accuracy harness, the judge of right and wrong for IDTrack: every query has an expected answer "
                    "taken from Ensembl's own data, never from IDTrack (docs/harness.md)"),
    ("the pilot library", "the recount experiment's pilot: the library pbmc_1k_v3 of 10x Genomics, whose scores "
                          "within GRCh38 (release 93 against the target release) the paper's third figure "
                          "shows (docs/experiments/recount.md)"),
)
"""Words of the benchmark repository that Table 3's stored definitions use, each in the words of the repository's
documents (the supplementary files' README)."""
CORRECTED = (
    ("crossmodal.withdrawn_probe_sets", "its note says \"answered by the call\"; the number counts every held-out "
                                        "probe set whose gene ID NCBI has withdrawn, answered by the call or not (the "
                                        "column `units` of its row; the call's answers are the column `answered`)"),
)
"""Notes of Table 1 that the list of stated numbers fixed before the held-out half was opened and that say more than
the number counts, each with what the number counts (the supplementary files' README)."""
LABELLED = (
    ("tools.converter_", "the ID History Converter's table read by a rule of ours"),
    ("tools.merged_", "Geneslator's documented rule composed from its published data"),
)
"""The numbers of Table 1 that read another tool's published data by a rule written for this comparison, the tool not
run, each by the start of its keys and the words that label it: they open the number's printed note (the keys and
the notes fixed with the list do not change)."""


def labelled(key: str, note: str) -> str:
    """A number's printed note, opened by its label where `LABELLED` names its key."""
    label = next((words for start, words in LABELLED if key.startswith(start)), "")
    return f"{label}; {note}" if label and note else note or label

_SEALED_VERB = re.compile(r"\b(is|are|was|were|be) sealed(?!\w|[./-]\w)")
_SEALED = re.compile(r"(?<![\w./-])sealed(?!\w|[./-]\w)")


def reader(text: str) -> str:
    """A stored text in a reader's words: the repository's "sealed" half is the held-out half (a verb's "is sealed"
    becomes "is held out", every other "sealed" word "held-out"); a name or a path that holds it (`x.sealed.y`, `/sealed/`) is never
    changed."""
    return _SEALED.sub("held-out", _SEALED_VERB.sub(r"\1 held out", text))


_EXPERIMENT = re.compile(r"^(?:results/)?experiments/(?:sealed/)?([a-z0-9_]+)/")

TABLE1 = (("key", "the number's name, as the benchmark repository and the paper's sources write it"),
          ("value", "the text the paper prints for it; empty where it is not stated (see note)"),
          ("half", "the half of the data it is computed on: held-out, open, both (the two together), or empty for a "
                   "constant of the design"),
          ("experiment", "the experiment whose published table it is read from (empty for the paper's own files)"),
          ("kind", "what the number is"),
          ("unit", "the unit it counts, where the number is a share or a count of units"),
          ("note", "the kind of number as it is printed (a count, a share as a percentage, ...), or why it is not "
                   "stated"),
          ("file", "the file it is read from, in the benchmark repository (root: repository) or its data root (root: "
                   "data)"),
          ("root", "repository or data"),
          ("filter", "the rows of the file it reads (JSON: column to value)"),
          ("column", "the column or columns it reads"),
          ("reduce", "how the rows are combined (empty: one row)"))
TABLE2 = (("key", "the number's name, as in Supplementary Table 1"),
          ("experiment", "the experiment it is read from"),
          ("file", "the published table it is read from, in the benchmark repository"),
          *((f"{h}_{c}", f"on the {w}: the {d}")
            for h, w in (("open", "open half"), ("both", "both halves"), ("held_out", "held-out half"))
            for c, d in (("estimate", "estimate (a share between 0 and 1, or a difference of two shares)"),
                         ("low", "lower end of its 95% interval"), ("high", "upper end of its 95% interval"),
                         ("units", "units scored"))),
          ("difference", "the held-out half less the open half"),
          ("difference_low", "the lower end of the 95% interval of the difference"),
          ("difference_high", "the upper end of the 95% interval of the difference"),
          ("differs", "1 where the interval of the difference excludes zero, else 0"))
TABLE3 = (("part", "the part of the table (one experiment or a group of them)"),
          ("row", "the row's number within its part"),
          ("name", "the row's name, as the benchmark repository and the paper's sources write it"),
          ("experiment", "the experiment it is read from"),
          ("half", "the half of the data it is computed on: held-out, open or both"),
          ("unit", "what the value is: count, percent, points (percentage points), releases, months, share (between 0 "
                   "and 1) or text"),
          ("value", "the value"),
          ("k", "the numerator of a share, or the count of a population"),
          ("n", "the denominator, or the units scored"),
          ("low", "the lower end of the 95% interval"),
          ("high", "the upper end of the 95% interval"),
          ("interval", "how the interval was made: wilson (Wilson's score interval), jeffreys (a share estimated "
                       "over strata of a sample, each stratum's share drawn from its Jeffreys distribution) or a "
                       "bootstrap over the named units"),
          ("definition", "what the row counts, in words"),
          ("source", "the files it is read from (semicolon-separated)"))
TOOLS = "results/g/v0.2.0/all/tool_task.tsv"
"""Family G's published table of each tool by task and organism, which Supplementary Table 4 is."""
TASK_WORDS = {"a": "an Ensembl gene ID of an earlier release, to its gene of release 115",
              "b": "an Ensembl gene ID of release 115",
              "c": "a symbol or name",
              "d": "a previous symbol, an alias or a synonym",
              "e": "an identifier of another database (NCBI gene ID, RefSeq or UniProt accession)"}
"""What each task of the comparison asks (docs/families/g.md, "The tasks and the lines")."""
ORGANISMS = (("homo_sapiens", "Human"), ("mus_musculus", "Mouse"), ("sus_scrofa", "Pig"),
             ("macaca_mulatta", "Rhesus macaque"), ("macaca_fascicularis", "Cynomolgus macaque"))
"""The organisms of Supplementary Table 4's printed rows, in the order printed, with the names printed."""
READING = "results/g/v0.2.0/all/reading_summary.tsv"
"""Family G's reading of its disagreements with IDTrack's answer by the exact test (docs/families/g.md, "The reading
of the disagreements"), per tool and task, every organism together: the sampled lines where the tool is wrong, with
the weighted shares of the four groups of what it did, and the sampled lines where IDTrack is wrong, with the weighted
share of them that a known limitation states. Supplementary Table 4's second part prints it whole."""
READING_GROUPS = ("truly wrong", "right under another reading", "not a question the tool claims",
                  "the service failed")
"""The groups of what a tool did on a sampled line where it is wrong, in `READING`'s order of columns."""
TABLE4 = (("subject", "the tool queried (ensembl_rest_lookup: Ensembl REST's lookup by symbol; ncbi_files: NCBI's "
                      "gene files resolved as NCBI's README describes; orgdb, ensdb: Bioconductor's org.*.eg.db and "
                      "the EnsDb of Ensembl 113)"),
          ("form", "how the input was given: best, an identifier's version removed (the reading a careful user gives "
                   "a tool that takes no versions), or stated, as the line states it"),
          ("organism", "the organism"),
          ("task", "what the line asks: " + "; ".join(f"{t}, {w}" for t, w in TASK_WORDS.items())),
          ("tier", "web, the services queried over the network (at most 10,000 lines per organism and source); local, "
                   "the packages and files run here (at most 100,000)"),
          ("lines", "the lines of the task and organism that the tool's tier is asked (a local tool is asked the web "
                    "tier's lines too), less those their source family has since withdrawn (excluded): not_supported "
                    "+ posed + not_answered"),
          ("excluded", "the lines of the task, organism and tier that their source family has since withdrawn: scored "
                       "for no tool and not among the lines"),
          ("not_supported", "of the lines, those the tool cannot pose (an organism, a task, a release or a kind of "
                            "input it does not take): never queried, outside every agreement"),
          ("posed", "of the lines, those the tool can pose that a usable stored response of the tool answers: with "
                    "genes, with none, or with the tool's failure for that input (error)"),
          ("not_answered", "of the lines, those the tool can pose that no usable stored response answers, never "
                           "scored: BioMart's lines at archives that did not answer on the dates it was queried, and "
                           "in the form stated a few of Ensembl REST's lines of task e that its pass did not ask"),
          ("left_out", "of the posed lines, those a tool answering at another release than 115 cannot be compared on: "
                       "a line asked at 115 whose standard Ensembl's own tables give otherwise at the tool's release "
                       "(the rule of an equal standard); never scored"),
          ("kept", "posed less left_out: the lines the tool is scored on (by either test, agree + disagree + "
                   "undetermined + error)"),
          *((f"{c}_all", f"of the kept lines, {d}, by the exact test (the tool's genes are exactly the genes "
                         "Ensembl's tables give)")
            for c, d in (("agree", "those on which the tool agrees with Ensembl's tables"),
                         ("disagree", "those on which it does not"),
                         ("undetermined", "those on which Ensembl's tables cannot decide its answer"),
                         ("error", "those whose answer is the tool's failure for the input"))),
          ("agreement_all", "agree_all / (agree_all + disagree_all + error_all), the undetermined lines set aside: the "
                            "tool's agreement by the exact test, stored rounded to four decimals"),
          ("wilson_low_all", "the lower end of the 95% Wilson interval of agree_all in agree_all + disagree_all + "
                             "error_all, unrounded"),
          ("wilson_high_all", "the upper end of that interval, unrounded"),
          ("coverage", "the share of kept lines to which the tool gives a gene, stored rounded to four decimals"),
          ("idtrack_n_all", "the kept lines on which IDTrack's listing is scored by the exact test (every kept line), "
                            "counted before the lines on which the standard cannot decide IDTrack's listing are set "
                            "aside: idtrack_agree_all + idtrack_disagree_all + idtrack_undetermined_all + "
                            "idtrack_error_all; the lines set aside need not be the tool's"),
          ("idtrack_agreement_all", "idtrack_agree_all / (idtrack_agree_all + idtrack_disagree_all + "
                                    "idtrack_error_all): the agreement of IDTrack's listing (every gene its answer "
                                    "names) by the exact test, stored rounded to four decimals"),
          *((f"{c}_best", f"of the kept lines, {d}, by the lenient test (a non-empty part of the genes Ensembl's "
                          "tables give, or none where they give none)")
            for c, d in (("agree", "those on which the tool agrees with Ensembl's tables"),
                         ("disagree", "those on which it does not"),
                         ("undetermined", "those on which Ensembl's tables cannot decide its answer"),
                         ("error", "those whose answer is the tool's failure for the input"))),
          ("agreement_best", "agree_best / (agree_best + disagree_best + error_best), the undetermined lines set "
                             "aside: the tool's agreement by the lenient test, stored rounded to four decimals"),
          ("wilson_low_best", "the lower end of the 95% Wilson interval of agree_best in agree_best + disagree_best "
                              "+ error_best, unrounded"),
          ("wilson_high_best", "the upper end of that interval, unrounded"),
          ("idtrack_n_best", "the kept lines on which IDTrack's answer is scored by the lenient test (every kept "
                             "line), counted before the lines on which the standard cannot decide it are set aside: "
                             "idtrack_agree_best + idtrack_disagree_best + idtrack_undetermined_best + "
                             "idtrack_error_best; the lines set aside need not be the tool's"),
          ("idtrack_agreement_best", "idtrack_agree_best / (idtrack_agree_best + idtrack_disagree_best + "
                                     "idtrack_error_best): the agreement of IDTrack's answer (its best genes) by the "
                                     "lenient test, stored rounded to four decimals"),
          ("idtrack_n_answer", "the kept lines on which IDTrack's answer is scored by the exact test (every kept "
                               "line), counted before the lines on which the standard cannot decide it are set aside: "
                               "idtrack_agree_answer + idtrack_disagree_answer + idtrack_undetermined_answer + "
                               "idtrack_error_answer; the lines set aside need not be the tool's"),
          ("idtrack_agreement_answer", "idtrack_agree_answer / (idtrack_agree_answer + idtrack_disagree_answer + "
                                       "idtrack_error_answer): the agreement of IDTrack's answer (its best genes) by "
                                       "the exact test, stored rounded to four decimals; the agreement set against "
                                       "the tool's agreement_all"),
          *((f"idtrack_{c}_{view}", f"of the idtrack_n_{view} lines, those on which {d}")
            for view, what, test in (("all", "IDTrack's listing", "the exact test"),
                                     ("best", "IDTrack's answer", "the lenient test"),
                                     ("answer", "IDTrack's answer", "the exact test"))
            for c, d in (("agree", f"{what} agrees with Ensembl's tables by {test}"),
                         ("disagree", f"{what} does not agree with them by {test}"),
                         ("undetermined", f"Ensembl's tables cannot decide {what} by {test}"),
                         ("error", "IDTrack failed with an error"))))
"""The columns of Supplementary Table 4, in the words of family G's report (`families/g/report.py`), named for what
they measure: agreement with Ensembl's tables of each identifier's own release, the standard of family G, from which
IDTrack's graph is built. The columns are the published table's (`TOOLS`) in its order, renamed by `TABLE4_NAMES`."""
TABLE4_NAMES = {"right_all": "agree_all", "wrong_all": "disagree_all", "rate_all": "agreement_all",
                "idtrack_rate_all": "idtrack_agreement_all", "right_best": "agree_best", "wrong_best": "disagree_best",
                "rate_best": "agreement_best", "idtrack_rate_best": "idtrack_agreement_best",
                "idtrack_rate_answer": "idtrack_agreement_answer",
                **{f"idtrack_{a}_{view}": f"idtrack_{b}_{view}" for view in ("all", "best", "answer")
                   for a, b in (("right", "agree"), ("wrong", "disagree"))}}
"""Supplementary Table 4's names of the published table's columns that it renames: the published table names them
right and wrong in family G's words; the file names them for agreement with Ensembl's tables."""
TABLE4_PRINTED = (
    ("Served", "(lines - not_supported) / lines, the share of the task's lines the tool can be asked; the lines "
               "not_answered (in the form best, BioMart's lines at archives that did not answer) count as served and "
               "are never scored"),
    ("Scored", "agree_all + disagree_all + error_all, the lines on which the standard decides the tool's answer by "
               "the exact test; the lenient test decides as many or fewer (agree_best + disagree_best + error_best)"),
    ("The tool, exact (95% CI)", "agreement_all (wilson_low_all to wilson_high_all)"),
    ("The tool, lenient", "agreement_best"),
    ("IDTrack, exact", "idtrack_agreement_answer, IDTrack's answer by the exact test on the tool's kept lines"),
    ("IDTrack, lenient", "idtrack_agreement_best, IDTrack's answer by the lenient test on the tool's kept lines"))
"""The columns of Supplementary Table 4a as printed (`rows4`), each computed from the columns of the file (the
supplementary files' README)."""


def _tsv(header: list[str], rows: list[list[str]]) -> str:
    out = io.StringIO()
    w = csv.writer(out, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_MINIMAL)
    w.writerow(header)
    w.writerows(rows)
    return out.getvalue()


def _read(path: Path) -> list[dict[str, str]]:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _experiment(file: str) -> str:
    m = _EXPERIMENT.match(file)
    return m.group(1) if m else ""


def _not_stated(fmt: dict) -> str:
    if fmt.get("kind") in ("held", "word"):
        return "not stated: the held-out half has fewer than 30 scored units, on which no rate is stated"
    return "not stated: its table is not published"


def table1(repository: Path, values: dict[str, dict]) -> list[list[str]]:
    """The rows of Supplementary Table 1: the list's keys, each with its printed text from `values` (values.json)."""
    rows = []
    for r in _read(Path(repository) / LIST):
        v = values.get(r["key"])
        rows.append([r["key"], v["plain"] if v else "", HALF_WORDS[r["half"]], _experiment(r["file"]),
                     KIND_WORDS[r["kind"]], reader(r["unit"]),
                     labelled(r["key"], reader(v["note"])) if v else _not_stated(json.loads(r["format"])),
                     r["file"], v["root"] if v else "", r["filter"], r["column"], r["reduce"]])
    return rows


def table2(repository: Path) -> list[list[str]]:
    """The rows of Supplementary Table 2: the stored table of the halves as it is, its held-out half so named."""
    return [[r[c] for c in halves.COLUMNS] for r in _read(Path(repository) / halves.FILE)]


def table3(repository: Path) -> list[list[str]]:
    """The rows of Supplementary Table 3: the stored table of analyses made after the opening, whole, in its order,
    the half in a reader's word and the definition in a reader's words (`reader`)."""
    from idtrack_reproducibility.paper.after import FILE, parse

    rows = parse((Path(repository) / FILE).read_text(encoding="utf-8"))
    return [[r.part, r.row, r.name, r.experiment, HALF_WORDS[r.half], r.unit, r.value, r.k, r.n, r.low, r.high,
             r.interval, reader(r.definition), r.source] for r in rows]


def table4(repository: Path) -> str:
    """Supplementary Table 4: family G's published table of each tool by task and organism, its header renamed by
    `TABLE4_NAMES` and every other line byte for byte; the header must name `TABLE4`'s columns in its order."""
    head, sep, body = (Path(repository) / TOOLS).read_text(encoding="utf-8").partition("\n")
    columns = [TABLE4_NAMES.get(c, c) for c in head.split("\t")]
    if columns != [name for name, _ in TABLE4]:
        raise ValueError(f"{TOOLS}: its columns are not those Supplementary Table 4 describes")
    return "\t".join(columns) + sep + body


def _readme() -> str:
    lines = ["Supplementary Tables 1 to 4",
             "",
             "Each table is a tab-separated text file in UTF-8 with one header row; a spreadsheet opens it as it is "
             "(choose tab as the separator if asked). Table 1 holds the texts the paper prints; the other tables hold "
             "the numbers as stored (Table 2's rounded to six decimals, Table 3's as each analysis computed them, "
             "Table 4's as its columns below say), which the paper prints rounded. Every file is written by the "
             "benchmark repository (idtrack-reproducibility, `idtrack-repro paper supplementary`) from its stored "
             "tables, and its check compares them byte for byte.",
             ""]
    for n, title, columns in ((1, "The prespecified numbers: the numbers fixed before the held-out half was opened",
                               TABLE1),
                              (2, "Every accuracy on the open half, on both halves and on the held-out half", TABLE2),
                              (3, "The analyses made after the held-out half was opened", TABLE3),
                              (4, "The comparison with other tools: how far the answers of 15 tools and "
                                  "services agree with Ensembl's own tables of each identifier's release, by task and "
                                  "organism, on the lines the tool can pose; a line it cannot pose is counted, never "
                                  "scored. The measure is agreement with Ensembl's tables (its GTF, its record of "
                                  "history and its cross-references of each release), the benchmark families' "
                                  "standard, never a tool's own record; IDTrack's graph is built from those tables. "
                                  "A tool that answers at another release is compared only on lines whose standard "
                                  "is the same there. The 15 are the file's 16 subjects with "
                                  "Ensembl REST's lookup by symbol counted with Ensembl REST: 9 queried over the "
                                  "network (Ensembl REST, BioMart, g:Profiler, MyGene.info, HGNC, UniProt, BridgeDb, "
                                  "gget, Seurat) and 6 run here (pyensembl, EnsDb 113, org.*.eg.db, limma, "
                                  "HGNChelper, NCBI's files). The services were queried on 2026-11-24 and 25 and "
                                  "scored from their stored responses (docs/families/g.md)",
                               TABLE4)):
        lines += [f"Supplementary Table {n}: {FILES[n]}", title, ""]
        lines += [f"  {name}: {words}" for name, words in columns]
        lines.append("")
    lines += ["Supplementary Table 4a as printed",
              "The rows of the form best with a kept line and an agreement, by task, organism and tool, each column "
              "computed from Table 4's: every column but Scored in per cent to one decimal, the ends of the interval "
              "rounded outwards (the lower end down, the upper end up), so that the printed interval holds the "
              "stored one.",
              ""]
    lines += [f"  {name}: {words}" for name, words in TABLE4_PRINTED]
    lines.append("")
    from idtrack_reproducibility.paper import accessions

    lines += [f"The public data of each experiment: {accessions.FILE.rsplit('/', 1)[1]}",
              "Every accession of public data each experiment uses, one row per experiment, kind and accession "
              "(written by `idtrack-repro paper accessions`); the supplement's table of public data counts them.",
              ""]
    lines += [f"  {name}: {words}" for name, words in accessions.COLUMN_WORDS]
    lines.append("")
    lines += ["Words of the benchmark repository",
              "Table 3's definitions are stored as the benchmark repository wrote them and keep some of its own words:",
              ""]
    lines += [f"  {name}: {words}" for name, words in WORDS]
    lines.append("")
    lines += ["Notes of Table 1 read more narrowly",
              "The notes were fixed with the list before the held-out half was opened; where a note says more than "
              "its number counts, this is what the number counts:",
              ""]
    lines += [f"  {key}: {words}" for key, words in CORRECTED]
    lines.append("")
    return "\n".join(lines)


def _summary(head: str, rows: list[list[str]]) -> str:
    """The rows of a printed summary, the last (the total) under a rule."""
    out = [f"% Generated by `idtrack-repro paper supplementary --to` (idtrack-reproducibility): the rows of {head}.",
           "% Never edited by hand."]
    out += [" & ".join(cells) + " \\\\" for cells in rows[:-1]]
    out += ["\\midrule", " & ".join(rows[-1]) + " \\\\"]
    return "\n".join(out) + "\n"


def _count(n: int) -> str:
    return f"{n:,}"


def _tool(subject: str) -> str:
    """A tool's name in the printed summary."""
    from idtrack_reproducibility.families.g.report import SUBJECT_NAMES

    return latex_text(SUBJECT_NAMES.get(subject, subject).replace("`", "").replace("\\*", "*"))


def _pct(share: str | float) -> str:
    return f"{100 * float(share):.1f}"


def _pct_end(share: str, bound: str) -> str:
    """A stored end of an interval in per cent to one decimal, rounded outwards: down for the lower end (`bound`
    "at_least"), up for the upper end ("at_most"), so that the printed interval holds the stored one."""
    return f"{V.rounded(Decimal(share) * 100, 1, bound):f}"


def rows4(t4: str) -> list[str]:
    """Supplementary Table 4's printed rows, every scored row of the form `best` (the reading of the input each tool
    is asked in, an identifier's version removed): by task, then organism (`ORGANISMS`), then tool, highest agreement
    first. A tool's row: the share of the task's lines it can be asked at all (those it cannot pose are counted and
    never queried), the lines its agreement is computed on, its agreement by the exact test with the 95% Wilson
    interval and by the lenient test, and the agreement of IDTrack's answer on the same kept lines by both tests, each
    in per cent to one decimal, the interval's ends rounded outwards (`_pct_end`). A task, or an organism of a task,
    without a scored tool is left out (`TABLE4_PRINTED`: the columns in words)."""
    rows = [r for r in csv.DictReader(io.StringIO(t4), delimiter="\t")
            if r["form"] == "best" and r["kept"] and int(r["kept"]) and r["agreement_all"]]
    names = dict(ORGANISMS)
    unknown = sorted({r["organism"] for r in rows} - set(names))
    if unknown:
        raise ValueError(f"{TOOLS}: organisms Supplementary Table 4 does not print: {unknown}")
    out: list[str] = []
    for task in sorted({r["task"] for r in rows}):
        out += ["\\addlinespace"] if out else []
        out.append(f"\\multicolumn{{7}}{{@{{}}l}}{{\\textbf{{{task}}}, {latex_text(TASK_WORDS.get(task, ''))}}} \\\\")
        for organism, name in ORGANISMS:
            mine = sorted((r for r in rows if r["task"] == task and r["organism"] == organism),
                          key=lambda r: (-float(r["agreement_all"]), _tool(r["subject"])))
            if not mine:
                continue
            out.append(f"\\multicolumn{{7}}{{@{{}}l}}{{\\emph{{{name}}}}} \\\\")
            for r in mine:
                judged = sum(int(r[c] or 0) for c in ("agree_all", "disagree_all", "error_all"))
                askable = int(r["lines"])  # the published table's lines leave the withdrawn ones out already
                asked = _pct(1 - int(r["not_supported"] or 0) / askable) if askable else "--"
                ours = [_pct(r[c]) if r[c] else "--" for c in ("idtrack_agreement_answer", "idtrack_agreement_best")]
                lenient = _pct(r["agreement_best"]) if r["agreement_best"] else "--"
                out.append(f"\\quad {_tool(r['subject'])} & {asked} & {_count(judged)} & {_pct(r['agreement_all'])} "
                           f"({_pct_end(r['wilson_low_all'], 'at_least')}--"
                           f"{_pct_end(r['wilson_high_all'], 'at_most')}) & {lenient} & {ours[0]} & {ours[1]} \\\\")
    return out


def rows4_reading(reading: str) -> list[str]:
    """The printed rows of Supplementary Table 4's second part, `READING` whole: per tool and task, the sampled lines
    where the tool is wrong and the weighted shares of `READING_GROUPS`, then the sampled lines where IDTrack's answer
    is wrong and the weighted share of them that a known limitation states, each share in whole per cent (a dash where
    no line was sampled)."""
    rows = list(csv.DictReader(io.StringIO(reading), delimiter="\t"))
    if not rows or any(g not in rows[0] for g in READING_GROUPS):
        raise ValueError(f"{READING}: not the groups Supplementary Table 4 prints")
    def whole(x: str | None) -> str:
        return f"{100 * float(x):.0f}" if x not in ("", None) else "--"

    out = []
    for r in sorted(rows, key=lambda r: (_tool(r["subject"]).lower(), r["subject"], r["task"])):
        cells = [_tool(r["subject"]), r["task"], _count(int(r["tool_wrong_sampled"])),
                 *(whole(r[g]) if int(r["tool_wrong_sampled"]) else "--" for g in READING_GROUPS),
                 _count(int(r["idtrack_wrong_sampled"])), whole(r["idtrack_known_limitation"])]
        out.append(" & ".join(cells) + " \\\\")
    return out


def summaries(t1: list[list[str]], t2: list[list[str]], t3: list[list[str]], t4: str) -> dict[int, str]:
    """{table: its printed summary's rows}: Tables 1 and 2 by experiment (the paper's own files last), Table 3 by
    part, Table 4 whole in the form `best`, by task, organism and tool (`rows4`)."""
    by = Counter(r[3] for r in t1)
    halves_ = {h: Counter(r[3] for r in t1 if r[2] == h) for h in ("held-out", "open", "both", "")}
    rows1 = [[latex_text(e) if e else "the paper's own files", _count(by[e]),
              *(_count(halves_[h][e]) for h in ("held-out", "open", "both", ""))]
             for e in sorted(by, key=lambda e: (e == "", e))]
    rows1.append(["all", _count(len(t1)), *(_count(sum(halves_[h].values())) for h in ("held-out", "open", "both",
                                                                                        ""))])
    by2 = Counter(r[1] for r in t2)
    differs = Counter(r[1] for r in t2 if r[-1] == "1")
    rows2 = [[latex_text(e), _count(by2[e]), _count(differs[e])] for e in sorted(by2)]
    rows2.append(["all", _count(len(t2)), _count(sum(differs.values()))])
    by3 = Counter(r[0] for r in t3)
    held3 = Counter(r[0] for r in t3 if r[4] == "held-out")
    rows3 = [[p, latex_text(PART_ASKS[p]), _count(by3[p]), _count(held3[p])]
             for p in sorted(by3, key=lambda p: tuple(int(x) for x in p.split(".")))]
    rows3.append(["", "all", _count(len(t3)), _count(sum(held3.values()))])
    return {1: _summary("Supplementary Table 1's summary (experiment, numbers, held-out, open, both, no half)",
                        rows1),
            2: _summary("Supplementary Table 2's summary (experiment, accuracies, differing)", rows2),
            3: _summary("Supplementary Table 3's summary (part, what it asks, rows, held-out)", rows3),
            4: "\n".join(["% Generated by `idtrack-repro paper supplementary --to` (idtrack-reproducibility): the "
                           "rows of Supplementary Table 4 (by task, organism and tool: the share of the task's lines "
                           "the tool can be asked, the lines scored, its agreement by the exact test with its 95% CI "
                           "and by the lenient test, IDTrack's answer on the same lines by both).",
                           "% Never edited by hand.", *rows4(t4)]) + "\n"}


def written(repository: Path, manuscript: Path) -> dict[str, str]:
    """{path in the manuscript: text} of every file `write` writes; Table 1 reads the manuscript's
    `generated/values.json`, which must be written first (`paper values`)."""
    values_json = Path(manuscript) / "generated" / "values.json"
    if not values_json.exists():
        raise FileNotFoundError(f"{values_json}: not written (`idtrack-repro paper values --to`)")
    values = json.loads(values_json.read_text(encoding="utf-8"))
    t1, t2, t3, t4 = table1(repository, values), table2(repository), table3(repository), table4(repository)
    header2 = [name for name, _ in TABLE2]
    out = {f"{FOLDER}/{FILES[1]}": _tsv([name for name, _ in TABLE1], t1),
           f"{FOLDER}/{FILES[2]}": _tsv(header2, t2),
           f"{FOLDER}/{FILES[3]}": _tsv([name for name, _ in TABLE3], t3),
           f"{FOLDER}/{FILES[4]}": t4,
           f"{FOLDER}/{README}": _readme()}
    out.update({f"generated/{SUMMARIES[n]}": text for n, text in summaries(t1, t2, t3, t4).items()})
    reading = (Path(repository) / READING).read_text(encoding="utf-8")
    out[f"generated/{READING_SUMMARY}"] = "\n".join([
        "% Generated by `idtrack-repro paper supplementary --to` (idtrack-reproducibility): the rows of Supplementary "
        "Table 4's second part (family G's reading of its disagreements with IDTrack, per tool and task).",
        "% Never edited by hand.", *rows4_reading(reading)]) + "\n"
    return out


def write(repository: Path, manuscript: Path) -> list[Path]:
    """Write the files of `written` into the manuscript."""
    paths = []
    for rel, text in written(repository, manuscript).items():
        path = Path(manuscript) / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
        paths.append(path)
    return paths


def check(repository: Path, manuscript: Path) -> list[str]:
    """Each file of `written` that is missing from the manuscript or differs from what the stored tables give."""
    try:
        want = written(repository, manuscript)
    except FileNotFoundError as e:
        return [str(e)]
    out = []
    for rel, text in want.items():
        path = Path(manuscript) / rel
        if not path.exists():
            out.append(f"{path}: not written (`idtrack-repro paper supplementary --to`)")
        elif path.read_text(encoding="utf-8") != text:
            out.append(f"{path}: not what `idtrack-repro paper supplementary --to` writes from the stored tables")
    return out
