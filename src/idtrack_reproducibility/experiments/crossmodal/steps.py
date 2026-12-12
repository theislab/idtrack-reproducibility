"""The steps of the experiment, in order, its headline tables and its sources (docs/experiments/crossmodal.md,
"Reproduce"; the spine, `experiments/spine.py`, docs/reproduce.md).

Each task declares its own steps in `<task>/steps.py` (`STEPS`: its `fetch`, `units` and `routes`, named
`<task>_<step>`; `SOURCES` for its store `raw/<task>/`; `ORGANISMS`; `DISK_GB`); this module adds the shared steps:
`answers` (IDTrack's answers, once per organism, after every task's `routes`), one `score` per task, and `report`.
"""
import importlib

from idtrack_reproducibility.experiments.crossmodal import tasks as T
from idtrack_reproducibility.experiments.spine import Step

_PARTS = [importlib.import_module(f"idtrack_reproducibility.experiments.crossmodal.{t}.steps") for t in T.TASKS]
_ORGANISMS = tuple(sorted({o for p in _PARTS for o in p.ORGANISMS}))
_ROUTES = tuple(f"{t}_routes" for t in T.TASKS)
_REHEARSAL = "the rehearsal at the target release with IDTrack 0.2.0 (2026-12-05)"
# each task's scoring as measured (the longest of its runs and the largest peak); the default limits, 6 GB and half
# an hour, hold all but the tasks named in `_SCORE_GB` and `_SCORE_HOURS`
_SCORE_MEASURED = {"network": "24:26 minutes, 3.42 GB at most; exact peak 4.29 GB, the largest resident set of one "
                              "process, in a run of 45:41 minutes, measured 2026-12-08; the longest complete run "
                              "45:38 minutes, measured 2026-12-08",
                   "proteomes": "17:06 minutes, 1.33 GB at most; the longest complete run 28:16 minutes, measured "
                                "2026-12-07",
                   "mutations": "15:50 minutes, 1.34 GB at most; the longest complete run 17:49 minutes, measured "
                                "2026-12-07",
                   "arrays": "7:29 minutes, 1.43 GB at most; the longest complete run 14:47 minutes, measured "
                             "2026-12-07",
                   "guides": "7:24 minutes, 1.02 GB at most; the longest complete run 14:41 minutes, measured "
                             "2026-12-07",
                   "chromatin": "6:04 minutes, 0.63 GB at most",
                   "legacy": "5:09 minutes, 1.98 GB at most; exact peak 7.8 GB, the largest resident set of one "
                             "process, in a run of 5:22 minutes, measured 2026-12-08",
                   "pqtl": "0:59 minutes, 0.16 GB at most",
                   "antibodies": "0:33 minutes, 0.13 GB at most"}
_SCORE_GB = {"legacy": 10, "network": 5.5}
_SCORE_HOURS = {"mutations": 0.8, "network": 2, "proteomes": 1.2, "arrays": 0.7, "guides": 0.7}
# each task's tables (`score`); the summaries of the three halves among them, each with its sealed twin beside it
# (`common.write_halves`: the rows of IDTrack's readings on the sealed half and on both), and the tables of lines that
# hold IDTrack's answers (their open half's rows published to the score's folder, the others in the twin)
_SCORE_TABLES = ("lines.tsv.gz", "rates.tsv", "paired.tsv", "graph_only.tsv", "coalesced_only.tsv",
                 "graph_only_summary.tsv", "withdrawn.tsv", "denominator.tsv", "cases.tsv", "panel.tsv")
_SCORE_TWINS = ("rates.tsv", "paired.tsv", "graph_only.tsv", "coalesced_only.tsv", "graph_only_summary.tsv",
                "withdrawn.tsv", "denominator.tsv", "panel.tsv")
# what each task's set of target genes reads (`<task>.routes.target_genes`, cut to by `score`): the target release's
# gene tables of the task's organisms; for `legacy` the harmonized matrices' gene map in the `uc_lncrna` store, for
# `chromatin` the RNA reference's genes, a table of the task's own (`chromatin_units`)
_SCORE_READS = {t: tuple(f"truth/{o}/gtf" for o in p.ORGANISMS) for t, p in zip(T.TASKS, _PARTS)
                if t not in ("legacy", "chromatin")}
_SCORE_AFTER = {"legacy": ("uc_lncrna:imports",)}
_REPORT_TWINS = ("rates.tsv", "paired.tsv", "graph_only_summary.tsv", "withdrawn.tsv", "denominator.tsv",
                 "panel.tsv")


def _twin(name):
    return name[:-4] + "_sealed.tsv"


STEPS = [s for p in _PARTS for s in p.STEPS] + [
    Step("answers", ".answers", "IDTrack's answers to every task's questions: undated, dated by the table, recorded "
         "links only", args=("{organism}", "{graph}", "{label}"),
         writes=tuple(f"answers/{{label}}/{t}__{x}{{organism}}.{e}" for t in T.TASKS
                      for x, e in (("", "tsv.gz"), ("dating_", "tsv"), ("manifest_", "json"))), after=_ROUTES, organisms=_ORGANISMS,
         package=True, env="idtrack", memory_gb=6, hours=3,
         measured=f"{_REHEARSAL}: human 1:08:22 and 1:02:09 hours, 4.43 GB at most (of the first run the legacy "
                  "task 640 s, the mutations 906 s, the probe sets 283 s, the guides 635 s, the chromatin 211 s, the "
                  "proteomes 1061 s, the network 208 s, the pQTL 122 s); pig 14:40 and 16:32 minutes, 1.46 GB"
                  "; the longest complete run 1:08:22 hours, measured 2026-12-05"),
] + [
    Step(f"{t}_score", ".score", f"every route's verdict per unit of the task `{t}`, its rates, paired differences, "
         "the graph's own contribution, withdrawn identifiers, denominator and named cases", args=("{label}", t),
         writes=tuple(f"scores/{{label}}/{t}/{f}" for f in _SCORE_TABLES + tuple(_twin(x) for x in _SCORE_TWINS)),
         after=("answers", f"{t}_routes", f"{t}_units") + _SCORE_AFTER.get(t, ()), package=True,
         reads=_SCORE_READS.get(t, ()), memory_gb=_SCORE_GB.get(t, 6),
         hours=_SCORE_HOURS.get(t, 0.5), measured=f"{_REHEARSAL}: {_SCORE_MEASURED[t]}")
    for t in T.TASKS
] + [
    Step("report", ".report", "the tables a reader sees, per task and across tasks", args=("{label}",),
         writes=("scores/{label}/summary.txt", "scores/{label}/rates.tsv", "scores/{label}/paired.tsv",
                 "scores/{label}/graph_only_summary.tsv", "scores/{label}/withdrawn.tsv",
                 "scores/{label}/denominator.tsv", "scores/{label}/cases.tsv", "scores/{label}/dating.tsv",
                 "scores/{label}/panel.tsv") + tuple(f"scores/{{label}}/{_twin(x)}" for x in _REPORT_TWINS),
         after=tuple(f"{t}_score" for t in T.TASKS) + ("legacy_cases",), package=True, memory_gb=3.5, hours=0.5,
         measured="a run on a complete pass's stored inputs at the target release (2026-12-10), with the shares "
                  "beside the counts (`shares`): 8:55 minutes, 2.68 GB"),
]

PUBLISH = ["scores/{label}/summary.txt", "scores/{label}/rates.tsv", "scores/{label}/paired.tsv",
           "scores/{label}/graph_only_summary.tsv", "scores/{label}/withdrawn.tsv", "scores/{label}/denominator.tsv",
           "scores/{label}/cases.tsv", "scores/{label}/dating.tsv", "scores/{label}/panel.tsv"] + [
    x for p in _PARTS for x in getattr(p, "PUBLISH", [])]

# The published tables that measure the data over both halves with the package as the instrument (docs/fold.md,
# "Which half each stated number reads", point 4): IDTrack's dating of every table read, which holds nothing by halves
# (a table is dated from all its strings).
INSTRUMENT = ["scores/{label}/dating.tsv"]

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
_SEALED_WHAT = {"rates.tsv": "every IDTrack reading's rates on the sealed half and on both",
                "paired.tsv": "IDTrack's readings against the routes compared with them, on the sealed half and "
                              "on both",
                "graph_only.tsv": "the rows only IDTrack answers, on the sealed half (and the units seen)",
                "coalesced_only.tsv": "the rows only the coalesced route answers, on the sealed half (and the units "
                                      "seen)",
                "graph_only_summary.tsv": "the rows only one route answers, counted on the sealed half and on both",
                "withdrawn.tsv": "IDTrack's answers to withdrawn identifiers on the sealed half and on both",
                "denominator.tsv": "the rows IDTrack answers by kind, on the sealed half and on both",
                "panel.tsv": "the default call's reading back on the sealed half and on both"}
SEALED = {**{f"scores/{{label}}/{t}/lines.tsv.gz": f"every route's verdict per unit of `{t}`, IDTrack's on both "
             "halves" for t in T.TASKS},
          **{f"scores/{{label}}/{t}/{_twin(x)}": f"`{t}`: {_SEALED_WHAT[x]}" for t in T.TASKS for x in _SCORE_TWINS},
          **{f"scores/{{label}}/{_twin(x)}": f"every task: {_SEALED_WHAT[x]}" for x in _REPORT_TWINS},
          **{k: v for p in _PARTS for k, v in getattr(p, "SEALED", {}).items()}}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = tuple(f"scores/{{label}}/{t}/{x}" for t in T.TASKS
                       for x in ("lines.tsv.gz", _twin("graph_only.tsv"), _twin("coalesced_only.tsv")))

# modules with a `__main__` that no step runs: the store's import of a file fetched before, and the proteomes'
# import of the trials' fetched files with their recorded addresses, times and checksums
HELPERS = {"store": "by hand: a file fetched before taken into the store (`store import`)",
           "proteomes.trials": "by hand, once: the earlier trials' fetched files of the protein tasks taken into the store"}

ENVIRONMENTS = {k: v for p in _PARTS for k, v in getattr(p, "ENVIRONMENTS", {}).items()}

DISK_GB = round(sum(p.DISK_GB for p in _PARTS), 2)

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py); each task's
# patterns are under its folder `raw/<task>/`.
SOURCES = [(f"{t}/{pat}", src, rep, why) for t, p in zip(T.TASKS, _PARTS) for pat, src, rep, why in p.SOURCES]
