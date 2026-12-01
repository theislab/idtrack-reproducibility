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
# the scoring of the legacy task reads its judge's per-cohort truths (the compatible genes of every row, as text): the
# spine's run (job 44140558) was killed at 6 GB, the task's own measured run peaked at 2.7 GB with the earlier
# scoring; 16 GB until a run measures it
_SCORE_GB = {"legacy": 16}

STEPS = [s for p in _PARTS for s in p.STEPS] + [
    Step("answers", ".answers", "IDTrack's answers to every task's questions: undated, dated by the table, recorded "
         "links only", args=("{organism}", "{graph}", "{label}"),
         writes=tuple(f"answers/{{label}}/{t}__{x}{{organism}}.{e}" for t in T.TASKS
                      for x, e in (("", "tsv.gz"), ("dating_", "tsv"), ("manifest_", "json"))), after=_ROUTES, organisms=_ORGANISMS,
         package=True, env="idtrack", memory_gb=8, hours=1, measured="not yet measured"),
] + [
    Step(f"{t}_score", ".score", f"every route's verdict per unit of the task `{t}`, its rates, paired differences, "
         "the graph's own contribution, withdrawn identifiers, denominator and named cases", args=("{label}", t),
         writes=tuple(f"scores/{{label}}/{t}/{f}" for f in (
             "lines.tsv.gz", "rates.tsv", "paired.tsv", "graph_only.tsv", "coalesced_only.tsv",
             "graph_only_summary.tsv", "withdrawn.tsv", "denominator.tsv", "cases.tsv", "panel.tsv")),
         after=("answers", f"{t}_routes", f"{t}_units"), package=True, memory_gb=_SCORE_GB.get(t, 6), hours=0.5,
         measured="the pilot's runs of 2026-12-01 (job idtrack_ms_crossmodal_network_score 44139547, the largest: 10 min, "
         "4.5 GB; the others under 5 min and 3 GB)")
    for t in T.TASKS
] + [
    Step("report", ".report", "the tables a reader sees, per task and across tasks", args=("{label}",),
         writes=("scores/{label}/summary.txt", "scores/{label}/rates.tsv", "scores/{label}/paired.tsv",
                 "scores/{label}/graph_only_summary.tsv", "scores/{label}/withdrawn.tsv",
                 "scores/{label}/denominator.tsv", "scores/{label}/cases.tsv", "scores/{label}/dating.tsv",
                 "scores/{label}/panel.tsv"),
         after=tuple(f"{t}_score" for t in T.TASKS), package=True, memory_gb=2, hours=0.5,
         measured="not yet measured"),
]

PUBLISH = ["scores/{label}/summary.txt", "scores/{label}/rates.tsv", "scores/{label}/paired.tsv",
           "scores/{label}/graph_only_summary.tsv", "scores/{label}/withdrawn.tsv", "scores/{label}/denominator.tsv",
           "scores/{label}/cases.tsv", "scores/{label}/dating.tsv", "scores/{label}/panel.tsv"] + [
    x for p in _PARTS for x in getattr(p, "PUBLISH", [])]

# modules with a `__main__` that no step runs: the store's import of a file fetched before, and the proteomes'
# import of the trials' fetched files with their recorded addresses, times and checksums
HELPERS = {"store": "by hand: a file fetched before taken into the store (`store import`)",
           "proteomes.trials": "by hand, once: the earlier trials' fetched files of the protein tasks taken into the store"}

ENVIRONMENTS = {k: v for p in _PARTS for k, v in getattr(p, "ENVIRONMENTS", {}).items()}

DISK_GB = round(sum(p.DISK_GB for p in _PARTS), 2)

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py); each task's
# patterns are under its folder `raw/<task>/`.
SOURCES = [(f"{t}/{pat}", src, rep, why) for t, p in zip(T.TASKS, _PARTS) for pat, src, rep, why in p.SOURCES]
