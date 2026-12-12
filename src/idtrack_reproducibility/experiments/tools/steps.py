"""The steps of the tools experiment, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Cores, memory and time limits: by the rule of docs/reproduce.md ("The steps"), at least the
measured peak plus a quarter and 2.5 times the longest complete run, at least half an hour (`measured` names the run and
its date)."""
from idtrack_reproducibility.experiments.spine import Step
from idtrack_reproducibility.experiments.tools import written as W
from idtrack_reproducibility.experiments.tools.common import REST_RELEASE

ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa")  # the pilot's organisms (`common.ORGANISMS`)
_G = ("families/g/raw/ensembl_rest", "families/g/queries")
G_SCORED = tuple((f"families/g/runs/idtrack/stated/{o}/run.json", "g",
                  "the families' stage of family G (`families.g.score --subjects all`, which scores every tool before "
                  "the subject `idtrack` and marks that folder `g` last)") for o in ORGANISMS)
"""Family G's scoring of IDTrack's answers, which `score` and `blocks` read with every tool's scored folder: of the
IDTrack the run installs and finished (`spine.Step.made_by_run`); G's scoring rewrites every tool's folder before the
subject `idtrack`, so the mark `g` on IDTrack's folder of this commit stands for the whole pass."""

STEPS = [
    Step("follow", ".follow", "Ensembl REST's archive/id followed to the end of every chain",
         writes=tuple(f"raw/ensembl_rest/{REST_RELEASE}/{o}/index.jsonl" for o in ORGANISMS), fetches=True,
         memory_gb=2.5, hours=0.5, reads=_G, measured="human 9 requests, mouse 7, pig 7, in 5 minutes (the pilot); a "
                                                    "run of 6 s ended under a limit of 2 GB, measured 2026-12-05"),
    Step("geneslator", ".geneslator", "Geneslator's databases of the record 2026.11 (its list and three organisms)",
         writes=tuple(f"raw/geneslator/2026.11/{d}.sqlite" for d in ("org.Hsapiens.db", "org.Mmusculus.db",
                                                                    "org.Sscrofa.db")) + ("raw/geneslator/2026.11/databases.json",),
         fetches=True, memory_gb=1.5, hours=0.5,
         measured="the store's index: 4 files, 708 MB, asked from 15:27:31 to 15:28:37 UTC (the pilot); a run of 0 s "
                  "ended under a limit of 1 GB, measured 2026-12-05 (the files are streamed)"),
    Step("idtrack_routes", ".idtrack_routes", "IDTrack's answers to the id lines, recorded links only and inferred",
         args=("--organism", "{organism}", "--clone", "{idtrack_source}", "--graph", "{graph}", "--label", "{label}"),
         organisms=ORGANISMS,
         writes=("runs/idtrack_{label}_inferred/{organism}/answers/shard_0_of_1.0.parquet",
                 "runs/idtrack_{label}_inferred/{organism}/answers/load_0_of_1.json",
                 "runs/idtrack_{label}_recorded/{organism}/answers/shard_0_of_1.0.parquet",
                 "runs/idtrack_{label}_recorded/{organism}/answers/load_0_of_1.json",
                 "runs/idtrack_{label}_graph/{organism}/repo"),
         package=True, env="idtrack", memory_gb=4, hours=0.5, reads=_G,
         measured="the three organisms in one run (2026-11-30): 6:14 minutes, 2.6 GB at most"),
    Step("score", ".score", "every route on the same lines, scored by the common scorer; the experiment's tables",
         args=("--idtrack-version", "{label}"),
         writes=tuple(f"tables/{t}.tsv" for t in W.TABLES) + ("tables/checks.json", "tables/score.sets.json",
                                                             "runs/*/*/outcomes.parquet")
         + tuple(f"tables/{t}_sealed.tsv" for t in W.TWINS),
         after=("follow", "idtrack_routes", "geneslator", "record:lineages"), package=True, memory_gb=9, hours=0.7,
         reads=_G + ("truth/homo_sapiens/core",), made_by_run=G_SCORED,
         measured="the three organisms in one run (2026-12-07): 10:06 minutes, 6.04 GiB at most (the process's "
                  "high-water mark; the limit is half as much again); the longest complete run 12:28 minutes, "
                  "measured 2026-12-07; with IDTrack's answer and its listing judged, 15:34 minutes and 6.57 GiB at "
                  "most (the process's high-water mark) over four runs, measured 2026-12-11"),
    Step("blocks", ".blocks", "every tool of family G by kind of question and block",
         writes=W.BLOCKS + ("tables/blocks.sets.json",), after=("follow", "record:lineages"),
         package=True,
         memory_gb=5, hours=1.1,
         reads=("families/g",), made_by_run=G_SCORED,
         measured="27:44 minutes, 3.1 GB at most (one run, 2026-11-30); the longest complete run 25:50 minutes, "
                  "measured 2026-12-05; with IDTrack's answer judged by the place rules, 14:35 minutes and 3.10 GiB "
                  "at most (the process's high-water mark) over four runs, measured 2026-12-11"),
    Step("equivalence", ".equivalence", "the service's records against the query its code runs on the stored dump",
         writes=("tables/equivalence.tsv",), after=("follow", "record:lineages"), memory_gb=5, hours=0.5,
         reads=_G, measured="a run of 32 s ended under a limit of 4 GB, measured 2026-12-07"),
    Step("repeat", ".repeat", "the cost of a repeat of the stored requests and the seeded tenth",
         writes=("tables/repeat_cost.tsv", "tables/repeat_cost_hosts.tsv", "repeat/sample_v1.tsv"), after=("follow",),
         kept=("repeat/sample_v1.tsv", "repeat/sample_v1.manifest.json"),
         memory_gb=2.5, hours=0.5,
         reads=("families/g/raw",), measured="a run of 27 s ended under a limit of 2 GB, measured 2026-12-07"),
]

# The cost of a repeat (`repeat_cost.tsv`, `repeat_cost_hosts.tsv`: seconds measured, wall hours) is written and not
# published: a cost of asking, not a number about the lines.
PUBLISH = [f"tables/{t}.tsv" for t in W.TABLES] + ["tables/checks.json", "tables/equivalence.tsv", "tables/blocks.tsv",
                                                  "tables/blocks_idtrack.tsv"]

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "runs/idtrack*/*/outcomes.parquet": "IDTrack's outcome on every line, by the common scorer",
    **{f"tables/{t}_sealed.tsv": f"the table {t} on the sealed half and both, IDTrack's routes and those compared"
       for t in W.TWINS},
    "tables/blocks_sealed.tsv": "every block's row on the sealed half and both, with IDTrack's columns",
    "tables/blocks_idtrack_sealed.tsv": "IDTrack on every line of family G by block, the sealed half and both",
}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("runs/idtrack*/*/outcomes.parquet",)

ENVIRONMENTS = {}

# The store of record (raw/ 0.71 GB) and the runs and tables (0.04 GB), as measured at the target release (2026-12-05).
DISK_GB = 0.75

SOURCES = [
    ("ensembl_rest/_versions/*", "Ensembl REST's version calls", "stored", "the service answers at its current release"),
    ("ensembl_rest/*", "Ensembl REST's archive/id, followed", "stored", "the service answers at its current release"),
    ("geneslator/*", "Geneslator's databases of the record 2026.11", "exact", "a versioned record"),
]
