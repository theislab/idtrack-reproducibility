"""The steps of the tools experiment, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Cores, memory and time limits: the measured peak plus a quarter, and twice the measured
time, at least half an hour (`measured` names the run and its date)."""
from idtrack_reproducibility.experiments.spine import Step
from idtrack_reproducibility.experiments.tools.common import REST_RELEASE

ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa")  # the pilot's organisms (`common.ORGANISMS`)
_G = ("families/g/raw/ensembl_rest", "families/g/queries")
_TABLES = ("followed", "followed_by_distance", "followed_by_successor", "followed_by_region", "followed_by_tier",
           "paired", "readings", "tiers", "adds", "requests", "left_out")
# The tables of IDTrack's routes written for three halves, each with its sealed twin (`<table>_sealed.tsv`)
_TWINS = ("followed", "followed_by_distance", "followed_by_successor", "followed_by_region", "followed_by_tier",
          "paired", "tiers", "adds")

STEPS = [
    Step("follow", ".follow", "Ensembl REST's archive/id followed to the end of every chain",
         writes=tuple(f"raw/ensembl_rest/{REST_RELEASE}/{o}/index.jsonl" for o in ORGANISMS), fetches=True,
         memory_gb=2, hours=0.5, reads=_G, measured="human 9 requests, mouse 7, pig 7, in 5 minutes (the pilot)"),
    Step("geneslator", ".geneslator", "Geneslator's databases of the record 2026.11 (its list and three organisms)",
         writes=tuple(f"raw/geneslator/2026.11/{d}.sqlite" for d in ("org.Hsapiens.db", "org.Mmusculus.db",
                                                                    "org.Sscrofa.db")) + ("raw/geneslator/2026.11/databases.json",),
         fetches=True, memory_gb=1, hours=0.5,
         measured="the store's index: 4 files, 708 MB, asked from 15:27:31 to 15:28:37 UTC (the pilot); memory not "
                  "measured apart (the files are streamed)"),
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
         writes=tuple(f"tables/{t}.tsv" for t in _TABLES) + ("tables/checks.json", "tables/score.sets.json",
                                                             "runs/*/*/outcomes.parquet")
         + tuple(f"tables/{t}_sealed.tsv" for t in _TWINS),
         after=("follow", "idtrack_routes", "geneslator", "record:lineages"), package=True, memory_gb=9, hours=0.5,
         reads=_G + ("truth/homo_sapiens/core",),
         measured="9:36 minutes, 6.6 GB at most (one run, 2026-11-30)"),
    Step("blocks", ".blocks", "every tool of family G by kind of question and block",
         writes=("tables/blocks.tsv", "tables/blocks_idtrack.tsv", "tables/blocks_sealed.tsv",
                 "tables/blocks_idtrack_sealed.tsv", "tables/blocks.sets.json"), after=("follow", "record:lineages"),
         package=True,
         memory_gb=4, hours=1,
         reads=("families/g",), measured="27:44 minutes, 3.1 GB at most (one run, 2026-11-30)"),
    Step("equivalence", ".equivalence", "the service's records against the query its code runs on the stored dump",
         writes=("tables/equivalence.tsv",), after=("follow", "record:lineages"), memory_gb=4, hours=0.5,
         reads=_G, measured="not measured apart"),
    Step("repeat", ".repeat", "the cost of a repeat of the stored requests and the seeded tenth",
         writes=("tables/repeat_cost.tsv", "tables/repeat_cost_hosts.tsv", "repeat/sample_v1.tsv"), after=("follow",),
         memory_gb=2, hours=0.5,
         reads=("families/g/raw",), measured="not measured apart"),
]

# The cost of a repeat (`repeat_cost.tsv`, `repeat_cost_hosts.tsv`: seconds measured, wall hours) is written and not
# published: a cost of asking, not a number about the lines.
PUBLISH = [f"tables/{t}.tsv" for t in _TABLES] + ["tables/checks.json", "tables/equivalence.tsv", "tables/blocks.tsv",
                                                  "tables/blocks_idtrack.tsv"]

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "runs/idtrack*/*/outcomes.parquet": "IDTrack's outcome on every line, by the common scorer",
    **{f"tables/{t}_sealed.tsv": f"the table {t} on the sealed half and both, IDTrack's routes and those compared"
       for t in _TWINS},
    "tables/blocks_sealed.tsv": "every block's row on the sealed half and both, with IDTrack's columns",
    "tables/blocks_idtrack_sealed.tsv": "IDTrack on every line of family G by block, the sealed half and both",
}

ENVIRONMENTS = {}

# The store of record (raw/ 0.71 GB) and the runs and tables (0.04 GB), as measured at the target release (2026-12-05).
DISK_GB = 0.75

SOURCES = [
    ("ensembl_rest/_versions/*", "Ensembl REST's version calls", "stored", "the service answers at its current release"),
    ("ensembl_rest/*", "Ensembl REST's archive/id, followed", "stored", "the service answers at its current release"),
    ("geneslator/*", "Geneslator's databases of the record 2026.11", "exact", "a versioned record"),
]
