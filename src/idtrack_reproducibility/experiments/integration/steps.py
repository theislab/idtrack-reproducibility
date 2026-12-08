"""The steps of the integration experiment, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Memory and time limits from a measured run (`measured` names it), by the rule of
docs/reproduce.md ("The steps"): at least the peak plus a quarter, rounded up (twice the level at which a run was killed
for its memory), and at least 2.5 times the longest complete run; a fetch step measured on stored files adds what a real
fetch takes."""
from idtrack_reproducibility.experiments.spine import Step

DATES = ("families/d/inputs/ensembl_releases.tsv", "families/d/inputs/ensembl_gtf_dates.tsv")
"""Ensembl's release dates (the data root's family D inputs), which `rows` reads
(`record.history.History`)."""
PANGLAO = "{experiments}/vocabularies/raw/panglaodb/PanglaoDB_markers_27_Mar_2020.tsv.gz"

STEPS = [
    Step("frame", ".frame", "the census's labelled human series, each one's tissue, the tissue and the order of trial",
         writes=("frame/series.tsv", "frame/tissues.tsv", "frame/order.tsv", "frame/choice.json"),
         after=("survey:census_overlap", "survey:census_labels", "survey:census_stated"), memory_gb=1.5, hours=0.5,
         measured="measured 2026-12-06 (Ensembl 116): 1:08 minutes, 0.68 GiB at most; exact peak 0.866 GB, the "
                  "largest resident set of one process, in a run of 1:08 minutes, measured 2026-12-08"),
    Step("fetch", ".fetch", "the chosen series' matrices and cell tables from GEO, accepted or refused in order",
         writes=("derived/accept/trials.tsv", "raw/INDEX.tsv"), after=("frame",), fetches=True, env="exp_integration",
         kept=("derived/accept/*.json",),
         memory_gb=2.5, hours=5.5,
         measured="measured 2026-12-06: 4:41 minutes and 1.08 GiB with every file in the store; 2026-12-03: 3:22 "
                  "hours with every file fetched; the store's 25.5 GB came over four runs; a run of 4:41 minutes "
                  "ended under a limit of 2 GB, measured 2026-12-06"),
    Step("datasets", ".datasets", "each dataset's features, labelled cells, seeded subsample and dating by overlap",
         writes=("derived/datasets/datasets.tsv", "derived/datasets/*/counts.npz"), after=("fetch",),
         env="exp_integration", memory_gb=3, hours=0.5, force="--force",
         measured="measured 2026-12-06 (Ensembl 116): 2:41 minutes, 1.69 GiB at most"),
    Step("rows", ".rows", "the truth by Ensembl's record and the routes without IDTrack, per row",
         writes=("derived/rows/summary.json", "derived/rows/*.tsv.gz"), after=("datasets", "joins:updaters"),
         memory_gb=6, hours=0.5, reads=("truth/homo_sapiens/gtf", "truth/homo_sapiens/core") + DATES,
         measured="measured 2026-12-06 (Ensembl 116): 2:08 minutes, 4.71 GiB at most"),
    Step("answers", ".answers", "IDTrack's harmonizer in one call over every dataset",
         args=("--graph", "{graph:homo_sapiens}", "--label", "{label}"),
         writes=("derived/answers/idtrack_{label}/meta.json", "derived/answers/idtrack_{label}/*.tsv.gz"),
         after=("datasets",), package=True, env="idtrack", memory_gb=16, hours=1.1,
         force="--force",
         measured="measured 2026-12-06 (IDTrack 0.2.0, Ensembl 116): 23:09 minutes, 6.95 GiB sampled at most; a run "
                  "at 8 GB was killed for memory after 21:13 minutes, so the peak lies above it: twice that; the "
                  "longest complete run 25:54 minutes, measured 2026-12-07"),
    Step("answers_names", ".answers", "IDTrack's harmonizer over every dataset's names alone, each at its names' dating",
         args=("--graph", "{graph:homo_sapiens}", "--label", "{label}", "--features", "names", "--release", "names"),
         writes=("derived/answers/idtrack_names_{label}/meta.json", "derived/answers/idtrack_names_{label}/*.tsv.gz"),
         after=("datasets",), package=True, env="idtrack", memory_gb=16, hours=1.2, force="--force",
         measured="measured 2026-12-06 (IDTrack 0.2.0, Ensembl 116): 25:34 minutes, 6.85 GiB sampled at most; a run "
                  "at 8 GB was killed for memory after 24:23 minutes, so the peak lies above it: twice that; the "
                  "longest complete run 27:24 minutes, measured 2026-12-07"),
    Step("answers_names_selfdated", ".answers",
         "IDTrack's harmonizer over every dataset's names alone, each dated by the harmonizer from its own features",
         args=("--graph", "{graph:homo_sapiens}", "--label", "{label}", "--features", "names", "--release", "infer"),
         writes=("derived/answers/idtrack_names_selfdated_{label}/meta.json",
                 "derived/answers/idtrack_names_selfdated_{label}/*.tsv.gz"),
         after=("datasets",), package=True, env="idtrack", memory_gb=16, hours=1.5, force="--force",
         measured="measured 2026-12-06 (IDTrack 0.2.0, Ensembl 116): 24:29 minutes, 7.73 GiB sampled at most; a run "
                  "at 8 GB was killed for memory after 27:15 minutes, so the peak lies above it: twice that; the "
                  "longest complete run 34:10 minutes, measured 2026-12-07"),
    Step("hvg", ".hvg", "the highly variable genes of the truth's feature space",
         writes=("derived/hvg.tsv",), after=("rows",), env="exp_integration", memory_gb=8, hours=0.5,
         measured="measured 2026-12-06 (Ensembl 116): 47 seconds, 3.82 GiB sampled at most; runs at 2 and 4 GB were "
                  "killed for memory, so the peak lies above 4 GB: twice that"),
    Step("space", ".space", "the feature space by route as datasets are added; pairs; what is among the lost",
         args=("--label", "{label}", "--markers", PANGLAO),
         writes=("scored_{label}/space.tsv", "scored_{label}/pairs.tsv", "scored_{label}/lost.tsv",
                 "scored_{label}/summary.json", "scored_{label}/wrong_keys.tsv"),
         after=("rows", "answers", "answers_names", "answers_names_selfdated", "hvg", "vocabularies:fetch"), package=True, memory_gb=2, hours=0.9,
         reads=("truth/homo_sapiens/gtf",),
         measured="measured 2026-12-06 (IDTrack 0.2.0, Ensembl 116): 18:12 minutes, 1.47 GiB at most (seven routes); "
                  "the longest complete run 20:44 minutes, measured 2026-12-07"),
    Step("downstream", ".downstream", "the held-out labels predicted in three feature spaces, three seeds",
         args=("--label", "{label}"),
         writes=("scored_{label}/downstream.tsv", "scored_{label}/downstream_summary.json",
                 "scored_{label}/downstream_runs.tsv"),
         after=("rows", "answers"), package=True, env="exp_integration", force="--force", cores=4, memory_gb=9,
         hours=9.5,
         measured="measured 2026-12-06 (IDTrack 0.2.0, Ensembl 116): 3:42:37 hours on 4 cores, 5.99 GiB at most (108 "
                  "runs); exact peak 6.89 GB, the largest resident set of one process, in a run of 2:12:51 hours, "
                  "measured 2026-12-07"),
]

# The headline tables: copied into results/experiments/integration/ by `idtrack-repro experiments publish`.
PUBLISH = ["frame/tissues.tsv", "frame/order.tsv", "derived/accept/trials.tsv", "derived/datasets/datasets.tsv",
           "scored_{label}/space.tsv", "scored_{label}/pairs.tsv", "scored_{label}/lost.tsv",
           "scored_{label}/summary.json", "scored_{label}/wrong_keys.tsv", "scored_{label}/downstream.tsv", "scored_{label}/downstream_summary.json"]

ENVIRONMENTS = {"exp_integration": "environments/exp_integration.yml"}

# The store (raw/ 25.6 GB: the twelve accepted series' files and those of the 21 refused that were fetched before
# their refusal) and the derived tables (under 1 GB), as measured.
DISK_GB = 27

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py).
SOURCES = [
    ("*", "NCBI GEO's supplementary files of the chosen series (ftp.ncbi.nlm.nih.gov/geo/)", "stored",
     "a series' supplementary files can be added or replaced by its submitters"),
]
