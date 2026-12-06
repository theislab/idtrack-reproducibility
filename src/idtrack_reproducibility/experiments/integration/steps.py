"""The steps of the integration experiment, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Cores, memory and time limits: the measured peak plus a quarter, and twice the measured
time, at least half an hour (`measured` names the run)."""
from idtrack_reproducibility.experiments.spine import Step

PANGLAO = "{experiments}/vocabularies/raw/panglaodb/PanglaoDB_markers_27_Mar_2020.tsv.gz"

STEPS = [
    Step("frame", ".frame", "the census's labelled human series, each one's tissue, the tissue and the order of trial",
         writes=("frame/series.tsv", "frame/tissues.tsv", "frame/order.tsv", "frame/choice.json"),
         after=("survey:census_overlap", "survey:census_labels", "survey:census_stated"), memory_gb=2, hours=0.5,
         measured="41 seconds and under 1 GB on the login node (the pilot)"),
    Step("fetch", ".fetch", "the chosen series' matrices and cell tables from GEO, accepted or refused in order",
         writes=("derived/accept/trials.tsv", "raw/INDEX.tsv"), after=("frame",), fetches=True, env="exp_integration",
         memory_gb=2, hours=2, measured="measured 2026-12-03: 12:46 minutes and 1.4 GB with most files in the "
         "store, 3:22 with all; the store's 25.5 GB came over four runs"),
    Step("datasets", ".datasets", "each dataset's features, labelled cells, seeded subsample and dating by overlap",
         writes=("derived/datasets/datasets.tsv", "derived/datasets/*/counts.npz"), after=("fetch",),
         env="exp_integration", memory_gb=2, hours=0.5, force="--force",
         measured="measured 2026-12-03: 2:58 minutes, 0.94 GB at most"),
    Step("rows", ".rows", "the truth by Ensembl's record and the routes without IDTrack, per row",
         writes=("derived/rows/summary.json", "derived/rows/*.tsv.gz"), after=("datasets", "joins:updaters"),
         memory_gb=6, hours=0.5, reads=("truth/homo_sapiens/gtf", "truth/homo_sapiens/core"),
         measured="measured 2026-12-03: 2:00 minutes, 4.5 GB at most"),
    Step("answers", ".answers", "IDTrack's harmonizer in one call over every dataset",
         args=("--graph", "{graph:homo_sapiens}", "--label", "{label}"),
         writes=("derived/answers/idtrack_{label}/meta.json", "derived/answers/idtrack_{label}/*.tsv.gz"),
         after=("datasets",), package=True, env="idtrack", memory_gb=5, hours=1,
         force="--force", measured="measured 2026-12-03: 16:05 minutes, 3.7 GB at most (IDTrack 0.1.3)"),
    Step("answers_names", ".answers", "IDTrack's harmonizer over every dataset's names alone, each at its names' dating",
         args=("--graph", "{graph:homo_sapiens}", "--label", "{label}", "--features", "names", "--release", "names"),
         writes=("derived/answers/idtrack_names_{label}/meta.json", "derived/answers/idtrack_names_{label}/*.tsv.gz"),
         after=("datasets",), package=True, env="idtrack", memory_gb=5, hours=0.5, force="--force",
         measured="measured 2026-12-03: 14:18 minutes, 3.8 GB at most (IDTrack 0.1.3)"),
    Step("answers_names_selfdated", ".answers",
         "IDTrack's harmonizer over every dataset's names alone, each dated by the harmonizer from its own features",
         args=("--graph", "{graph:homo_sapiens}", "--label", "{label}", "--features", "names", "--release", "infer"),
         writes=("derived/answers/idtrack_names_selfdated_{label}/meta.json",
                 "derived/answers/idtrack_names_selfdated_{label}/*.tsv.gz"),
         after=("datasets",), package=True, env="idtrack", memory_gb=5, hours=0.5, force="--force",
         measured="measured 2026-12-03 for the arm without a release: 13:57 minutes, 3.7 GB at most (IDTrack 0.1.3)"),
    Step("hvg", ".hvg", "the highly variable genes of the truth's feature space",
         writes=("derived/hvg.tsv",), after=("rows",), env="exp_integration", memory_gb=2, hours=0.5,
         measured="measured 2026-12-03: 1:19 minutes, 1.6 GB at most"),
    Step("space", ".space", "the feature space by route as datasets are added; pairs; what is among the lost",
         args=("--label", "{label}", "--markers", PANGLAO),
         writes=("scored_{label}/space.tsv", "scored_{label}/pairs.tsv", "scored_{label}/lost.tsv",
                 "scored_{label}/summary.json", "scored_{label}/wrong_keys.tsv"),
         after=("rows", "answers", "answers_names", "answers_names_selfdated", "hvg", "vocabularies:fetch"), package=True, memory_gb=2, hours=1,
         reads=("truth/homo_sapiens/gtf",),
         measured="measured 2026-12-03: 19:08 minutes, 1.5 GB at most (seven routes)"),
    Step("downstream", ".downstream", "the held-out labels predicted in three feature spaces, three seeds",
         args=("--label", "{label}"),
         writes=("scored_{label}/downstream.tsv", "scored_{label}/downstream_summary.json",
                 "scored_{label}/downstream_runs.tsv"),
         after=("rows", "answers"), package=True, env="exp_integration", force="--force", cores=4, memory_gb=8, hours=7,
         measured="measured 2026-12-03: 3:13 hours on 4 cores, 6.2 GB at most (108 runs)"),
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
