"""The steps of the integration experiment, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Cores, memory and time limits: the measured peak plus a quarter, and twice the measured
time, at least half an hour (`measured` names the run)."""
from idtrack_reproducibility.experiments.spine import Step

PANGLAO = "{experiments}/vocabularies/raw/panglaodb/PanglaoDB_markers_27_Mar_2020.tsv.gz"

STEPS = [
    Step("frame", ".frame", "the census's labelled human series, each one's tissue, the tissue and the order of trial",
         writes=("frame/series.tsv", "frame/tissues.tsv", "frame/order.tsv", "frame/choice.json"),
         after=("survey:census_overlap", "survey:census_labels", "survey:census_stated"), memory_gb=2, hours=0.5,
         measured="the pilot's run on the login node: 41 seconds, under 1 GB"),
    Step("fetch", ".fetch", "the chosen series' matrices and cell tables from GEO, accepted or refused in order",
         writes=("derived/accept/trials.tsv", "raw/INDEX.tsv"), after=("frame",), fetches=True, env="exp_integration",
         memory_gb=8, hours=4, measured="the pilot's jobs (idtrack_ms_integration_fetch)"),
    Step("datasets", ".datasets", "each dataset's features, labelled cells, seeded subsample and dating by overlap",
         writes=("derived/datasets/datasets.tsv", "derived/datasets/*/counts.npz"), after=("fetch",),
         env="exp_integration", memory_gb=40, hours=2, force="--force",
         measured="the pilot's jobs (idtrack_ms_integration_datasets)"),
    Step("rows", ".rows", "the truth by Ensembl's record and the routes without IDTrack, per row",
         writes=("derived/rows/summary.json", "derived/rows/*.tsv.gz"), after=("datasets", "joins:updaters"),
         memory_gb=12, hours=1, reads=("truth/homo_sapiens/gtf", "truth/homo_sapiens/core"),
         measured="the pilot's jobs (idtrack_ms_integration_rows)"),
    Step("answers", ".answers", "IDTrack's harmonizer in one call over every dataset",
         args=("--graph", "{graph:homo_sapiens}", "--label", "{label}"),
         writes=("derived/answers/idtrack_{label}/meta.json", "derived/answers/idtrack_{label}/*.tsv.gz"),
         after=("datasets",), package=True, env="idtrack", memory_gb=8, hours=1,
         force="--force", measured="the pilot's jobs (idtrack_ms_integration_answers)"),
    Step("hvg", ".hvg", "the highly variable genes of the truth's feature space",
         writes=("derived/hvg.tsv",), after=("rows",), env="exp_integration", memory_gb=8, hours=0.5,
         measured="the pilot's jobs (idtrack_ms_integration_hvg)"),
    Step("space", ".space", "the feature space by route as datasets are added; pairs; what is among the lost",
         args=("--label", "{label}", "--markers", PANGLAO),
         writes=("scored_{label}/space.tsv", "scored_{label}/pairs.tsv", "scored_{label}/lost.tsv",
                 "scored_{label}/summary.json"),
         after=("rows", "answers", "hvg", "vocabularies:fetch"), package=True, memory_gb=4, hours=0.5,
         reads=("truth/homo_sapiens/gtf",), measured="the pilot's jobs (idtrack_ms_integration_space)"),
    Step("downstream", ".downstream", "the held-out labels predicted in three feature spaces, three seeds",
         args=("--label", "{label}"),
         writes=("scored_{label}/downstream.tsv", "scored_{label}/downstream_summary.json"),
         after=("rows", "answers"), package=True, env="exp_integration", cores=4, memory_gb=16, hours=6,
         measured="the pilot's jobs (idtrack_ms_integration_downstream)"),
]

# The headline tables: copied into results/experiments/integration/ by `idtrack-repro experiments publish`.
PUBLISH = ["frame/tissues.tsv", "frame/order.tsv", "derived/accept/trials.tsv", "derived/datasets/datasets.tsv",
           "scored_{label}/space.tsv", "scored_{label}/pairs.tsv", "scored_{label}/lost.tsv",
           "scored_{label}/summary.json", "scored_{label}/downstream.tsv", "scored_{label}/downstream_summary.json"]

ENVIRONMENTS = {"exp_integration": "environments/exp_integration.yml"}

# The store (raw/) and the derived tables, as measured.
DISK_GB = 20

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py).
SOURCES = [
    ("*", "NCBI GEO's supplementary files of the chosen series (ftp.ncbi.nlm.nih.gov/geo/)", "stored",
     "a series' supplementary files can be added or replaced by its submitters"),
]
