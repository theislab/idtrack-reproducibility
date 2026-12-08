"""The steps of the task `pqtl` (gathered by `crossmodal/steps.py`)."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens",)
TRUTH = ("truth/_shared/uniprot", "truth/homo_sapiens/uniprot", "truth/homo_sapiens/gtf")

STEPS = [
    Step("pqtl_fetch", ".pqtl.fetch", "the study's supplementary tables", writes=("raw/pqtl/index.tsv",),
         fetches=True, memory_gb=1.5, hours=0.5, measured="the pilot: seconds, under 1 GB; a run of 6 s ended under a "
                                                        "limit of 1 GB, measured 2026-12-05"),
    Step("pqtl_units", ".pqtl.units", "the rows of one target and their truth by the target's sequence",
         writes=("tables/pqtl/units.tsv.gz", "tables/pqtl/rows.tsv.gz"),
         after=("pqtl_fetch", "connected:fetch", "connected:fetch_uniprot_homo_sapiens", "proteomes_fetch"),
         env="exp_connected", reads=TRUTH, memory_gb=5, hours=0.5,
         measured="the pilot on the login node: 2 minutes; a run of 2:26 minutes ended under a limit of 4 GB, "
                  "measured 2026-12-07"),
    Step("pqtl_routes", ".pqtl.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/pqtl.tsv.gz", "queries/pqtl.tsv.gz"), after=("pqtl_units",),
         reads=TRUTH + ("truth/homo_sapiens/core_xref", "truth/homo_sapiens/hgnc"), memory_gb=4, hours=0.5,
         measured="the pilot on the login node: 3 minutes"),
    Step("pqtl_calls", ".pqtl.calls", "the cis and trans calls by each route against the truth's call",
         args=("{label}",), writes=("scores/{label}/pqtl/calls.tsv", "scores/{label}/pqtl/calls_sealed.tsv"),
         after=("pqtl_score",), package=True,
         reads=("truth/homo_sapiens/gtf",), memory_gb=2, hours=0.5, measured="the pilot on the login node: 1 minute"),
]

# The store's 3 MB and the derived files' 0.27 GB (DIAMOND's database of the target), as measured at the target release
# (2026-12-05).
DISK_GB = 0.3

SOURCES = [
    ("papers/*", "the study's article page and supplementary tables", "exact", "a published supplement"),
]

# the task's own headline tables, published beside the shared ones (crossmodal/steps.py)
PUBLISH = ["scores/{label}/pqtl/calls.tsv"]

# IDTrack's outcomes on the sealed half of the fold (the sealed twins of the task's tables), gathered by
# `crossmodal/steps.py` into the experiment's `SEALED`: unpublished until the fold is opened.
SEALED = {"scores/{label}/pqtl/calls_sealed.tsv": "`pqtl`: IDTrack's cis and trans calls on the sealed half and on "
          "both"}
