"""The steps of the task `mutations` (gathered by `crossmodal/steps.py`)."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens",)
TRUTH = ("truth/homo_sapiens/ncbi", "truth/homo_sapiens/hgnc", "truth/homo_sapiens/gtf", "truth/homo_sapiens/core_xref",
         "truth/homo_sapiens/exons", "truth/homo_sapiens/chain")

STEPS = [
    Step("mutations_fetch", ".mutations.fetch", "the portal's study list and the chosen studies' mutation tables",
         writes=("raw/mutations/index.tsv", "raw/mutations/cbioportal_studies.json",
                 "raw/mutations/datahub/*/data_mutations.txt"),
         fetches=True, memory_gb=1.5, hours=1, measured="the pilot's fetch on the login node: 309 MB in about 15 "
                                                      "minutes; a run of 8 s ended under a limit of 1 GB, measured "
                                                      "2026-12-05"),
    Step("mutations_units", ".mutations.units", "one unit per study, symbol and gene id, with its truth by place",
         writes=("tables/mutations/units.tsv.gz", "tables/mutations/studies.tsv", "tables/mutations/dropped.tsv"),
         after=("mutations_fetch",), reads=TRUTH, memory_gb=1.5, hours=0.5,
         measured="the pilot of 2026-12-01 (with routes): 0.45 GB, 44 s; a run of 42 s ended under a limit of 1 GB, "
                  "measured 2026-12-07"),
    Step("mutations_routes", ".mutations.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/mutations.tsv.gz", "queries/mutations.tsv.gz"), after=("mutations_units",), reads=TRUTH,
         memory_gb=1.5, hours=0.5, measured="the pilot of 2026-12-01 (with units): 0.45 GB, 44 s; a run of 24 s ended "
                                          "under a limit of 1 GB, measured 2026-12-07"),
    Step("mutations_breakdown", ".mutations.breakdown", "the classes by what a row carries (an id, or a symbol only) "
         "and by the study's year", args=("{label}",), writes=("scores/{label}/mutations/breakdown.tsv",
                                                        "scores/{label}/mutations/breakdown_sealed.tsv"),
         after=("mutations_score", "mutations_units"), package=True, memory_gb=2, hours=0.5,
         measured="the pilot on the login node: under 2 GB, seconds"),
]

SOURCES = [
    ("*.failed-*", "responses that were not a 200, kept", "stored", "a failure of one day"),
    ("cbioportal_studies.json", "the cancer genomics portal's study service, every study's details", "stored",
     "a service's current answer: the list grows and its counts change"),
    ("datahub/*/data_mutations.txt", "the portal's data hub: a study's mutation table (or the pointer the hub serves "
     "where its large-file store lacks the table)", "stored", "the hub's files are curated and replaced in place"),
]

# The store's 0.33 GB and the derived files' 0.04 GB, as measured at the target release (2026-12-05).
DISK_GB = 0.4

# the task's own headline tables, published beside the shared ones (crossmodal/steps.py)
PUBLISH = ["tables/mutations/studies.tsv", "scores/{label}/mutations/breakdown.tsv"]

# IDTrack's outcomes on the sealed half of the fold (the sealed twins of the task's tables), gathered by
# `crossmodal/steps.py` into the experiment's `SEALED`: unpublished until the fold is opened.
SEALED = {"scores/{label}/mutations/breakdown_sealed.tsv": "`mutations`: IDTrack's classes by what a row carries "
          "and by year, on the sealed half and on both"}
