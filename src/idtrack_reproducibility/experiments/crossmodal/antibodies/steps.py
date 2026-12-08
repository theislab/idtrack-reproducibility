"""The steps of the task `antibodies` (gathered by `crossmodal/steps.py`).

Measured on the pilot's runs (2026-12-01): `fetch` takes the trial's files in (seconds), `units` 6 s and `routes` under
a minute on the login node; `check` as its `measured` states; IDTrack's answers for the task (the shared `answers`)
took 34 s and 1.1 GB.
"""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens",)
TRUTH = ("truth/homo_sapiens/gtf", "truth/homo_sapiens/ncbi", "truth/homo_sapiens/hgnc", "truth/homo_sapiens/uniprot")
_LOGIN = "the pilot's run on the login node (2026-12-01): under a minute and 2 GB"

STEPS = [
    Step("antibodies_fetch", ".antibodies.fetch", "the panel's table, feature lists, metadata, the leading parts of "
         "its count matrices; UniProt's CD list",
         writes=("raw/antibodies/index.tsv", "raw/antibodies/hao2021/GSE164378_Antibody_HTO_info.xlsx",
                 "raw/antibodies/uniprot/cdlist.txt"), fetches=True, memory_gb=1.5, hours=0.5, measured=_LOGIN
                                                                                                      + "; a run of "
                                                                                                        "6 s ended "
                                                                                                        "under a "
                                                                                                        "limit of 1 "
                                                                                                        "GB, "
                                                                                                        "measured "
                                                                                                        "2026-12-05"),
    Step("antibodies_units", ".antibodies.units", "the antibodies, the authors' genes checked against the curated "
         "CD lists", writes=("tables/antibodies/units.tsv.gz",), after=("antibodies_fetch",), memory_gb=4,
         hours=0.5, reads=TRUTH, measured=_LOGIN
                                          + "; a run of 28 s ended under a limit of 3 GB, measured 2026-12-07"),
    Step("antibodies_check", ".antibodies.check", "the instrument: each tag against its truth gene's RNA in the same "
         "cells", writes=("tables/antibodies/check.tsv", "tables/antibodies/check_summary.tsv"),
         after=("antibodies_units",), memory_gb=6.5, hours=0.5, reads=("truth/homo_sapiens/gtf",),
         measured="the pilot of 2026-12-01: 62 s, 3.56 GB; a run of 1:10 minutes ended under a limit of 5 GB, "
                  "measured 2026-12-07"),
    Step("antibodies_routes", ".antibodies.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/antibodies.tsv.gz", "queries/antibodies.tsv.gz"), after=("antibodies_units",), memory_gb=4,
         hours=0.5, reads=TRUTH, measured=_LOGIN
                                          + "; a run of 11 s ended under a limit of 3 GB, measured 2026-12-07"),
]

SOURCES = [
    ("*.failed-*", "a response that was not a 200, kept", "stored", "a failure of one day"),
    ("hao2021/*.first*MB", "the leading bytes of the study's count matrices (a byte range of GEO's file)", "exact",
     "a byte range of an archived supplementary file"),
    ("hao2021/*", "the study's supplementary files in GEO (GSE164378)", "exact", "archived supplementary files"),
    ("uniprot/cdlist.txt", "UniProt's list of CD designations (current release)", "stored",
     "the current release's file is replaced at the same address"),
]

# The store's 0.19 GB; the task's derived files are under 1 MB, as measured at the target release (2026-12-05).
DISK_GB = 0.2

# the task's own headline tables, published beside the shared ones (crossmodal/steps.py)
PUBLISH = ["tables/antibodies/check_summary.tsv"]
