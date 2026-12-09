"""The steps of the task `legacy` (gathered by `crossmodal/steps.py`).

The harmonized matrices of ACC, KIRC, LUAD and COAD and GENCODE 36's gene map are read from the `uc_lncrna`
experiment's store (its steps `cohorts` and `imports`); TGCT's is fetched here."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens",)
TRUTH = ("truth/homo_sapiens/ncbi", "truth/homo_sapiens/hgnc", "truth/homo_sapiens/core_xref",
         "truth/homo_sapiens/gtf")
_UNITS = "the pilot of 2026-12-01 (units and routes together): 7.9 GB, 14.5 minutes"

STEPS = [
    Step("legacy_fetch", ".legacy.fetch", "the cohorts' legacy matrices and the harmonized matrices `uc_lncrna` lacks",
         writes=("raw/legacy/index.tsv", "raw/legacy/firehose/*.tar.gz", "raw/legacy/xena/TCGA-TGCT.star_fpkm.tsv.gz"),
         after=("uc_lncrna:cohorts",), fetches=True, memory_gb=1.5, hours=0.5,
         measured="the pilot's fetch on the login node: 131 MB in a few minutes; a run of 10 s ended under a limit "
                  "of 1 GB, measured 2026-12-05"),
    Step("legacy_units", ".legacy.units", "the legacy rows and their truth by the data, cohort by cohort",
         writes=("tables/legacy/units.tsv.gz", "tables/legacy/instrument.tsv", "tables/legacy/truth_*.tsv.gz",
                 "tables/legacy/expressed_*.txt"),
         after=("legacy_fetch", "uc_lncrna:imports"), reads=TRUTH, memory_gb=13, hours=0.7,
         measured="the rehearsal at the target release (2026-12-05), two runs: 14:42 and 14:40 minutes, 8.21 GB at "
                  "most; a run of 14:42 minutes ended under a limit of 10 GB, measured 2026-12-07; the longest "
                  "complete run 15:38 minutes, measured 2026-12-07"),
    Step("legacy_routes", ".legacy.routes", "the routes without IDTrack, why NCBI's record stops, and the "
         "questions to IDTrack",
         writes=("routes/legacy.tsv.gz", "queries/legacy.tsv.gz", "tables/legacy/ncbi_stops.tsv"),
         after=("legacy_units", "uc_lncrna:imports"),
         reads=TRUTH, memory_gb=10, hours=0.5, measured=_UNITS),
    Step("legacy_cases", ".legacy.cases", "the correlation of each named case with the gene each route reads it to",
         args=("{label}",), writes=("scores/{label}/legacy/cases_rho.tsv",),
         after=("legacy_score", "uc_lncrna:imports"), package=True, memory_gb=1, hours=0.5,
         measured="a run on a complete pass's stored inputs at the target release (2026-12-10): 18 s, 0.73 GB"),
    Step("legacy_biotype", ".legacy.biotype", "the rows only IDTrack or only the coalesced route answers, by biotype",
         args=("{label}",), writes=("scores/{label}/legacy/graph_only_biotype.tsv",
                                    "scores/{label}/legacy/graph_only_biotype_sealed.tsv"),
         after=("legacy_score",), package=True, reads=("truth/homo_sapiens/gtf",), memory_gb=1, hours=0.5,
         measured="the pilot of 2026-12-01 (with the score): under 3 GB, seconds"),
]

SOURCES = [
    ("*.failed-*", "responses that were not a 200, kept", "stored", "a failure of one day"),
    ("firehose/*_listing.html", "the Broad GDAC Firehose run's listing of a cohort", "exact", "an archived run"),
    ("firehose/*.tar.gz*", "the Broad GDAC Firehose run of 2016-01-28: a cohort's legacy RSEM genes, normalized, and "
     "its md5", "exact", "an archived run's file"),
    ("xena/*", "UCSC Xena's GDC hub", "stored", "the hub may rebuild a matrix at the same address"),
]

# The store's 0.19 GB and the derived files' 0.63 GB (the per-cohort truths), as measured at the target release
# (2026-12-05).
DISK_GB = 0.85

# the task's own headline tables, published beside the shared ones (crossmodal/steps.py)
PUBLISH = ["tables/legacy/instrument.tsv", "tables/legacy/ncbi_stops.tsv",
           "scores/{label}/legacy/graph_only_biotype.tsv"]

# IDTrack's outcomes on the sealed half of the fold (the sealed twins of the task's tables), gathered by
# `crossmodal/steps.py` into the experiment's `SEALED`: unpublished until the fold is opened.
SEALED = {"scores/{label}/legacy/graph_only_biotype_sealed.tsv": "`legacy`: the rows only IDTrack or only the "
          "coalesced route answers by biotype, on the sealed half and on both"}
