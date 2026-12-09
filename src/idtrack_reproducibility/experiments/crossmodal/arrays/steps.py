"""The steps of the task `arrays` (gathered by `crossmodal/steps.py`).

`arrays_fetch` reads the probe packages' data with base R (`{rscript}`); it also fetches the target release's
transcripts, which the task `guides` reads. Limits: by the rule of docs/reproduce.md ("The steps"), at least the
measured peak memory plus a quarter and 2.5 times the longest complete run (at least half an hour).
"""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens", "mus_musculus")
_TRUTH = tuple(f"truth/{o}/{p}" for o in ORGANISMS for p in ("gtf", "ncbi", "core_xref")) + (
    "truth/homo_sapiens/hgnc", "truth/mus_musculus/mgi")
_FETCH = "the login node, 2026-12-01: 75 s with the R export of the probe packages; under 2 GB"
_MATCH = (("the rehearsal at the target release (2026-12-05), one run per organism: human 15:17 minutes, 5.82 GB at "
           "most; mouse 10:38 minutes, 4.50 GB; the longest complete run 16:31 minutes, measured 2026-12-05"))

STEPS = [
    Step("arrays_fetch", ".arrays.fetch", "GEO's platform records, the platforms chosen by the rule, their annotation "
         "files and probe sequences, the target release's transcripts", args=("--rscript", "{rscript}"),
         writes=("raw/arrays/index.tsv", "tables/arrays/probes_*.tsv.gz"), fetches=True,
         from_store=True, memory_gb=4, hours=0.5,
         measured=_FETCH),
    Step("arrays_platforms", ".arrays.platforms", "the platforms in the rule's order with the samples GEO lists for "
         "each, from the stored platform records, and the day they were fetched",
         writes=("tables/arrays/platforms.tsv",), after=("arrays_fetch",), memory_gb=1, hours=0.5,
         measured="a run on a complete pass's stored inputs at the target release (2026-12-10): 17 s, 0.51 GB"),
    Step("arrays_match", ".arrays.match", "each platform's probes matched exactly against the target's transcripts",
         args=("{organism}",), writes=("tables/arrays/hits_*.tsv.gz",), after=("arrays_fetch",),
         organisms=ORGANISMS, force="--force", memory_gb=7.5, hours=0.7, measured=_MATCH),
    Step("arrays_units", ".arrays.units", "the probe sets with one gene id, and their truth by the probes' sequences",
         writes=("tables/arrays/units.tsv.gz", "tables/arrays/kinds.tsv"), after=("arrays_match",), memory_gb=4,
         hours=0.5, reads=_TRUTH, measured="the login node, 2026-12-01: 43 s, 2.26 GB; a run of 49 s ended under a "
                                           "limit of 3 GB, measured 2026-12-07"),
    Step("arrays_probesets", ".arrays.probesets", "Ensembl's mapping of each platform's probe sets to its genes at "
         "the target release (BioMart), where Ensembl maps the platform: the route that reads the row's own key",
         writes=("tables/arrays/ensembl_probesets.tsv.gz", "tables/arrays/ensembl_probesets_platforms.tsv"),
         after=("arrays_units",), fetches=True, reads=("truth/homo_sapiens/gtf", "truth/mus_musculus/gtf"),
         memory_gb=2, hours=0.5, measured="the login node, 2026-12-01: about a minute, under 1 GB"),
    Step("arrays_routes", ".arrays.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/arrays.tsv.gz", "queries/arrays.tsv.gz"), after=("arrays_units", "arrays_probesets"), memory_gb=2, hours=0.5,
         reads=_TRUTH, measured="the login node, 2026-12-01: 32 s, 1.12 GB"),
]

# (pattern under raw/arrays/, source, reproducible, why): the first that matches
SOURCES = [
    ("ensembl_probesets/*", "Ensembl's BioMart of a release (its archive site): the gene id and a platform's probe-set "
     "attribute", "exact", "an archived release's mapping"),
    ("geo/platforms_*.csv", "GEO's platform browser: a challenge page returned instead of a table, kept", "stored",
     "a refusal of one day"),
    ("geo/esearch_*", "GEO's platform records (E-utilities esearch)", "stored", "the archive grows"),
    ("geo/esummary_*", "GEO's platform records (E-utilities esummary: samples per platform)", "stored",
     "the archive grows"),
    ("geo/*/*.annot.gz", "GEO's annotation file of a platform", "stored", "replaced at the same address"),
    ("geo/*/*_table.txt", "GEO's platform table (SOFT text)", "stored", "a service's answer of a day"),
    ("bioconductor/PACKAGES", "Bioconductor's list of annotation packages", "stored", "the list changes"),
    ("bioconductor/*.tar.gz", "a Bioconductor probe package's source", "exact", "a versioned package file"),
    ("ensembl/*", "Ensembl's cDNA and ncRNA FASTA files of a release and their CHECKSUMS", "exact",
     "an archived release"),
    ("*", "a failed or refused response, kept", "stored", "a failure of one day"),
]

# The store's 0.48 GB, the target release's probe sets 0.40 GB and the derived files' 0.13 GB, as measured at the target
# release (2026-12-05).
DISK_GB = 1.05

# the task's own headline tables, published beside the shared ones (crossmodal/steps.py)
PUBLISH = ["tables/arrays/kinds.tsv", "tables/arrays/platforms.tsv"]
