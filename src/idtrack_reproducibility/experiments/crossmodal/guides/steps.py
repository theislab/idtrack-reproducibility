"""The steps of the task `guides` (gathered by `crossmodal/steps.py`).

The dependency map's guide table is the `connected` experiment's (`connected:fetch_support`); the target release's
transcripts are the task `arrays`' (`arrays_fetch`). Limits: by the rule of docs/reproduce.md ("The steps"), at least
the measured peak memory plus a quarter and 2.5 times the longest complete run (at least half an hour).
"""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens", "mus_musculus")
_TRUTH = tuple(f"truth/{o}/{p}" for o in ORGANISMS for p in ("gtf", "ncbi", "core_xref")) + (
    "truth/homo_sapiens/hgnc", "truth/mus_musculus/mgi")
_MATCH = (("the rehearsal at the target release (2026-12-05), two runs per organism: human 14:22 and 17:03 minutes, "
           "above 5 GB at most (a run limited to 5 GB ran out of memory; the runs that ended sampled 4.75 GB); mouse "
           "7:41 and 8:25 minutes, 4.17 GB; a run of 15:45 minutes ended under a limit of 7 GB, measured 2026-12-07"))

def owned(organism):
    """What a unit of `guides_match` owns (`Step.owns`): the organism's libraries (`libraries.ORGANISM`)."""
    from idtrack_reproducibility.experiments.crossmodal.guides import libraries as LB
    return {"library": tuple(lib for lib, o in LB.ORGANISM.items() if o == organism)}


STEPS = [
    Step("guides_fetch", ".guides.fetch", "the literature counts of the rule, the libraries' pages and files",
         writes=("raw/guides/index.tsv",), fetches=True, memory_gb=2.5, hours=0.5,
         measured="the login node, 2026-12-01: seconds, under 1 GB; a run of 7 s ended under a limit of 2 GB, "
                  "measured 2026-12-05"),
    Step("guides_match", ".guides.match", "each library's guides matched exactly against the target's transcripts",
         args=("{organism}",), writes=("tables/guides/guides_{library}.tsv.gz", "tables/guides/hits_{library}.tsv.gz"),
         owns=owned,
         after=("guides_fetch", "arrays_fetch", "connected:fetch_support"), organisms=ORGANISMS, force="--force",
         memory_gb=9, hours=0.8, measured=_MATCH),
    Step("guides_units", ".guides.units", "the libraries' gene labels and their truth by the guides' sequences",
         writes=("tables/guides/units.tsv.gz", "tables/guides/kinds.tsv"), after=("guides_match",), memory_gb=2.5,
         hours=0.5, reads=_TRUTH, measured="the login node, 2026-12-01: 22 s, 0.99 GB; a run of 27 s ended under a "
                                           "limit of 2 GB, measured 2026-12-07"),
    Step("guides_routes", ".guides.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/guides.tsv.gz", "queries/guides.tsv.gz"), after=("guides_units",), memory_gb=2.5, hours=0.5,
         reads=_TRUTH, measured="the login node, 2026-12-01: 26 s, 1.08 GB; a run of 52 s ended under a limit of 2 "
                                "GB, measured 2026-12-07"),
]

# (pattern under raw/guides/, source, reproducible, why): the first that matches
SOURCES = [
    ("epmc/*", "Europe PMC's article counts of the library families", "stored", "the literature grows"),
    ("addgene/*", "the plasmid repository's library pages", "stored", "a page of a day"),
    ("libraries/*", "a library's file as the repository serves it", "exact", "a file at a fixed address"),
    ("*", "a failed or refused response, kept", "stored", "a failure of one day"),
]

# The store's 0.03 GB and the derived files' 0.06 GB, as measured at the target release (2026-12-05).
DISK_GB = 0.2

# the task's own headline tables, published beside the shared ones (crossmodal/steps.py)
PUBLISH = ["tables/guides/kinds.tsv"]
