"""The steps of the task `pqtl` (gathered by `crossmodal/steps.py`)."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ('homo_sapiens',)
_TODO = "not yet measured"

STEPS = [
    Step("pqtl_fetch", ".pqtl.fetch", "the task's inputs, once, into raw/pqtl/", writes=("raw/pqtl/index.tsv",),
         fetches=True, memory_gb=2, hours=1, measured=_TODO),
    Step("pqtl_units", ".pqtl.units", "the task's units and their truth", writes=("tables/pqtl/units.tsv.gz",),
         after=("pqtl_fetch",), memory_gb=4, hours=1, measured=_TODO),
    Step("pqtl_routes", ".pqtl.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/pqtl.tsv.gz", "queries/pqtl.tsv.gz"), after=("pqtl_units",), memory_gb=4, hours=1,
         measured=_TODO),
]

SOURCES = []

DISK_GB = 0
