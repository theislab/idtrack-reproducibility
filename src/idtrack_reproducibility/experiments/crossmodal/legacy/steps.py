"""The steps of the task `legacy` (gathered by `crossmodal/steps.py`)."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ('homo_sapiens',)
_TODO = "not yet measured"

STEPS = [
    Step("legacy_fetch", ".legacy.fetch", "the task's inputs, once, into raw/legacy/", writes=("raw/legacy/index.tsv",),
         fetches=True, memory_gb=2, hours=1, measured=_TODO),
    Step("legacy_units", ".legacy.units", "the task's units and their truth", writes=("tables/legacy/units.tsv.gz",),
         after=("legacy_fetch",), memory_gb=4, hours=1, measured=_TODO),
    Step("legacy_routes", ".legacy.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/legacy.tsv.gz", "queries/legacy.tsv.gz"), after=("legacy_units",), memory_gb=4, hours=1,
         measured=_TODO),
]

SOURCES = []

DISK_GB = 0
