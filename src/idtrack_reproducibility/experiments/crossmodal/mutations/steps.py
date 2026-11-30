"""The steps of the task `mutations` (gathered by `crossmodal/steps.py`)."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ('homo_sapiens',)
_TODO = "not yet measured"

STEPS = [
    Step("mutations_fetch", ".mutations.fetch", "the task's inputs, once, into raw/mutations/", writes=("raw/mutations/index.tsv",),
         fetches=True, memory_gb=2, hours=1, measured=_TODO),
    Step("mutations_units", ".mutations.units", "the task's units and their truth", writes=("tables/mutations/units.tsv.gz",),
         after=("mutations_fetch",), memory_gb=4, hours=1, measured=_TODO),
    Step("mutations_routes", ".mutations.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/mutations.tsv.gz", "queries/mutations.tsv.gz"), after=("mutations_units",), memory_gb=4, hours=1,
         measured=_TODO),
]

SOURCES = []

DISK_GB = 0
