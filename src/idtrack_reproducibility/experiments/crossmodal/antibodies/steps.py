"""The steps of the task `antibodies` (gathered by `crossmodal/steps.py`)."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ('homo_sapiens',)
_TODO = "not yet measured"

STEPS = [
    Step("antibodies_fetch", ".antibodies.fetch", "the task's inputs, once, into raw/antibodies/", writes=("raw/antibodies/index.tsv",),
         fetches=True, memory_gb=2, hours=1, measured=_TODO),
    Step("antibodies_units", ".antibodies.units", "the task's units and their truth", writes=("tables/antibodies/units.tsv.gz",),
         after=("antibodies_fetch",), memory_gb=4, hours=1, measured=_TODO),
    Step("antibodies_routes", ".antibodies.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/antibodies.tsv.gz", "queries/antibodies.tsv.gz"), after=("antibodies_units",), memory_gb=4, hours=1,
         measured=_TODO),
]

SOURCES = []

DISK_GB = 0
