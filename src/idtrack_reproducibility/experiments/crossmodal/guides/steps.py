"""The steps of the task `guides` (gathered by `crossmodal/steps.py`)."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ('homo_sapiens', 'mus_musculus')
_TODO = "not yet measured"

STEPS = [
    Step("guides_fetch", ".guides.fetch", "the task's inputs, once, into raw/guides/", writes=("raw/guides/index.tsv",),
         fetches=True, memory_gb=2, hours=1, measured=_TODO),
    Step("guides_units", ".guides.units", "the task's units and their truth", writes=("tables/guides/units.tsv.gz",),
         after=("guides_fetch",), memory_gb=4, hours=1, measured=_TODO),
    Step("guides_routes", ".guides.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/guides.tsv.gz", "queries/guides.tsv.gz"), after=("guides_units",), memory_gb=4, hours=1,
         measured=_TODO),
]

SOURCES = []

DISK_GB = 0
