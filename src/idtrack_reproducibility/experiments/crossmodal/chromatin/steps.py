"""The steps of the task `chromatin` (gathered by `crossmodal/steps.py`)."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ('homo_sapiens', 'mus_musculus')
_TODO = "not yet measured"

STEPS = [
    Step("chromatin_fetch", ".chromatin.fetch", "the task's inputs, once, into raw/chromatin/", writes=("raw/chromatin/index.tsv",),
         fetches=True, memory_gb=2, hours=1, measured=_TODO),
    Step("chromatin_units", ".chromatin.units", "the task's units and their truth", writes=("tables/chromatin/units.tsv.gz",),
         after=("chromatin_fetch",), memory_gb=4, hours=1, measured=_TODO),
    Step("chromatin_routes", ".chromatin.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/chromatin.tsv.gz", "queries/chromatin.tsv.gz"), after=("chromatin_units",), memory_gb=4, hours=1,
         measured=_TODO),
]

SOURCES = []

DISK_GB = 0
