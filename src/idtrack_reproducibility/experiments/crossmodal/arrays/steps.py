"""The steps of the task `arrays` (gathered by `crossmodal/steps.py`)."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ('homo_sapiens', 'mus_musculus')
_TODO = "not yet measured"

STEPS = [
    Step("arrays_fetch", ".arrays.fetch", "the task's inputs, once, into raw/arrays/", writes=("raw/arrays/index.tsv",),
         fetches=True, memory_gb=2, hours=1, measured=_TODO),
    Step("arrays_units", ".arrays.units", "the task's units and their truth", writes=("tables/arrays/units.tsv.gz",),
         after=("arrays_fetch",), memory_gb=4, hours=1, measured=_TODO),
    Step("arrays_routes", ".arrays.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/arrays.tsv.gz", "queries/arrays.tsv.gz"), after=("arrays_units",), memory_gb=4, hours=1,
         measured=_TODO),
]

SOURCES = []

DISK_GB = 0
