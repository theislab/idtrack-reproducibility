"""The steps of the task `proteomes` (gathered by `crossmodal/steps.py`)."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ('homo_sapiens', 'mus_musculus')
_TODO = "not yet measured"

STEPS = [
    Step("proteomes_fetch", ".proteomes.fetch", "the task's inputs, once, into raw/proteomes/", writes=("raw/proteomes/index.tsv",),
         fetches=True, memory_gb=2, hours=1, measured=_TODO),
    Step("proteomes_units", ".proteomes.units", "the task's units and their truth", writes=("tables/proteomes/units.tsv.gz",),
         after=("proteomes_fetch",), memory_gb=4, hours=1, measured=_TODO),
    Step("proteomes_routes", ".proteomes.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/proteomes.tsv.gz", "queries/proteomes.tsv.gz"), after=("proteomes_units",), memory_gb=4, hours=1,
         measured=_TODO),
]

SOURCES = []

DISK_GB = 0
