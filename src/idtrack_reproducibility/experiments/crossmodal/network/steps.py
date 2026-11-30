"""The steps of the task `network` (gathered by `crossmodal/steps.py`)."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ('homo_sapiens', 'mus_musculus')
_TODO = "not yet measured"

STEPS = [
    Step("network_fetch", ".network.fetch", "the task's inputs, once, into raw/network/", writes=("raw/network/index.tsv",),
         fetches=True, memory_gb=2, hours=1, measured=_TODO),
    Step("network_units", ".network.units", "the task's units and their truth", writes=("tables/network/units.tsv.gz",),
         after=("network_fetch",), memory_gb=4, hours=1, measured=_TODO),
    Step("network_routes", ".network.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/network.tsv.gz", "queries/network.tsv.gz"), after=("network_units",), memory_gb=4, hours=1,
         measured=_TODO),
]

SOURCES = []

DISK_GB = 0
