"""The steps of the task `network` (gathered by `crossmodal/steps.py`)."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis")
CONNECTED = ("connected:fetch",)
GENES = tuple(f"truth/{o}/gtf" for o in ORGANISMS)

STEPS = [
    Step("network_fetch", ".network.fetch", "the network's protein tables of every version and organism served; "
         "the target release's translations of pig and the macaques", writes=("raw/network/index.tsv",
                                                                       "tables/network/tables.tsv"),
         fetches=True, from_store=True, memory_gb=1.5, hours=0.5,
         measured="the pilot of 2026-12-01: 0.1 GB, 2 min; a run of 15 s ended under a limit of 1 GB, measured "
                  "2026-12-05"),
    Step("network_units", ".network.units", "the proteins of every table and their truth by the network's sequences "
         "(DIAMOND)", args=("--threads", "8"), writes=("tables/network/units.tsv.gz",),
         after=("network_fetch",) + CONNECTED, cores=8, env="exp_connected",
         reads=GENES + tuple(f"truth/{o}/core" for o in ORGANISMS), memory_gb=2.5, hours=0.5,
         measured="the pilot of 2026-12-01 (with routes): 1.6 GB, 4 min; a run of 3:08 minutes ended under a limit "
                  "of 2 GB, measured 2026-12-07"),
    Step("network_routes", ".network.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/network.tsv.gz", "queries/network.tsv.gz"), after=("network_units",),
         reads=GENES, memory_gb=2.5, hours=0.5,
         measured="the rehearsal at the target release (2026-12-05), two runs: 3:01 and 3:02 minutes, 1.67 GB at "
                  "most"),
    Step("network_dating", ".network.dating", "the release IDTrack finds for each table, checked sequence for "
         "sequence against that release's translations", args=("{label}",),
         writes=("scores/{label}/network/dating.tsv", "scores/{label}/network/dating_sealed.tsv"),
         after=("answers", "network_units"), fetches=True,
         package=True, memory_gb=7.5, hours=0.5,
         measured="the pilot of 2026-12-01 (score, dating and edges in one run): 4.5 GB, 10 min; a run of 43 s ended "
                  "under a limit of 6 GB, measured 2026-12-06"),
    Step("network_edges", ".network.edges", "the links of score 700 or more kept by each route",
         args=("{label}",), writes=("scores/{label}/network/edges.tsv", "scores/{label}/network/edges_sealed.tsv"),
         after=("network_score",), package=True,
         memory_gb=6, hours=0.5,
         measured="the pilot of 2026-12-01 (score, dating and edges in one run): 4.5 GB, 10 min; with the interval "
                  "over protein units 6:48 minutes, 2.38 GB (a run on stored inputs, 2026-12-10)"),
]

ENVIRONMENTS = {"exp_connected": "environments/exp_connected.yml"}

# The store's 1.97 GB and the derived files' 0.72 GB (DIAMOND's databases 0.59 GB), as measured at the target release
# (2026-12-05).
DISK_GB = 2.7

SOURCES = [
    ("frame/*", "the network's download listings", "stored", "the listing changes"),
    ("string/*", "the network's protein tables of a version", "exact", "a version's files are fixed"),
    ("ensembl/*", "Ensembl's translations of a release and their CHECKSUMS", "exact", "an archived release"),
    ("*.failed-*", "a response that was not a 200, kept", "stored", "a failure of one day"),
]

# the task's own headline tables, published beside the shared ones (crossmodal/steps.py)
PUBLISH = ["scores/{label}/network/dating.tsv", "scores/{label}/network/edges.tsv"]

# IDTrack's outcomes on the sealed half of the fold (the sealed twins of the task's tables), gathered by
# `crossmodal/steps.py` into the experiment's `SEALED`: unpublished until the fold is opened.
SEALED = {"scores/{label}/network/edges_sealed.tsv": "`network`: the links IDTrack's readings keep, on the sealed "
          "half and on both",
          "scores/{label}/network/dating_sealed.tsv": "`network`: each table's dating checked sequence for sequence "
          "on the sealed half and on both"}
