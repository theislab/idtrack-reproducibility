"""The steps of the task `proteomes` (gathered by `crossmodal/steps.py`).

The trials' files are taken into the store by the helper `proteomes.trials` (not a step: a reproduction takes them from
the deposited store, `IDTRACK_REPRO_RAW_MIRROR`). The connected experiment's store holds the target release's
translations, UniProt's current entries of human and mouse and UniSave's responses it fetched: read where they lie.
"""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa")
CONNECTED = ("connected:fetch", "connected:fetch_uniprot_homo_sapiens", "connected:fetch_uniprot_mus_musculus")
UNIPROT = ("truth/_shared/uniprot", "truth/homo_sapiens/uniprot", "truth/mus_musculus/uniprot",
           "truth/sus_scrofa/uniprot")
GENES = ("truth/homo_sapiens/gtf", "truth/mus_musculus/gtf", "truth/sus_scrofa/gtf")

STEPS = [
    Step("proteomes_fetch", ".proteomes.fetch", "ProteomeXchange's list of datasets; the deposits by the rule "
         "(their records, listings and protein-group tables by byte ranges); pig's translations and UniProt "
         "entries; UniSave's last versions of deleted leading entries",
         writes=("raw/proteomes/index.tsv", "tables/proteomes/deposits.tsv"),
         after=CONNECTED, fetches=True, from_store=True, reads=UNIPROT + GENES, memory_gb=1.5, hours=1,
         measured="the pilot of 2026-12-01: 19 min (the scan, 9 deposits, 404 UniSave entries), 0.7 GB; the "
                  "rehearsal at the target release (2026-12-05), mostly from the store: 5:34 and 5:16 minutes, "
                  "0.84 GB at most"),
    Step("proteomes_units", ".proteomes.units", "the protein groups of every table and their truth by the leading "
         "protein's sequence (DIAMOND)", args=("--threads", "8"), writes=("tables/proteomes/units.tsv.gz",),
         after=("proteomes_fetch",) + CONNECTED, cores=8, env="exp_connected", reads=UNIPROT + GENES, memory_gb=4,
         hours=0.5, measured="the pilot of 2026-12-01 (with routes): 1.7 GB, 13 min; a run of 6:46 minutes ended "
                             "under a limit of 3 GB, measured 2026-12-07"),
    Step("proteomes_routes", ".proteomes.routes", "the routes without IDTrack (any member) and the questions to "
         "IDTrack",
         writes=("routes/proteomes.tsv.gz", "queries/proteomes.tsv.gz"), after=("proteomes_units",),
         reads=UNIPROT + GENES + ("truth/homo_sapiens/core_xref", "truth/mus_musculus/core_xref",
                                  "truth/sus_scrofa/core_xref", "truth/homo_sapiens/ncbi", "truth/mus_musculus/ncbi",
                                  "truth/sus_scrofa/ncbi", "truth/homo_sapiens/hgnc", "truth/mus_musculus/mgi",
                                  "truth/sus_scrofa/vgnc"), memory_gb=4, hours=0.5,
         measured="the pilot of 2026-12-01 (with units): 1.7 GB, 13 min; a run of 6:24 minutes ended under a limit "
                  "of 3 GB, measured 2026-12-07"),
]

ENVIRONMENTS = {"exp_connected": "environments/exp_connected.yml"}

# The store's 1.00 GB and the derived files' 0.54 GB, as measured at the target release (2026-12-05).
DISK_GB = 1.55

SOURCES = [
    ("frame/*", "ProteomeXchange's list of every dataset", "stored", "the list grows and is revised"),
    ("px/*", "ProteomeXchange's record of a deposit", "stored", "a record is revised"),
    ("pride_listings/*", "the proteomics archive's folder listings (the trials' scan)", "stored", "the archive grows"),
    ("probe/*", "responses to probes of the archive's services", "stored", "a failure or answer of one day"),
    ("PXD*/*", "a deposit's files or members of its zip read by byte ranges", "exact", "a deposit's files are fixed"),
    ("mouse/PXD*/*", "a deposit's files read by the trials", "exact", "a deposit's files are fixed"),
    ("unisave/*", "UniSave's versions of an entry", "exact", "an entry's past versions are fixed"),
    ("uniprot/*", "UniProt's current entries of an organism", "stored", "UniProt's current release changes"),
    ("ensembl/*", "Ensembl's translations of a release and their CHECKSUMS", "exact", "an archived release"),
    ("*.failed-*", "a response that was not a 200, kept", "stored", "a failure of one day"),
]
