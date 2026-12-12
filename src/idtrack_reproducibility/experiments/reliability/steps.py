"""The steps of the reliability experiment, its published tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). It fetches nothing: it asks IDTrack's tree for the units of the contests experiment's reference
(the same label) and judges its answers by the truths other experiments stored. Cores, memory and time limits: by the
rule of docs/reproduce.md ("The steps"), at least the measured peak plus a quarter and 2.5 times the longest complete
run, at least half an hour."""
from idtrack_reproducibility.experiments.recount import units as RC
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens", "mus_musculus", "macaca_fascicularis", "macaca_mulatta", "sus_scrofa")
MOLECULES = "{experiments}/recount/truth"
EXPRESSION = "{experiments}/expression_twice/score/truth.tsv"
_EVERY = tuple(x for o in ORGANISMS for x in ("--organism", o))
TABLES = ("reach", "reliability", "reliability_by_kind")
_TWINS = tuple(f"{{label}}/tables/{t}_sealed.tsv" for t in TABLES)

STEPS = [
    Step("answers", ".engine_answers", "the tree's answer for every unit of the contests' reference, with what decided it",
         args=("--organism", "{organism}", "--graph", "{graph}", "--label", "{label}", "--reference-label", "{label}",
               "--molecules", MOLECULES, "--expression", EXPRESSION, "--idtrack-path", "{idtrack_path}"),
         writes=("{label}/answers/{organism}.tsv.gz", "{label}/answers/{organism}.json"), organisms=ORGANISMS,
         after=("contests:reference", *RC.units_of("truth", experiment=True)), reads=("experiments/recount/truth",),
         package=True, env="idtrack",
         cores=1, memory_gb=12, hours=1,
         measured="human 17:45 and 9.1 GB at most; a run limited to 6 GB ran out of memory (both 2026-12-02)"),
    Step("tables", ".tables", "the reach of each kind of statement and the reliability of each class of answer",
         args=("--label", "{label}", "--reference-label", "{label}") + _EVERY + (
             "--sequence", "{experiments}/sequence/products/full", "--committees",
             "{experiments}/authority_record/tables", "--molecules", MOLECULES, "--expression", EXPRESSION),
         writes=tuple(f"{{label}}/tables/{t}.tsv" for t in TABLES) + _TWINS,
         after=("answers", "sequence:evaluate", "authority_record:ensembl_ids", "expression_twice:score",
                *RC.units_of("truth", experiment=True)),
         reads=("experiments/recount/truth",) + tuple(f"truth/{o}/{x}" for o in ORGANISMS for x in ("gtf", "exceptions")),
         package=True, cores=1, memory_gb=32, hours=1,
         measured="a run limited to 12 GB ran out of memory (2026-12-02)"),
]

PUBLISH = [f"{{label}}/tables/{t}.tsv" for t in TABLES]

# IDTrack's outcomes on the sealed half and both, written by the steps and read by no published table until the fold is
# opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "{label}/tables/reach_sealed.tsv": "the reach of each kind of statement on the sealed half and both",
    "{label}/tables/reliability_sealed.tsv": "the reliability of each class of answer on the sealed half and both",
    "{label}/tables/reliability_by_kind_sealed.tsv": "the same by what decided the answer",
}

# Every sealed file of the experiment is a table that the opening publishes into the repository: none is a record
# kept in the data root (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ()

ENVIRONMENTS = {}

HELPERS = {}

# Nothing is fetched: no store.
SOURCES = []

DISK_GB = 0.5
