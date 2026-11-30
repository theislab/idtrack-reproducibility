"""The steps of the experiment uc_lists, in order (docs/experiments/uc_lists.md, "How to run").

Each step: `name`; `module` (run as `python -m <module> <args>`); `args` (placeholders: `<data>` the experiment's data
root, `<survey>` the survey's area of the benchmarks' data root, `<truth>` its truth folder, `<authority>` the
authority experiment's raw store, `<graph_<organism>>` a released graph of IDTrack, `<version>` IDTrack's version);
`writes` (under `<data>/experiments/uc_lists/`); `after` (the steps it reads); `cores`, `memory_gb` and `hours` (as
measured on the pilot, rounded up); `fetches` (whether it uses the network); `package` (whether IDTrack runs: such a
step runs in IDTrack's environment and is made again when IDTrack changes); `organisms`.
"""

_P = "idtrack_reproducibility.experiments.uc_lists."
_BOTH = ["homo_sapiens", "mus_musculus"]

STEPS = [
    dict(name="import", module=_P + "store", args=["import", "--data", "<data>", "--from", "<SOURCES.tsv> ..."],
         writes=["raw/"], after=[], cores=1, memory_gb=1, hours=0.1, fetches=False, package=False, organisms=_BOTH),
    dict(name="fetch", module=_P + "store", args=["fetch", "--data", "<data>", "<address> ..."], writes=["raw/"],
         after=[], cores=1, memory_gb=1, hours=0.2, fetches=True, package=False, organisms=_BOTH),
    dict(name="tables_human", module=_P + "tables", args=["--truth", "<truth>", "--data", "<data>", "--organism",
                                                          "homo_sapiens"],
         writes=["derived/tables/homo_sapiens/"], after=[], cores=1, memory_gb=3, hours=0.1, fetches=False,
         package=False, organisms=["homo_sapiens"]),
    dict(name="tables_mouse", module=_P + "tables", args=["--truth", "<truth>", "--data", "<data>", "--organism",
                                                          "mus_musculus"],
         writes=["derived/tables/mus_musculus/"], after=[], cores=1, memory_gb=3, hours=0.1, fetches=False,
         package=False, organisms=["mus_musculus"]),
    dict(name="frame", module=_P + "frame", args=["--survey", "<survey>", "--data", "<data>"],
         writes=["derived/frame/"], after=[], cores=1, memory_gb=2, hours=1.0, fetches=False, package=False,
         organisms=_BOTH),
    dict(name="vendor", module=_P + "vendor", args=["--data", "<data>"], writes=["derived/vendor/", "derived/frame/rows/"],
         after=["import"], cores=1, memory_gb=2, hours=0.1, fetches=False, package=False, organisms=_BOTH),
    dict(name="reference", module=_P + "reference", args=["--data", "<data>"], writes=["derived/reference/"],
         after=["frame", "vendor", "tables_human", "tables_mouse"], cores=1, memory_gb=4, hours=0.5, fetches=False,
         package=False, organisms=_BOTH),
    dict(name="routes", module=_P + "routes", args=["--data", "<data>", "--truth", "<truth>", "--authority",
                                                    "<authority>", "--survey", "<survey>"],
         writes=["derived/routes/"], after=["reference"], cores=1, memory_gb=12, hours=1.0, fetches=False,
         package=False, organisms=_BOTH),
    dict(name="answers_human", module=_P + "answers", args=["--data", "<data>", "--organism", "homo_sapiens", "--graph",
                                                            "<graph_homo_sapiens>"],
         writes=["derived/answers/idtrack_<version>/"], after=["reference"], cores=1, memory_gb=6, hours=2.0,
         fetches=False, package=True, organisms=["homo_sapiens"]),
    dict(name="answers_mouse", module=_P + "answers", args=["--data", "<data>", "--organism", "mus_musculus", "--graph",
                                                            "<graph_mus_musculus>"],
         writes=["derived/answers/idtrack_<version>/"], after=["reference"], cores=1, memory_gb=5, hours=2.0,
         fetches=False, package=True, organisms=["mus_musculus"]),
    dict(name="score", module=_P + "score", args=["--data", "<data>", "--version", "<version>"],
         writes=["derived/scores/"], after=["routes", "answers_human", "answers_mouse"], cores=1, memory_gb=4,
         hours=0.3, fetches=False, package=False, organisms=_BOTH),
]
