"""The steps of the experiment, in order, for a runner or a reader (docs/experiments/uc_gwas.md, "How to run").

Each step: `name`, `module` (run as `python -m <module> <args>`), `args`, `writes` (under the store), `after` (the
steps it reads), `cores`, `memory_gb` (the measured peak plus a quarter, rounded up), `hours` (a generous wall time),
`fetches` (whether it asks the network), `package` (whether it runs IDTrack: such a step runs in IDTrack's
environment, with `--graph <the human graph of 115>`), `organisms`.
"""
M = "idtrack_reproducibility.experiments.uc_gwas"
HUMAN = ("homo_sapiens",)


def step(name, module, args=(), writes=(), after=(), cores=1, memory_gb=2, hours=0.25, fetches=False, package=False):
    return dict(name=name, module=f"{M}.{module}", args=list(args), writes=list(writes), after=list(after), cores=cores,
                memory_gb=memory_gb, hours=hours, fetches=fetches, package=package, organisms=list(HUMAN))


STEPS = [
    step("fetch", "fetch", writes=["raw/"], fetches=True),
    step("units", "units", writes=["tables/units.tsv.gz", "tables/papers.tsv.gz", "tables/units_counts.tsv"]),
    step("routes", "routes", writes=["routes/answers.tsv.gz"], after=["units"], memory_gb=7, hours=0.5),
    step("answers", "answers", args=["--graph", "<graph>", "--version", "<version>"],
         writes=["answers/<version>/answers.tsv.gz", "answers/<version>/self_dating.tsv.gz",
                 "answers/<version>/manifest.json"], after=["units"], memory_gb=4, hours=0.5, package=True),
    step("score", "score", args=["--version", "<version>"],
         writes=["scores/<version>/lines.tsv.gz", "scores/<version>/rates.tsv", "scores/<version>/paired.tsv",
                 "scores/<version>/years.tsv", "scores/<version>/chance.tsv", "scores/<version>/papers.tsv",
                 "scores/<version>/tiers.tsv"], after=["routes", "answers"], memory_gb=3, hours=0.25),
    step("examples", "examples", args=["--version", "<version>"], writes=["scores/<version>/examples.tsv"],
         after=["score"]),
    step("enrich", "enrich", args=["--version", "<version>"], writes=["scores/<version>/enrich/"], after=["score"],
         memory_gb=4, hours=0.5),
    step("control_routes", "control", args=["routes"], writes=["control/rows.tsv.gz"], after=["fetch"], memory_gb=4,
         hours=0.5),
    step("control_answers", "control", args=["answers", "--graph", "<graph>", "--version", "<version>"],
         writes=["answers/<version>/control.tsv.gz"], after=["control_routes"], memory_gb=4, hours=0.25, package=True),
    step("control_score", "control", args=["score", "--version", "<version>"], writes=["scores/<version>/control.tsv"],
         after=["control_answers"]),
    step("report", "report", args=["--version", "<version>"], writes=["scores/<version>/summary.txt"],
         after=["score", "examples", "enrich", "control_score"]),
]
