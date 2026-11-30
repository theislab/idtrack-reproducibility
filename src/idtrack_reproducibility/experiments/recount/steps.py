"""The recount experiment's steps, declared in order: what each runs, writes, waits for and costs (`STEPS`).

    python -m idtrack_reproducibility.experiments.recount.steps [--step <name>] [--organism O] [--library L]

prints every concrete command of the run, one per line, in an order that respects `after` (each command of a step
fans out over the libraries, assemblies, releases or pairs its `over` names). Every number of the experiment's report
is made by one of these steps from the store; `run.py` holds the functions, `__main__.py` the command line.

Each step: `name`; `module` (what runs it: the command line `idtrack_reproducibility.experiments.recount`, or a file
run in another environment); `args` (its arguments, with `{library}`, `{assembly}`, `{organism}`, `{release}`, `{a}`,
`{b}` filled per item of `over`); `writes` (under the experiment's area of the data root); `after` (the steps it waits
for); `cores`, `memory_gb` (the measured peak of the pilot plus a quarter; for steps that scale with the reads, per
the pilot's 66.6 million reads), `hours` (the pilot's wall time, per 66.6 million reads where it scales);
`fetches` (whether it reads the network); `package` (whether it reads IDTrack); `organisms`; `over`.
"""
import argparse

from idtrack_reproducibility.experiments.recount import sources as S

CLI = "idtrack_reproducibility.experiments.recount"
RULES = ("exon50", "genebody50", "antisense_genebody50")  # every release: the experiment's rule and the read classes
MOLECULE_RULES = ("exon50", "genebody50")
ORGANISMS = ("homo_sapiens", "mus_musculus")

STEPS = [
    dict(name="barcodes", module=CLI, args="barcodes --cellranger <installed counting software>",
         writes="raw/vendor/barcodes/", after=[], cores=1, memory_gb=1, hours=0.01, fetches=False, package=False,
         organisms=ORGANISMS, over=[]),
    dict(name="fetch_organism", module=CLI, args="fetch --organism {organism}", writes="raw/ensembl/",
         after=[], cores=1, memory_gb=1, hours=0.5, fetches=True, package=False, organisms=ORGANISMS,
         over=["organism"]),
    dict(name="fetch_library", module=CLI, args="fetch --library {library}", writes="raw/vendor/",
         after=[], cores=1, memory_gb=1, hours=0.5, fetches=True, package=False, organisms=ORGANISMS,
         over=["library"]),
    dict(name="genes", module=CLI, args="genes --organism {organism} --release {release}", writes="genes/{assembly}/",
         after=["fetch_organism"], cores=1, memory_gb=4, hours=0.03, fetches=False, package=False,
         organisms=ORGANISMS, over=["organism", "release"]),
    dict(name="index", module=CLI, args="index --assembly {assembly} --threads 16", writes="reference/{assembly}/",
         after=["fetch_organism"], cores=16, memory_gb=38, hours=0.6, fetches=False, package=False,
         organisms=ORGANISMS, over=["assembly"]),
    dict(name="prepare", module=CLI, args="prepare --library {library} --threads 4", writes="reads/{library}/",
         after=["fetch_library", "barcodes"], cores=6, memory_gb=2, hours=0.16, fetches=False, package=False,
         organisms=ORGANISMS, over=["library"]),
    dict(name="align", module=CLI, args="align --library {library} --assembly {assembly} --threads 8",
         writes="align/{library}/{assembly}/", after=["index", "prepare", "genes"], cores=8, memory_gb=45,
         hours=0.3, fetches=False, package=False, organisms=ORGANISMS, over=["library", "assembly"]),
    dict(name="assign", module=CLI, args="assign --library {library} --release {release} --rule {rule} --threads 8",
         writes="assign/{library}/{assembly}/{rule}/{release}.parquet", after=["align"], cores=8, memory_gb=5,
         hours=0.04, fetches=False, package=False, organisms=ORGANISMS, over=["library", "release", "rule"]),
    dict(name="classes", module=CLI, args="classes --library {library} --release {release}",
         writes="assign/{library}/{assembly}/classes/{release}.parquet", after=["assign"], cores=1, memory_gb=6,
         hours=0.02, fetches=False, package=False, organisms=ORGANISMS, over=["library", "release"]),
    dict(name="molecules", module=CLI, args="molecules --library {library} --release {release} --rule {rule}",
         writes="molecules/{library}/{assembly}/{rule}/{release}.parquet", after=["assign"], cores=1, memory_gb=12,
         hours=0.03, fetches=False, package=False, organisms=ORGANISMS, over=["library", "release", "molecule_rule"]),
    dict(name="names", module=CLI, args="names --organism {organism} --a {a} --b {b}",
         writes="routes/{organism}/{a}_{b}/a_genes.tsv", after=["genes"], cores=1, memory_gb=2, hours=0.01,
         fetches=False, package=False, organisms=ORGANISMS, over=["organism", "pair"]),
    dict(name="updaters", module="updaters.R (environments/g_r.yml)",
         args="Rscript updaters.R <routes>/{organism}/{a}_{b} {species}", writes="routes/{organism}/{a}_{b}/updaters/",
         after=["names"], cores=1, memory_gb=2, hours=0.02, fetches=False, package=False, organisms=ORGANISMS,
         over=["organism", "pair"]),
    dict(name="routes", module=CLI, args="routes --organism {organism} --a {a} --b {b}",
         writes="routes/{organism}/{a}_{b}/", after=["updaters"], cores=1, memory_gb=6, hours=0.08, fetches=False,
         package=False, organisms=ORGANISMS, over=["organism", "pair"]),
    dict(name="idtrack", module="idtrack_answers.py (a tree's environment, IDTrack on the path)",
         args="python idtrack_answers.py <graph of {organism}> <routes>/{organism}/{a}_{b} {a} {b} <label>",
         writes="routes/{organism}/{a}_{b}/idtrack*_<label>.tsv", after=["names"], cores=2, memory_gb=3, hours=0.05,
         fetches=False, package=True, organisms=ORGANISMS, over=["organism", "pair"]),
    dict(name="truth", module=CLI, args="truth --library {library} --a {a} --b {b} --rule {rule}",
         writes="truth/{library}/{rule}/{a}_{b}/", after=["molecules"], cores=1, memory_gb=8, hours=0.02,
         fetches=False, package=False, organisms=ORGANISMS, over=["library", "pair", "molecule_rule"]),
    dict(name="score", module=CLI, args="score --library {library} --a {a} --b {b} --rule {rule}",
         writes="truth/{library}/{rule}/{a}_{b}/scores.tsv", after=["truth", "routes", "idtrack"], cores=1,
         memory_gb=8, hours=0.03, fetches=False, package=False, organisms=ORGANISMS,
         over=["library", "pair", "molecule_rule"]),
    dict(name="vendor", module=CLI, args="vendor --library {library}", writes="vendor/{library}.json",
         after=["molecules"], cores=1, memory_gb=14, hours=0.1, fetches=False, package=False, organisms=ORGANISMS,
         over=["library"]),
    dict(name="cost", module=CLI, args="cost --library {library}", writes="costs/{library}.tsv",
         after=["score"], cores=1, memory_gb=1, hours=0.01, fetches=False, package=False, organisms=ORGANISMS,
         over=["library"]),
    dict(name="tables", module=CLI, args="tables", writes="tables/", after=["score", "vendor", "cost"], cores=1,
         memory_gb=8, hours=0.2, fetches=False, package=False, organisms=ORGANISMS, over=[]),
    dict(name="manifest", module=CLI, args="manifest",
         writes="src/idtrack_reproducibility/experiments/recount/fetched.tsv (the repository's manifest of the store)",
         after=["fetch_organism", "fetch_library", "barcodes"], cores=1, memory_gb=1, hours=0.3, fetches=False,
         package=False, organisms=ORGANISMS, over=[]),
]


def items(step, organism=None, library=None):
    """The fills of a step's arguments, one per command."""
    out = [dict()]
    libs = [x for x, v in S.LIBRARIES.items() if (organism is None or v["organism"] == organism)
            and (library is None or x == library)]
    orgs = [o for o in ORGANISMS if organism is None or o == organism]
    for key in step["over"]:
        nxt = []
        for f in out:
            if key == "organism":
                nxt += [dict(f, organism=o) for o in orgs]
            elif key == "library":
                nxt += [dict(f, library=x, organism=S.LIBRARIES[x]["organism"]) for x in libs]
            elif key == "assembly":
                os_ = [f["organism"]] if "organism" in f else orgs
                nxt += [dict(f, assembly=a, organism=o) for o in os_ for a in S.assemblies(o)]
            elif key == "release":
                o = f["organism"]
                rs = [r for a in S.assemblies(o) for r in S.RELEASES[(o, a)]]
                nxt += [dict(f, release=r, assembly=S.assembly_of(o, r)) for r in rs]
            elif key == "rule":
                nxt += [dict(f, rule=r) for r in RULES]
            elif key == "molecule_rule":
                nxt += [dict(f, rule=r) for r in MOLECULE_RULES]
            elif key == "pair":
                nxt += [dict(f, a=a, b=b) for a, b in S.pairs(f["organism"])]
        out = nxt
    for f in out:
        f["species"] = {"homo_sapiens": "Hs", "mus_musculus": "Mm"}.get(f.get("organism"), "")
    return out


def commands(step, organism=None, library=None):
    return [step["args"].format(**f) for f in items(step, organism, library)]


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.recount.steps")
    ap.add_argument("--step")
    ap.add_argument("--organism")
    ap.add_argument("--library")
    a = ap.parse_args(argv)
    for st in STEPS:
        if a.step and st["name"] != a.step:
            continue
        for c in commands(st, a.organism, a.library):
            print(f"{st['name']}\t{c}")


if __name__ == "__main__":
    main()
