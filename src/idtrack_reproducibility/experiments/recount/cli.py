"""`python -m idtrack_reproducibility.experiments.recount.cli <step>`: the steps of the recount experiment (`steps.py`
declares them for the spine; docs/experiments/recount.md, "Steps").

A step runs one item (a library, an assembly, a release, a pair) when the item's arguments are given, every item of
an organism when only `--organism` is, and every item of one library when `--organism` and `--library` are (each item
as its own process, so that each records its own cost): the forms the spine's units run. `--force` writes an item's
outputs again where they exist: it first removes what `forced` lists, the item's own files and what a later part
made from them and would keep (the reads with their barcodes, featureCounts' work folder left by a stopped run),
never a file another step declares.

    fetch      --organism O                     the organism's genomes and GTFs, then its libraries' files
    genes      --organism O [--release R]       the release's genes (regions, vendor filters), exons, transcripts
    index      --organism O [--assembly A]      the aligner's index of an assembly, pseudoautosomal copies masked
    prepare    --organism O [--library L]       the cDNA reads with their corrected barcode and molecular identifier
    align      --organism O [--library L --assembly A]   the library's alignment to an assembly
    assign     --organism O [--library L --release R --rule exon50]   each aligned read's genes (featureCounts)
    classes    --organism O [--library L --release R]   each read's class (exonic, intronic, antisense, intergenic)
    molecules  --organism O [--library L --release R --rule exon50]   each molecule's genes; the cells
    names      --organism O [--a 93 --b 115]    the genes of a with the names a matrix holds (the updaters' input)
    routes     --organism O [--a 93 --b 115]    the routes' answers that need no other environment
    truth      --organism O [--library L --a 93 --b 115 --rule exon50]   the truth table, the classes
    score      --organism O --label L [--library L --a 93 --b 115 --rule exon50]   every route scored
    vendor     --organism O [--library L]       the check against the vendor's files at the vendor's release
    cost       --organism O [--library L]       the costs of counting again against converting, as one table
    tables     --label L                        the report's tables from the scores of every library and pair

Each item writes only its own outputs, skips what is complete, and records its time, peak memory and bytes written in
`<experiment>/logs/<step>_<what>.json`. The symbol updaters' answers (`rtools.py`, R) and IDTrack's
(`idtrack_answers.py`, IDTrack's environment) are steps of their own; `score` reads them.
"""
import argparse
import json
import os
import resource
import sys
import time

from idtrack_reproducibility.experiments.recount import layout as LY
from idtrack_reproducibility.experiments.recount import sources as S


def _size(paths):
    n = 0
    for p in paths:
        if os.path.isfile(p):
            n += os.path.getsize(p)
        elif os.path.isdir(p):
            for dp, _, fs in os.walk(p):
                n += sum(os.path.getsize(os.path.join(dp, f)) for f in fs if not os.path.islink(os.path.join(dp, f)))
    return n


def measured(step, what, outputs, fn, threads=1):
    """Run fn(), then record wall seconds, peak memory (this process and its largest child) and bytes of outputs. A
    step whose outputs are all there already is complete: it is not run and its earlier record is kept."""
    if outputs and all(os.path.exists(p) for p in outputs) and os.path.exists(LY.path("logs", f"{step}_{what}.json")):
        print(f"{step} {what}: complete")
        return None
    t0 = time.time()
    result = fn()
    self_kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    child_kb = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    cpu = resource.getrusage(resource.RUSAGE_SELF)
    ch = resource.getrusage(resource.RUSAGE_CHILDREN)
    rec = dict(step=step, what=what, seconds=round(time.time() - t0, 1), threads=threads,
               cpu_seconds=round(cpu.ru_utime + cpu.ru_stime + ch.ru_utime + ch.ru_stime, 1),
               peak_gb_self=round(self_kb / 2**20, 2), peak_gb_largest_child=round(child_kb / 2**20, 2),
               bytes_written=_size(outputs), outputs=[os.path.relpath(p, LY.base()) for p in outputs],
               finished=time.strftime("%Y-%m-%d %H:%M:%S"), slurm_job=os.environ.get("SLURM_JOB_ID", ""))
    os.makedirs(LY.path("logs"), exist_ok=True)
    with open(LY.path("logs", f"{step}_{what}.json"), "w") as fh:
        json.dump(rec, fh, indent=1)
    print(json.dumps(rec))
    return result


def _lib(name):
    if name not in S.LIBRARIES:
        raise SystemExit(f"unknown library {name}: one of {sorted(S.LIBRARIES)}")
    return S.LIBRARIES[name]


RULES = ("exon50", "genebody50", "antisense_genebody50")  # every release: the experiment's rule and the read classes
MOLECULE_RULES = ("exon50", "genebody50")


def items(step, organism, library=None):
    """The items of a step for every library, assembly, release, rule or pair of an organism (of one library, where
    given: a unit of the steps run once per library)."""
    libs = [x for x, v in S.LIBRARIES.items() if v["organism"] == organism and library in (None, x)]
    rels = [r for asm in S.assemblies(organism) for r in S.RELEASES[(organism, asm)]]
    pairs = S.pairs(organism)
    if step == "fetch":
        return [[]]
    if step == "genes":
        return [["--release", str(r)] for r in rels]
    if step == "index":
        return [["--assembly", a] for a in S.assemblies(organism)]
    if step in ("prepare", "vendor", "cost"):
        return [["--library", x] for x in libs]
    if step == "align":
        return [["--library", x, "--assembly", a] for x in libs for a in S.assemblies(organism)]
    if step == "assign":
        return [["--library", x, "--release", str(r), "--rule", u] for x in libs for r in rels for u in RULES]
    if step == "classes":
        return [["--library", x, "--release", str(r)] for x in libs for r in rels]
    if step == "molecules":
        return [["--library", x, "--release", str(r), "--rule", u] for x in libs for r in rels for u in MOLECULE_RULES]
    if step in ("names", "routes"):
        return [["--a", str(a), "--b", str(b)] for a, b in pairs]
    if step in ("truth", "score"):
        return [["--library", x, "--a", str(a), "--b", str(b), "--rule", u] for x in libs for u in MOLECULE_RULES
                for a, b in sorted(pairs, key=lambda p: S.assembly_of(organism, p[0]) == S.assembly_of(organism, p[1]))]
    raise SystemExit(f"{step} has no items")


def forced(a):
    """The files and folders an item's `--force` removes before the item is made again: its own outputs and what a
    later part of the same step made from them and would keep. The one list of what `--force` removes: no step
    removes a file another step declares (tests/test_experiment_recount.py), and the store never (`_remove`). A step
    not named here writes its outputs again over the old ones."""
    from idtrack_reproducibility.experiments.recount import run as ST
    if a.step == "index":
        return [LY.path("reference", a.assembly)]
    if a.step == "prepare":  # the reads, and the reads with their barcodes made from them (`run.align`)
        out = ST.reads_path(a.library, a.every)
        return [out, out.replace(".fastq.gz", ".barcodes.fastq.gz")]
    if a.step == "align":
        return [LY.path("align", a.library, ST.alignment_name(a.assembly, a.every, a.tag))]
    if a.step == "assign":  # the table, and featureCounts' work folder a stopped run left (`run.assign`)
        out = ST.assign_path(a.library, a.release, a.rule, a.every, a.tag)
        return [out, out.replace(".parquet", "_work")]
    if a.step == "molecules":
        return [ST.molecules_path(a.library, a.release, a.rule, a.every, a.tag)]
    if a.step == "genes":
        asm = S.assembly_of(a.organism, a.release)
        return [LY.path("genes", asm, f"{a.release}.{x}")
                for x in ("genes.parquet", "exons.parquet", "tx.parquet", "gtf")]
    if a.step == "truth":
        return [os.path.join(ST.truth_dir(a.library, a.a, a.b, a.rule, a.every, a.tag), "table.parquet")]
    if a.step == "routes":  # the walks of Ensembl's record are kept where they are found (`routes.write_local`)
        d = ST.routes_dir(a.organism, a.a, a.b)
        return [os.path.join(d, x) for x in ("hybrid_limma.tsv", "ensembl_walk.tsv", "ensembl_walk_tiers.tsv")]
    if a.step == "vendor":  # the molecules the check keeps between its parts (`vendor.check`)
        return [LY.path("vendor", f"{a.library}_molecules.parquet")]
    return []


def _remove(path):
    """Remove a rebuildable output of an item (`--force`); the store is never touched."""
    import shutil
    if os.path.commonpath([os.path.abspath(path), LY.raw()]) == LY.raw():
        raise SystemExit(f"{path} is in the store: never removed")
    if os.path.isdir(path):
        shutil.rmtree(path)
    elif os.path.exists(path):
        os.remove(path)


def parser():
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.recount.cli",
                                 description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=["fetch", "index", "prepare", "align", "assign", "molecules",
                                     "classes", "genes", "truth", "names", "routes", "score", "vendor", "cost",
                                     "tables"])
    ap.add_argument("--library")
    ap.add_argument("--organism")
    ap.add_argument("--assembly")
    ap.add_argument("--release", type=int)
    ap.add_argument("--a", type=int)
    ap.add_argument("--b", type=int)
    ap.add_argument("--rule", default="exon50")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--every", type=int, default=1)
    ap.add_argument("--tag", default="", help="a variant of the alignment (the comparison of tools): genomeonly")
    ap.add_argument("--gtf-release", type=int, help="align: one release's junctions and STARsolo (the comparison)")
    ap.add_argument("--label", help="score, tables: the version label of IDTrack's answers to score")
    ap.add_argument("--force", action="store_true", help="write an item's outputs again where they exist")
    return ap


def main(argv=None):
    a = parser().parse_args(argv)
    from idtrack_reproducibility.experiments.recount import run as ST
    single = {"genes": a.release, "index": a.assembly,
              "prepare": a.library, "vendor": a.library, "cost": a.library, "align": a.library and a.assembly,
              "assign": a.library and a.release, "classes": a.library and a.release,
              "molecules": a.library and a.release, "names": a.a and a.b, "routes": a.a and a.b,
              "truth": a.library and a.a and a.b, "score": a.library and a.a and a.b}
    if a.step in single and not single[a.step] and a.step != "fetch":
        if not a.organism:
            raise SystemExit(f"{a.step}: give --organism (every item), with --library (every item of one "
                             f"library), or the item's arguments")
        import subprocess
        extra = (["--label", a.label] if a.label else []) + (["--force"] if a.force else []) + \
                (["--threads", str(a.threads)] if a.step in ("index", "prepare", "align", "assign") else [])
        if a.library and _lib(a.library)["organism"] != a.organism:
            raise SystemExit(f"{a.library} is a library of {_lib(a.library)['organism']}, not {a.organism}")
        for it in items(a.step, a.organism, a.library):
            org = [] if a.step in ("prepare", "align", "assign", "classes", "molecules", "truth", "score", "vendor",
                                   "cost") else ["--organism", a.organism]
            subprocess.run([sys.executable, "-m", "idtrack_reproducibility.experiments.recount.cli", a.step, *org,
                            *it, *extra], check=True)
        return 0
    sfx = (f"_every{a.every}" if a.every > 1 else "") + (f"_{a.tag}" if a.tag else "")
    if a.force:
        for p in forced(a):
            _remove(p)
    if a.step == "fetch":
        ST.fetch(organism=a.organism)
        for lib in [x for x, v in S.LIBRARIES.items() if v["organism"] == a.organism]:
            ST.fetch(library=lib)
    elif a.step == "index":
        org = [o for (o, x) in S.RELEASES if x == a.assembly][0]
        out = LY.path("reference", a.assembly)
        measured("index", a.assembly, [out], lambda: ST.index(org, a.assembly, a.threads), a.threads)
    elif a.step == "prepare":
        _lib(a.library)
        out = ST.reads_path(a.library, a.every)
        measured("prepare", a.library + sfx, [out], lambda: ST.prepare(a.library, a.every, a.threads), a.threads)
    elif a.step == "align":
        _lib(a.library)
        name = ST.alignment_name(a.assembly, a.every, a.tag)
        out = LY.path("align", a.library, name)
        measured("align", f"{a.library}_{name}", [out],
                 lambda: ST.align(a.library, a.assembly, a.threads, a.every, a.tag, a.gtf_release), a.threads)
    elif a.step == "assign":
        _lib(a.library)
        out = ST.assign_path(a.library, a.release, a.rule, a.every, a.tag)
        measured("assign", f"{a.library}_{a.rule}_{a.release}{sfx}", [out],
                 lambda: ST.assign(a.library, a.release, a.rule, a.threads, a.every, a.tag), a.threads)
    elif a.step == "molecules":
        _lib(a.library)
        out = ST.molecules_path(a.library, a.release, a.rule, a.every, a.tag)
        measured("molecules", f"{a.library}_{a.rule}_{a.release}{sfx}", [out],
                 lambda: ST.molecules(a.library, a.release, a.rule, a.every, a.tag))
    elif a.step == "classes":
        _lib(a.library)
        print(ST.classes(a.library, a.release, a.every, a.tag, force=a.force))
    elif a.step == "genes":
        ST.genes(a.organism, S.assembly_of(a.organism, a.release), a.release, build=True)
    elif a.step == "truth":
        _lib(a.library)
        out = ST.truth_dir(a.library, a.a, a.b, a.rule, a.every, a.tag)
        measured("truth", f"{a.library}_{a.rule}_{a.a}_{a.b}{sfx}", [os.path.join(out, "table.parquet")],
                 lambda: ST.truth(a.library, a.a, a.b, a.rule, a.every, a.tag))
    elif a.step == "names":
        print(ST.names(a.organism, a.a, a.b))
    elif a.step == "routes":
        out = ST.routes_dir(a.organism, a.a, a.b) + "/hybrid_limma.tsv"
        measured("routes", f"{a.organism}_{a.a}_{a.b}", [out], lambda: ST.routes(a.organism, a.a, a.b))
    elif a.step == "score":
        _lib(a.library)
        ST.score(a.library, a.a, a.b, a.rule, a.every, a.tag, label=a.label)
    elif a.step == "vendor":
        _lib(a.library)
        print(json.dumps(ST.vendor(a.library), default=str)[:2000])
    elif a.step == "tables":
        from idtrack_reproducibility.experiments.recount import tables as TB
        print(TB.write(label=a.label))
    elif a.step == "cost":
        _lib(a.library)
        print(ST.cost(a.library))
    return 0


if __name__ == "__main__":
    sys.exit(main())
