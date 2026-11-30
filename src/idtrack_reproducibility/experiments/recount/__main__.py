"""`idtrack-repro recount <step>`: the steps of the recount experiment (docs/experiments/recount.md, "Steps").

    fetch      --library L --releases 93,115     the library's reads, the vendor's outputs, the genome, the GTFs
    index      --assembly GRCh38 --threads 16     the genome-only aligner index of an assembly
    prepare    --library L [--every k]            the cDNA reads with their corrected barcode and molecular identifier
    align      --library L --threads 16           the one alignment of the library
    assign     --library L --release R --rule exon50   each aligned read's genes under the release (featureCounts)
    molecules  --library L --release R --rule exon50   each molecule's genes under the release; the cells
    classes    --library L --release R            each read's class (exonic, intronic, antisense, intergenic)
    genes      --library L --release R            the release's genes (and the vendor filters' gene sets)
    truth      --library L --a 93 --b 115 --rule exon50   the truth table, the classes
    routes     --library L --a 93 --b 115         the routes' answers that need no other environment
    score      --library L --a 93 --b 115 --rule exon50   every route scored against the truth table
    cost       --library L                        the costs of counting again against converting, as one table

Each step writes only its own outputs, skips what is complete, and records its time, peak memory and bytes written in
`<base>/logs/<step>_<what>.json`. IDTrack's answers (`idtrack_answers.py`) and the symbol updaters' (`updaters.R`) are
made in their own environments; `score` reads them.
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


def main(argv=None):
    ap = argparse.ArgumentParser(prog="idtrack-repro recount", description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=["fetch", "index", "prepare", "align", "assign", "molecules", "genes", "truth",
                                     "routes", "score", "cost", "classes"])
    ap.add_argument("--library")
    ap.add_argument("--assembly")
    ap.add_argument("--release", type=int)
    ap.add_argument("--releases")
    ap.add_argument("--a", type=int)
    ap.add_argument("--b", type=int)
    ap.add_argument("--rule", default="exon50")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--every", type=int, default=1)
    ap.add_argument("--tag", default="", help="a name for a variant of the alignment (the comparison of tools)")
    ap.add_argument("--gtf-release", type=int, help="align: insert this release's junctions (the comparison only)")
    ap.add_argument("--junction-releases", help="align: insert the union of these releases' introns, e.g. 93,98,115")
    a = ap.parse_args(argv)
    from idtrack_reproducibility.experiments.recount import steps as ST
    if a.step == "fetch":
        ST.fetch(a.library, [int(x) for x in a.releases.split(",")])
    elif a.step == "index":
        org = {"GRCh38": "homo_sapiens", "GRCh37": "homo_sapiens", "GRCm38": "mus_musculus",
               "GRCm39": "mus_musculus"}[a.assembly]
        out = LY.path("reference", a.assembly)
        measured("index", a.assembly, [out], lambda: ST.index(org, a.assembly, a.threads), a.threads)
    elif a.step == "prepare":
        _lib(a.library)
        what = a.library + (f"_every{a.every}" if a.every > 1 else "")
        measured("prepare", what, [ST.reads_path(a.library, a.every)],
                 lambda: ST.prepare(a.library, a.every, a.threads), a.threads)
    elif a.step == "align":
        _lib(a.library)
        name = ST.alignment_name(a.every, a.tag)
        measured("align", f"{a.library}_{name}", [LY.path("align", a.library, name)],
                 lambda: ST.align(a.library, a.threads, a.every, a.tag, a.gtf_release,
                                  [int(x) for x in a.junction_releases.split(",")] if a.junction_releases else None),
                 a.threads)
    elif a.step == "assign":
        _lib(a.library)
        name = ST.alignment_name(a.every, a.tag)
        out = ST.assign_path(a.library, name, a.rule, a.release)
        measured("assign", f"{a.library}_{name}_{a.rule}_{a.release}", [out],
                 lambda: ST.assign(a.library, a.release, a.rule, a.threads, a.every, a.tag), a.threads)
    elif a.step == "molecules":
        _lib(a.library)
        name = ST.alignment_name(a.every, a.tag)
        out = ST.molecules_path(a.library, name, a.rule, a.release)
        measured("molecules", f"{a.library}_{name}_{a.rule}_{a.release}", [out],
                 lambda: ST.molecules(a.library, a.release, a.rule, a.every, a.tag))
    elif a.step == "genes":
        lib = _lib(a.library)
        ST.genes(lib["organism"], lib["assembly"], a.release)
    elif a.step == "truth":
        _lib(a.library)
        name = ST.alignment_name(a.every, a.tag)
        measured("truth", f"{a.library}_{name}_{a.rule}_{a.a}_{a.b}",
                 [LY.path("truth", a.library, name, a.rule, f"{a.a}_{a.b}")],
                 lambda: ST.truth(a.library, a.a, a.b, a.rule, a.every, a.tag))
    elif a.step == "routes":
        _lib(a.library)
        ST.routes(a.library, a.a, a.b)
    elif a.step == "score":
        _lib(a.library)
        ST.score(a.library, a.a, a.b, a.rule, a.every, a.tag)
    elif a.step == "classes":
        _lib(a.library)
        print(ST.classes(a.library, a.release, a.every, a.tag))
    elif a.step == "cost":
        _lib(a.library)
        print(ST.cost(a.library))
    return 0


if __name__ == "__main__":
    sys.exit(main())
