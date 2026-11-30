"""`idtrack-repro recount <step>`: the steps of the recount experiment (docs/experiments/recount.md, "Steps";
`steps.py` declares them in order, with what each writes, waits for and costs).

    fetch      --library L | --organism O       the library's reads and the vendor's outputs; the genomes and GTFs
    barcodes   --cellranger <install>           the vendor's barcode lists from its installed counting software
    index      --assembly A --threads 16        the aligner's index of an assembly, pseudoautosomal copies masked
    prepare    --library L [--every k]          the cDNA reads with their corrected barcode and molecular identifier
    align      --library L --assembly A         the library's alignment to an assembly
    assign     --library L --release R --rule exon50   each aligned read's genes under the release (featureCounts)
    molecules  --library L --release R --rule exon50   each molecule's genes under the release; the cells
    classes    --library L --release R          each read's class (exonic, intronic, antisense, intergenic)
    genes      --organism O --release R         the release's genes (regions, vendor filters), exons, transcripts
    truth      --library L --a 93 --b 115 --rule exon50   the truth table, the classes
    names      --organism O --a 93 --b 115      the genes of a with the names a matrix holds (the updaters' input)
    routes     --organism O --a 93 --b 115      the routes' answers that need no other environment
    score      --library L --a 93 --b 115 --rule exon50   every route scored against the truth table
    vendor     --library L                      the check against the vendor's files at the vendor's release
    cost       --library L                      the costs of counting again against converting, as one table
    tables                                      the report's tables from the scores of every library and pair
    manifest                                    the repository's manifest of the store (`fetched.tsv`)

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
    ap.add_argument("step", choices=["fetch", "barcodes", "index", "prepare", "align", "assign", "molecules",
                                     "classes", "genes", "truth", "names", "routes", "score", "vendor", "cost",
                                     "tables", "manifest"])
    ap.add_argument("--library")
    ap.add_argument("--organism")
    ap.add_argument("--assembly")
    ap.add_argument("--release", type=int)
    ap.add_argument("--a", type=int)
    ap.add_argument("--b", type=int)
    ap.add_argument("--rule", default="exon50")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--every", type=int, default=1)
    ap.add_argument("--tag", default="", help="a variant of the alignment (the comparison of tools): genomeonly")
    ap.add_argument("--gtf-release", type=int, help="align: one release's junctions and STARsolo (the comparison)")
    ap.add_argument("--cellranger", help="barcodes: the installed counting software of the vendor")
    a = ap.parse_args(argv)
    from idtrack_reproducibility.experiments.recount import run as ST
    sfx = (f"_every{a.every}" if a.every > 1 else "") + (f"_{a.tag}" if a.tag else "")
    if a.step == "fetch":
        ST.fetch(library=a.library, organism=a.organism)
    elif a.step == "barcodes":
        ST.barcodes_from(a.cellranger)
    elif a.step == "index":
        org = [o for (o, x) in S.RELEASES if x == a.assembly][0]
        measured("index", a.assembly, [LY.path("reference", a.assembly)],
                 lambda: ST.index(org, a.assembly, a.threads), a.threads)
    elif a.step == "prepare":
        _lib(a.library)
        measured("prepare", a.library + sfx, [ST.reads_path(a.library, a.every)],
                 lambda: ST.prepare(a.library, a.every, a.threads), a.threads)
    elif a.step == "align":
        _lib(a.library)
        name = ST.alignment_name(a.assembly, a.every, a.tag)
        measured("align", f"{a.library}_{name}", [LY.path("align", a.library, name)],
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
        print(ST.classes(a.library, a.release, a.every, a.tag))
    elif a.step == "genes":
        ST.genes(a.organism, S.assembly_of(a.organism, a.release), a.release)
    elif a.step == "truth":
        _lib(a.library)
        measured("truth", f"{a.library}_{a.rule}_{a.a}_{a.b}{sfx}",
                 [ST.truth_dir(a.library, a.a, a.b, a.rule, a.every, a.tag)],
                 lambda: ST.truth(a.library, a.a, a.b, a.rule, a.every, a.tag))
    elif a.step == "names":
        print(ST.names(a.organism, a.a, a.b))
    elif a.step == "routes":
        measured("routes", f"{a.organism}_{a.a}_{a.b}", [ST.routes_dir(a.organism, a.a, a.b) + "/hybrid_limma.tsv"],
                 lambda: ST.routes(a.organism, a.a, a.b))
    elif a.step == "score":
        _lib(a.library)
        ST.score(a.library, a.a, a.b, a.rule, a.every, a.tag)
    elif a.step == "vendor":
        _lib(a.library)
        print(json.dumps(ST.vendor(a.library), default=str)[:2000])
    elif a.step == "manifest":
        print(ST.manifest())
    elif a.step == "tables":
        from idtrack_reproducibility.experiments.recount import tables as TB
        print(TB.write())
    elif a.step == "cost":
        _lib(a.library)
        print(ST.cost(a.library))
    return 0


if __name__ == "__main__":
    sys.exit(main())
