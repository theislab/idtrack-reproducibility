"""The steps of the recount experiment over the data root (`__main__` runs them; layout.py says where each file lies)."""
import json
import os

from idtrack_reproducibility.experiments.recount import layout as LY
from idtrack_reproducibility.experiments.recount import sources as S
from idtrack_reproducibility.experiments.recount import store as STO


def _raw(url):
    p = os.path.join(LY.raw(), S.store_path(url))
    if STO.Store().record(S.store_path(url)) is None or not os.path.exists(p):
        raise SystemExit(f"{url} is not in the store: run `recount fetch` first")
    return p


def fetch(library, releases):
    s = STO.Store()
    for u in STO.pilot_urls(library, releases):
        print(u, "->", s.fetch(u), flush=True)
    bad = s.verify()
    if bad:
        raise SystemExit("\n".join(bad))


def barcode_list(library):
    chem = S.CHEMISTRY[S.LIBRARIES[library]["chemistry"]]
    p = os.path.join(LY.raw(), "vendor", "barcodes", chem["barcodes"])
    if not os.path.exists(p):
        raise SystemExit(f"the barcode list {chem['barcodes']} is not in the store (store.add_local)")
    return p, chem


def index(organism, assembly, threads):
    from idtrack_reproducibility.experiments.recount import align as AL
    g = _raw(S.genome_url(organism, assembly, S.GENOME_RELEASE[(organism, assembly)]))
    return AL.build_index(g, LY.path("reference", assembly), threads)


def reads_path(library, every=1):
    return LY.path("reads", library, "cdna.fastq.gz" if every == 1 else f"cdna_every{every}.fastq.gz")


def prepare(library, every, threads):
    from idtrack_reproducibility.experiments.recount import reads as RD
    out = reads_path(library, every)
    if os.path.exists(out):
        return out
    bl, chem = barcode_list(library)
    if every > 1 and os.path.exists(reads_path(library)):
        return _thin(reads_path(library), out, every, threads)
    RD.prepare(_raw(S.LIBRARIES[library]["reads"]), bl, out, out.replace(".fastq.gz", ".summary.json"),
               chem["cb_length"], chem["umi_length"], every, threads)
    return out


def _thin(full, out, every, threads):
    """Every k-th read pair of a prepared library (by serial number), with the same barcodes as the whole library."""
    import subprocess
    src = subprocess.Popen(["pigz", "-dc", full], stdout=subprocess.PIPE)
    with open(out + ".part", "wb") as raw:
        gz = subprocess.Popen(["pigz", "-c", "-p", str(threads)], stdin=subprocess.PIPE, stdout=raw)
        it = iter(src.stdout)
        kept = 0
        for head in it:
            rec = head + next(it) + next(it) + next(it)
            if int(head[1:head.index(b"_")]) % every == 0:
                gz.stdin.write(rec)
                kept += 1
        gz.stdin.close()
        gz.wait()
    src.wait()
    os.replace(out + ".part", out)
    with open(out.replace(".fastq.gz", ".summary.json"), "w") as fh:
        json.dump(dict(thinned_from=os.path.basename(full), every=every, kept=kept), fh, indent=1)
    return out


def alignment_name(every=1, tag=""):
    return "genome" + (f"_every{every}" if every > 1 else "") + (f"_{tag}" if tag else "")


def align(library, threads, every=1, tag="", gtf_release=None, junction_releases=None):
    from idtrack_reproducibility.experiments.recount import align as AL
    lib = S.LIBRARIES[library]
    gtf, extra, bc = None, (), None
    if gtf_release:  # the comparison of tools: annotation-guided, with STARsolo's per-read genes
        from idtrack_reproducibility.experiments.recount import compare as CO
        gtf = _unpacked_gtf(lib["organism"], lib["assembly"], gtf_release)
        bl, chem = barcode_list(library)
        wl = LY.path("reads", library, "barcodes.txt")
        if not os.path.exists(wl):
            import gzip
            with gzip.open(bl, "rt") as fi, open(wl + ".part", "w") as fo:
                fo.write(fi.read())
            os.replace(wl + ".part", wl)
        bc = reads_path(library, every).replace(".fastq.gz", ".barcodes.fastq.gz")
        if not os.path.exists(bc):
            CO.starsolo_reads(reads_path(library, every), bl, bc, chem["cb_length"], chem["umi_length"])
        extra = AL.solo_options(wl, chem["cb_length"], chem["umi_length"])
    if junction_releases:
        sj = LY.path("reference", lib["assembly"], "junctions_" + "_".join(str(r) for r in junction_releases) + ".tsv")
        if not os.path.exists(sj):
            AL.junctions([gtf_path(lib["organism"], lib["assembly"], r) for r in junction_releases], sj)
        extra = list(extra) + ["--sjdbFileChrStartEnd", sj, "--sjdbOverhang", "100"]
    return AL.align(LY.path("reference", lib["assembly"]), reads_path(library, every),
                    LY.path("align", library, alignment_name(every, tag)), threads, gtf, extra, bc)


def _unpacked_gtf(organism, assembly, release):
    """The release's GTF unpacked (the aligner and featureCounts read plain text); rebuildable from the store."""
    import subprocess
    p = LY.path("genes", assembly, f"{release}.gtf")
    if not os.path.exists(p):
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p + ".part", "wb") as fh:
            subprocess.run(["pigz", "-dc", _raw(S.gtf_url(organism, assembly, release))], stdout=fh, check=True)
        os.replace(p + ".part", p)
    return p


def gtf_path(organism, assembly, release):
    return _raw(S.gtf_url(organism, assembly, release))


def assign_path(library, name, rule, release):
    return LY.path("assign", library, name, rule, f"{release}.parquet")


def molecules_path(library, name, rule, release):
    return LY.path("molecules", library, name, rule, f"{release}.parquet")


def assign(library, release, rule, threads, every=1, tag=""):
    from idtrack_reproducibility.experiments.recount import assign as AS
    lib = S.LIBRARIES[library]
    name = alignment_name(every, tag)
    out = assign_path(library, name, rule, release)
    if os.path.exists(out):
        return out
    bam = os.path.join(LY.path("align", library, name), "Aligned.out.bam")
    gtf = _unpacked_gtf(lib["organism"], lib["assembly"], release)
    work = LY.path("assign", library, name, rule, f"{release}_work")
    return AS.assign(bam, gtf, rule, out, work, threads, strand=S.CHEMISTRY[lib["chemistry"]]["cdna_strand"])


def molecules(library, release, rule, every=1, tag=""):
    from idtrack_reproducibility.experiments.recount import molecules as MO
    name = alignment_name(every, tag)
    out = molecules_path(library, name, rule, release)
    if os.path.exists(out):
        return out
    return MO.molecules(assign_path(library, name, rule, release), out)


def genes(organism, assembly, release):
    """The release's gene table and merged exons as Parquet (rebuildable from the store)."""
    from idtrack_reproducibility.experiments.recount import gtf as G
    out = LY.path("genes", assembly, f"{release}.genes.parquet")
    ex = LY.path("genes", assembly, f"{release}.exons.parquet")
    tx = LY.path("genes", assembly, f"{release}.tx.parquet")
    if not os.path.exists(tx):
        os.makedirs(os.path.dirname(tx), exist_ok=True)
        G.transcripts(gtf_path(organism, assembly, release)).to_parquet(tx + ".part", index=False)
        os.replace(tx + ".part", tx)
    if not os.path.exists(out) or not os.path.exists(ex):
        os.makedirs(os.path.dirname(out), exist_ok=True)
        path = gtf_path(organism, assembly, release)
        g = G.genes(path)
        for name, fn in G.FILTERS.items():
            g[name] = g["gene_id"].isin(fn(path))
        g.to_parquet(out + ".part", index=False)
        os.replace(out + ".part", out)
        e = G.exons(path)
        e.to_parquet(ex + ".part", index=False)
        os.replace(ex + ".part", ex)
    import pandas as pd
    return pd.read_parquet(out), pd.read_parquet(ex)


def transcripts(organism, assembly, release):
    import pandas as pd
    genes(organism, assembly, release)
    return pd.read_parquet(LY.path("genes", assembly, f"{release}.tx.parquet"))


def truth(library, a, b, rule, every=1, tag=""):
    from idtrack_reproducibility.experiments.recount import truth as TR
    name = alignment_name(every, tag)
    out = LY.path("truth", library, name, rule, f"{a}_{b}")
    cells = LY.path("molecules", library, name, "cells.tsv")
    lib = S.LIBRARIES[library]
    ga, _ = genes(lib["organism"], lib["assembly"], a)
    gb, _ = genes(lib["organism"], lib["assembly"], b)
    return TR.write(molecules_path(library, name, rule, a), molecules_path(library, name, rule, b), cells, out,
                    genes_a=ga, genes_b=gb)


def routes(library, a, b):
    from idtrack_reproducibility.experiments.recount import routes as RT
    lib = S.LIBRARIES[library]
    ga, ea = genes(lib["organism"], lib["assembly"], a)
    gb, eb = genes(lib["organism"], lib["assembly"], b)
    out = LY.path("routes", library, f"{a}_{b}")
    ta = transcripts(lib["organism"], lib["assembly"], a)
    tb = transcripts(lib["organism"], lib["assembly"], b)
    return RT.write_local(ga, ea, gb, eb, a, b, lib["organism"], out, tx_a=ta, tx_b=tb)


def score(library, a, b, rule, every=1, tag=""):
    from idtrack_reproducibility.experiments.recount import score as SC
    return SC.write(LY.path("truth", library, alignment_name(every, tag), rule, f"{a}_{b}"),
                    LY.path("routes", library, f"{a}_{b}"))


def cost(library):
    """`costs/<library>.tsv`: per step of the library (its alignment, each assignment pass, each molecule table, the
    shared index of its assembly) the wall seconds, the processor hours, the peak memory and the bytes written, from
    the steps' own records; and per pair of releases the seconds IDTrack took to convert the release's whole gene
    list (`idtrack_meta.json`): the decision between converting and counting again, as one table."""
    import glob
    import pandas as pd
    lib = S.LIBRARIES[library]
    rows = []
    for p in sorted(glob.glob(LY.path("logs", "*.json"))):
        r = json.load(open(p))
        if library in r["what"] or (r["step"] == "index" and r["what"] == lib["assembly"]):
            rows.append(dict(kind=r["step"], what=r["what"], wall_seconds=r["seconds"], threads=r["threads"],
                             cpu_hours=round(r["cpu_seconds"] / 3600, 3),
                             core_hours_reserved=round(r["seconds"] * r["threads"] / 3600, 3),
                             peak_gb=max(r["peak_gb_self"], r["peak_gb_largest_child"]),
                             bytes_written=r["bytes_written"]))
    for p in sorted(glob.glob(LY.path("routes", library, "*", "idtrack_meta.json"))):
        m = json.load(open(p))
        if "graph_load_seconds" in m:
            rows.append(dict(kind="convert", what=f"graph_load_{m['graph']}", wall_seconds=m["graph_load_seconds"],
                             threads=1, cpu_hours=round(m["graph_load_seconds"] / 3600, 4),
                             core_hours_reserved=round(m["graph_load_seconds"] / 3600, 4), peak_gb=None,
                             bytes_written=None))
        for route in ("idtrack_strict", "idtrack", "idtrack_symbol"):
            if f"{route}_seconds" in m:
                rows.append(dict(kind="convert", what=f"{route}_{m['a']}_{m['b']}_{m['genes']}_genes",
                                 wall_seconds=m[f"{route}_seconds"], threads=1,
                                 cpu_hours=round(m[f"{route}_seconds"] / 3600, 4),
                                 core_hours_reserved=round(m[f"{route}_seconds"] / 3600, 4), peak_gb=None,
                                 bytes_written=None))
    out = LY.path("costs", f"{library}.tsv")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
    return out


def classes(library, release, every=1, tag=""):
    """`assign/<library>/<alignment>/classes/<release>.parquet` and its counts (`.json`): every read's class."""
    from idtrack_reproducibility.experiments.recount import assign as AS
    name = alignment_name(every, tag)
    out = LY.path("assign", library, name, "classes", f"{release}.parquet")
    if os.path.exists(out):
        return out
    os.makedirs(os.path.dirname(out), exist_ok=True)
    counts = AS.read_classes(*(assign_path(library, name, r, release) for r in
                               ("exon50", "genebody50", "antisense_genebody50")), out)
    with open(out.replace(".parquet", ".json"), "w") as fh:
        json.dump(counts, fh, indent=1)
    return out
