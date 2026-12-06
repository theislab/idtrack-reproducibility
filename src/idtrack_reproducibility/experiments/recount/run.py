"""The step functions of the recount experiment over the data root (`__main__` runs them; `steps.py` declares them;
`layout.py` says where each file lies)."""
import json
import os

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.recount import layout as LY
from idtrack_reproducibility.experiments.recount import sources as S
from idtrack_reproducibility.experiments.recount import store as STO


def _raw(url):
    p = os.path.join(LY.raw(), S.store_path(url))
    if STO.Store().record(S.store_path(url)) is None or not os.path.exists(p):
        raise SystemExit(f"{url} is not in the store: run `recount fetch` first")
    return p


def fetch(library=None, organism=None):
    """Fetch what a library or an organism needs into the store (small files first)."""
    s = STO.Store()
    urls = S.urls(library=library) if library else S.urls(organism=organism)
    for u in sorted(urls, key=lambda u: (u.endswith((".tar", ".bam")), u.endswith(".fa.gz"))):
        print(u, "->", s.fetch(u), flush=True)


def barcodes_from(cellranger):
    """Add every chemistry's barcode list from an installed copy of the vendor's counting software."""
    s = STO.Store()
    for chem in S.CHEMISTRY.values():
        name = chem["barcodes"]
        src = os.path.join(cellranger, "lib", "python", "cellranger", "barcodes", name)
        print(s.add_local(src, f"vendor/barcodes/{name}", S.BARCODE_ORIGIN.format(name)))


def barcode_list(library):
    chem = S.CHEMISTRY[S.LIBRARIES[library]["chemistry"]]
    p = os.path.join(LY.raw(), "vendor", "barcodes", chem["barcodes"])
    if not os.path.exists(p):
        raise SystemExit(f"the barcode list {chem['barcodes']} is not in the store (store.add_local)")
    return p, chem


def exceptions_path(organism, release):
    """Ensembl's assembly exceptions of a release in the truth store (read only)."""
    return os.path.join(CFG.get().truth, organism, "exceptions", f"{release}.tsv")


def index(organism, assembly, threads):
    """The assembly's aligner index and the union of its releases' introns (`junctions_path`) beside it."""
    from idtrack_reproducibility.experiments.recount import align as AL
    rel = S.GENOME_RELEASE[(organism, assembly)]
    mask = AL.par_regions(exceptions_path(organism, rel))
    out = AL.build_index(_raw(S.genome_url(organism, assembly, rel)), LY.path("reference", assembly), threads,
                         mask=mask)
    junctions_path(organism, assembly, build=True)
    return out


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
               chem["cb_length"], chem["umi_length"], every, threads, layout=chem["layout"])
    return out


def _thin(full, out, every, threads):
    """Every k-th read of a prepared library (by serial number), with the same barcodes as the whole library."""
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


def alignment_name(assembly, every=1, tag=""):
    return assembly + (f"_every{every}" if every > 1 else "") + (f"_{tag}" if tag else "")


def junctions_path(organism, assembly, build=False):
    """The union of the annotated introns of every release of the assembly counted here, on the index's sequences.
    It is an output of the step `index`, written by it alone (`build`): align reads it and stops where it is not
    there, so that no step writes a file another step declares."""
    from idtrack_reproducibility.experiments.recount import align as AL
    rels = S.RELEASES[(organism, assembly)]
    p = LY.path("reference", assembly, "junctions_" + "_".join(str(r) for r in rels) + ".tsv")
    if not build and not os.path.exists(p):
        raise SystemExit(f"{organism} {assembly}: the junctions {p} are not there; the step `index` makes them")
    if not os.path.exists(p):
        with open(LY.path("reference", assembly, "chrName.txt")) as fh:
            seqs = {x.strip() for x in fh if x.strip()}
        AL.junctions([gtf_path(organism, assembly, r) for r in rels], p, seqs)
    return p


def align(library, assembly, threads, every=1, tag="", gtf_release=None):
    """The library's alignment to an assembly, guided by the union of that assembly's releases' introns. The
    comparison of tools: `tag="genomeonly"` (no annotated junction), `gtf_release` (one release's junctions, with
    STARsolo's per-read genes)."""
    from idtrack_reproducibility.experiments.recount import align as AL
    org = S.LIBRARIES[library]["organism"]
    gtf, extra, bc = None, [], None
    if gtf_release:
        from idtrack_reproducibility.experiments.recount import compare as CO
        gtf = _unpacked_gtf(org, assembly, gtf_release)
        bl, chem = barcode_list(library)
        wl = LY.path("reads", library, "barcodes.txt")
        if not os.path.exists(wl):
            import gzip
            op = gzip.open if bl.endswith(".gz") else open
            with op(bl, "rt") as fi, open(wl + ".part", "w") as fo:
                fo.write(fi.read())
            os.replace(wl + ".part", wl)
        bc = reads_path(library, every).replace(".fastq.gz", ".barcodes.fastq.gz")
        if not os.path.exists(bc):
            CO.starsolo_reads(reads_path(library, every), bl, bc, chem["cb_length"], chem["umi_length"])
        extra = AL.solo_options(wl, chem["cb_length"], chem["umi_length"])
    elif tag != "genomeonly":
        extra = ["--sjdbFileChrStartEnd", junctions_path(org, assembly), "--sjdbOverhang", "100"]
    return AL.align(LY.path("reference", assembly), reads_path(library, every),
                    LY.path("align", library, alignment_name(assembly, every, tag)), threads, gtf, extra, bc)


def _unpacked_gtf(organism, assembly, release, build=False):
    """The release's GTF unpacked (featureCounts and STARsolo read plain text); rebuildable from the store. It is an
    output of the step `genes`, written by it alone (`build`): align and assign read it and stop where it is not
    there, so that no step writes a file another step declares."""
    import subprocess
    p = LY.path("genes", assembly, f"{release}.gtf")
    if not build and not os.path.exists(p):
        raise SystemExit(f"{organism} {assembly} {release}: the unpacked annotation {p} is not there; the step "
                         f"`genes` makes it")
    if not os.path.exists(p):
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p + ".part", "wb") as fh:
            subprocess.run(["pigz", "-dc", gtf_path(organism, assembly, release)], stdout=fh, check=True)
        os.replace(p + ".part", p)
    return p


def gtf_path(organism, assembly, release):
    return _raw(S.gtf_url(organism, assembly, release))


def _name(library, release, every=1, tag=""):
    return alignment_name(S.assembly_of(S.LIBRARIES[library]["organism"], release), every, tag)


def assign_path(library, release, rule, every=1, tag=""):
    return LY.path("assign", library, _name(library, release, every, tag), rule, f"{release}.parquet")


def molecules_path(library, release, rule, every=1, tag=""):
    return LY.path("molecules", library, _name(library, release, every, tag), rule, f"{release}.parquet")


def cells_path(library, release, every=1, tag=""):
    return LY.path("molecules", library, _name(library, release, every, tag), "cells.tsv")


def assign(library, release, rule, threads, every=1, tag=""):
    from idtrack_reproducibility.experiments.recount import assign as AS
    lib = S.LIBRARIES[library]
    out = assign_path(library, release, rule, every, tag)
    if os.path.exists(out):
        return out
    asm = S.assembly_of(lib["organism"], release)
    bam = os.path.join(LY.path("align", library, _name(library, release, every, tag)), "Aligned.out.bam")
    gtf = _unpacked_gtf(lib["organism"], asm, release)
    work = out.replace(".parquet", "_work")
    return AS.assign(bam, gtf, rule, out, work, threads, strand=S.CHEMISTRY[lib["chemistry"]]["cdna_strand"])


def molecules(library, release, rule, every=1, tag=""):
    from idtrack_reproducibility.experiments.recount import molecules as MO
    out = molecules_path(library, release, rule, every, tag)
    if os.path.exists(out):
        return out
    return MO.molecules(assign_path(library, release, rule, every, tag), out)


def classes(library, release, every=1, tag="", force=False):
    """`assign/<library>/<alignment>/classes/<release>.parquet` and its counts (`.json`): every read's class."""
    from idtrack_reproducibility.experiments.recount import assign as AS
    out = LY.path("assign", library, _name(library, release, every, tag), "classes", f"{release}.parquet")
    if os.path.exists(out) and not force:
        return out
    os.makedirs(os.path.dirname(out), exist_ok=True)
    counts = AS.read_classes(*(assign_path(library, release, r, every, tag) for r in
                               ("exon50", "genebody50", "antisense_genebody50")), out)
    with open(out.replace(".parquet", ".json"), "w") as fh:
        json.dump(counts, fh, indent=1)
    return out


def par_intervals(organism, assembly):
    """The pseudoautosomal regions on the sequence that keeps them (X), from the exceptions' reference columns."""
    rel = S.GENOME_RELEASE[(organism, assembly)]
    out = []
    p = exceptions_path(organism, rel)
    if os.path.exists(p):
        with open(p) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(head, line.rstrip("\n").split("\t")))
                if r.get("type") == "PAR":
                    out.append((r["ref_seqname"], int(r["ref_start"]), int(r["ref_end"])))
    return out


def genes(organism, assembly, release, force=False, build=False):
    """The release's gene table (with `region`: `PAR` for a gene in a pseudoautosomal region, else `main`), merged
    exons and transcripts as Parquet, and its GTF unpacked (`_unpacked_gtf`), all rebuildable from the store. The four
    files are the step `genes`'s outputs and are written by it alone (`build`); every other step reads them and stops
    where one is not there, so that no step writes a file another step declares."""
    import pandas as pd
    from idtrack_reproducibility.experiments.recount import gtf as G
    out = LY.path("genes", assembly, f"{release}.genes.parquet")
    ex = LY.path("genes", assembly, f"{release}.exons.parquet")
    tx = LY.path("genes", assembly, f"{release}.tx.parquet")
    if not build:
        missing = [os.path.basename(x) for x in (out, ex, tx) if not os.path.exists(x)]
        g = None if missing else pd.read_parquet(out)
        if g is None or "region" not in g:
            raise SystemExit(f"{organism} {assembly} {release}: the gene tables are not there or not whole "
                             f"({', '.join(missing) or 'no column region'}); the step `genes` makes them")
        return g, pd.read_parquet(ex)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    path = gtf_path(organism, assembly, release)
    plain = LY.path("genes", assembly, f"{release}.gtf")
    if force:
        for x in (out, ex, tx, plain):
            if os.path.exists(x):
                os.remove(x)
    _unpacked_gtf(organism, assembly, release, build=True)
    if not os.path.exists(tx):
        G.transcripts(path).to_parquet(tx + ".part", index=False)
        os.replace(tx + ".part", tx)
    if not os.path.exists(ex):
        G.exons(path).to_parquet(ex + ".part", index=False)
        os.replace(ex + ".part", ex)
    g = pd.read_parquet(out) if os.path.exists(out) else None
    if g is None or "region" not in g:
        g = G.genes(path)
        for name, fn in G.FILTERS.items():
            g[name] = g["gene_id"].isin(fn(path))
        g["region"] = G.regions(g, par_intervals(organism, assembly))
        g.to_parquet(out + ".part", index=False)
        os.replace(out + ".part", out)
    return g, pd.read_parquet(ex)


def transcripts(organism, assembly, release):
    import pandas as pd
    genes(organism, assembly, release)
    return pd.read_parquet(LY.path("genes", assembly, f"{release}.tx.parquet"))


def truth_dir(library, a, b, rule, every=1, tag=""):
    sub = rule + (f"_every{every}" if every > 1 else "") + (f"_{tag}" if tag else "")
    return LY.path("truth", library, sub, f"{a}_{b}")


def truth(library, a, b, rule, every=1, tag=""):
    """The truth table of a pair: the molecules of release a (in a's alignment, its called cells) joined with the same
    molecules in release b's alignment, which is another alignment when b is of another assembly."""
    from idtrack_reproducibility.experiments.recount import truth as TR
    org = S.LIBRARIES[library]["organism"]
    ga, _ = genes(org, S.assembly_of(org, a), a)
    gb, _ = genes(org, S.assembly_of(org, b), b)
    same = S.assembly_of(org, a) == S.assembly_of(org, b)
    return TR.write(molecules_path(library, a, rule, every, tag), molecules_path(library, b, rule, every, tag),
                    cells_path(library, a, every, tag), truth_dir(library, a, b, rule, every, tag),
                    genes_a=ga, genes_b=gb, same_alignment=same)


def routes_dir(organism, a, b):
    return LY.path("routes", organism, f"{a}_{b}")


def names(organism, a, b):
    """`a_genes.tsv` of a pair: every gene of release a with the name a matrix holds (the input of the symbol
    updaters and of IDTrack)."""
    from idtrack_reproducibility.experiments.recount import routes as RT
    ga, _ = genes(organism, S.assembly_of(organism, a), a)
    return RT.write_names(ga, routes_dir(organism, a, b))


def sequence_digests(organism, assembly):
    """{sequence: (length, SHA-256 of its bases)} of the assembly's stored genome, kept in `genes/<assembly>/sequences.tsv`
    (rebuildable from the store)."""
    from idtrack_reproducibility.experiments.recount import lift as LF
    out = LY.path("genes", assembly, "sequences.tsv")
    if not os.path.exists(out):
        d = LF.sequence_digests(_raw(S.genome_url(organism, assembly, S.GENOME_RELEASE[(organism, assembly)])))
        os.makedirs(os.path.dirname(out), exist_ok=True)
        tmp = f"{out}.{os.getpid()}.part"
        with open(tmp, "w") as fh:
            fh.write("sequence\tlength\tsha256\n")
            for k, (n, h) in d.items():
                fh.write(f"{k}\t{n}\t{h}\n")
        os.replace(tmp, out)
    with open(out) as fh:
        fh.readline()
        return {k: (int(n), h) for k, n, h in (line.rstrip("\n").split("\t") for line in fh)}


def carried(organism, asa, asb):
    """The sequences of `asa` that its chain file to `asb` holds no chain for and that `asb` holds with identical
    bases: the gene-model overlap carries their exons unchanged (`lift.py`)."""
    from idtrack_reproducibility.experiments.recount import lift as LF
    path = os.path.join(CFG.get().truth, organism, "chain", S.CHAINS[(asa, asb)])
    return LF.carried(path, sequence_digests(organism, asa), sequence_digests(organism, asb))


def routes(organism, a, b, force=False):
    """The routes of a pair that need only the GTFs and Ensembl's history (across assemblies, the gene-model overlap
    lifts a's exons by Ensembl's chain file of the truth store)."""
    from idtrack_reproducibility.experiments.recount import routes as RT
    asa, asb = S.assembly_of(organism, a), S.assembly_of(organism, b)
    ga, ea = genes(organism, asa, a)
    gb, eb = genes(organism, asb, b)
    if force:
        for x in ("ensembl_walk.tsv", "ensembl_walk_tiers.tsv"):
            if os.path.exists(os.path.join(routes_dir(organism, a, b), x)):
                os.remove(os.path.join(routes_dir(organism, a, b), x))
    chain = None
    if asa != asb:
        from idtrack_reproducibility.experiments.recount import lift as LF
        path = os.path.join(CFG.get().truth, organism, "chain", S.CHAINS[(asa, asb)])
        chain = LF.Chain(path, carry=carried(organism, asa, asb))
    return RT.write_local(ga, ea, gb, eb, a, b, organism, routes_dir(organism, a, b),
                          tx_a=transcripts(organism, asa, a), tx_b=transcripts(organism, asb, b), chain=chain)


def markers(library, top=10):
    """The ten genes of highest fold change (adjusted p below 0.05) of each graph cluster of the vendor's own analysis
    of the library: {gene id: cluster numbers}."""
    import io
    import tarfile
    import pandas as pd
    url = [u for u in S.LIBRARIES[library]["vendor"] if u.endswith("analysis.tar.gz")]
    if not url:
        return {}
    with tarfile.open(_raw(url[0])) as tf:
        names = [m for m in tf.getnames() if m.endswith("graphclust/differential_expression.csv")]
        names = sorted(names, key=lambda m: ("gex" not in m, m))
        if not names:
            return {}
        de = pd.read_csv(io.BytesIO(tf.extractfile(names[0]).read()))
    idcol = [c for c in de.columns if c.lower() in ("feature id", "gene id")][0]
    out = {}
    for c in [c for c in de.columns if c.endswith("Log2 fold change")]:
        p = c.replace("Log2 fold change", "Adjusted p value")
        k = c.split()[1]
        for g in de[de[p] < 0.05].sort_values(c, ascending=False).head(top)[idcol]:
            out.setdefault(g.split(".")[0], []).append(k)
    return out


def score(library, a, b, rule, every=1, tag="", label=None):
    from idtrack_reproducibility.experiments.recount import score as SC
    org = S.LIBRARIES[library]["organism"]
    return SC.write(truth_dir(library, a, b, rule, every, tag), routes_dir(org, a, b), markers=markers(library),
                    label=label, organism=org)


def vendor(library, force=False):
    """The check against the vendor's own files of the library at the vendor's release (`vendor.py`)."""
    from idtrack_reproducibility.experiments.recount import vendor as V
    lib = S.LIBRARIES[library]
    org, rel = lib["organism"], lib["vendor_release"]
    bl, chem = barcode_list(library)
    mi = [u for u in lib["vendor"] if "molecule_info" in u][0]
    mx = [u for u in lib["vendor"] if "filtered_" in u][0]
    g, _ = genes(org, S.assembly_of(org, rel), rel)
    out = LY.path("vendor", f"{library}.json")
    if force and os.path.exists(out.replace(".json", "_molecules.parquet")):
        os.remove(out.replace(".json", "_molecules.parquet"))
    return V.check(assign_path(library, rel, "exon50"), bl, _raw(mi), _raw(mx), chem["cb_length"], chem["umi_length"],
                   out, out.replace(".json", "_genes.tsv"), names=g.set_index("gene_id")["gene_name"])


def cost(library):
    """`costs/<library>.tsv`: per step of the library (its alignments, each assignment pass, each molecule table, the
    shared indexes of its organism's assemblies) the wall seconds, the processor hours, the peak memory and the bytes
    written, from the steps' own records; and per pair of releases the seconds IDTrack took to convert the release's
    whole gene list (`idtrack_meta.json`): the decision between converting and counting again, as one table."""
    import glob
    import pandas as pd
    org = S.LIBRARIES[library]["organism"]
    rows = []
    for p in sorted(glob.glob(LY.path("logs", "*.json"))):
        r = json.load(open(p))
        mine = r["what"] == library or r["what"].startswith(library + "_")
        if mine or (r["step"] == "index" and r["what"] in S.assemblies(org)):
            rows.append(dict(kind=r["step"], what=r["what"], wall_seconds=r["seconds"], threads=r["threads"],
                             cpu_hours=round(r["cpu_seconds"] / 3600, 3),
                             core_hours_reserved=round(r["seconds"] * r["threads"] / 3600, 3),
                             peak_gb=max(r["peak_gb_self"], r["peak_gb_largest_child"]),
                             bytes_written=r["bytes_written"]))
    for p in sorted(glob.glob(LY.path("routes", org, "*", "idtrack_meta_*.json"))):
        m = json.load(open(p))
        if "graph_load_seconds" in m:
            rows.append(dict(kind="convert", what=f"graph_load_{m['a']}_{m['b']}", wall_seconds=m["graph_load_seconds"],
                             threads=1, cpu_hours=round(m["graph_load_seconds"] / 3600, 4),
                             core_hours_reserved=round(m["graph_load_seconds"] / 3600, 4), peak_gb=None,
                             bytes_written=None))
        for route in ("idtrack_strict", "idtrack", "idtrack_symbol"):
            if f"{route}_seconds" in m:
                rows.append(dict(kind="convert", what=f"{route}_{m['label']}_{m['a']}_{m['b']}_{m['genes']}_genes",
                                 wall_seconds=m[f"{route}_seconds"], threads=1,
                                 cpu_hours=round(m[f"{route}_seconds"] / 3600, 4),
                                 core_hours_reserved=round(m[f"{route}_seconds"] / 3600, 4), peak_gb=None,
                                 bytes_written=None))
    out = LY.path("costs", f"{library}.tsv")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
    return out

