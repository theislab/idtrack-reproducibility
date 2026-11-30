"""One alignment per library and assembly, which reads no annotation (docs/experiments/recount.md, "Alignment").

The aligner is STAR (`STAR_VERSION`), splice-aware, on an index of the genome sequence alone (no GTF, so no junction
of any release is in it), in two passes: the junctions the first pass finds in the reads themselves are inserted before
the second (`--twopassMode Basic`). The vendor's adapter clipping (`--clipAdapterType CellRanger4`: the template switch
oligo at 5' and the poly(A) at 3') and score floor (`--outFilterScoreMin 30`) are those STARsolo uses to reproduce the
vendor's counts. Only uniquely aligned reads are written (`--outFilterMultimapNmax 1`): a read the genome places at
several loci has no gene under any release (the vendor rescues some such reads by its annotation, which would make the
molecules depend on the release). The output is one unsorted BAM whose read names carry the molecule (`reads.py`).

`--sjdbGTFfile` at mapping (`gtf=`) makes the alignment annotation-guided by one release, as the vendor's is; it is
used only by the comparison of tools. `junctions` writes the union of the introns of several releases, which guides an
alignment by every release alike (`--sjdbFileChrStartEnd`, the variant the pilot measures against the genome-only
alignment: without annotated junctions, spliced reads of a gene that has an unspliced processed pseudogene align to
the pseudogene).
"""
import os
import shutil
import subprocess

STAR_VERSION = "2.7.11b"
ALIGN_OPTIONS = ["--twopassMode", "Basic", "--clipAdapterType", "CellRanger4", "--outFilterScoreMin", "30",
                 "--outFilterMultimapNmax", "1", "--outSAMtype", "BAM", "Unsorted", "--outSAMattributes", "NH", "HI",
                 "AS", "nM", "--outSAMunmapped", "None"]


def index_command(genome_fasta, out_dir, threads, sa_sparse=1):
    return ["STAR", "--runMode", "genomeGenerate", "--runThreadN", str(threads), "--genomeDir", out_dir,
            "--genomeFastaFiles", genome_fasta, "--genomeSAsparseD", str(sa_sparse),
            "--outFileNamePrefix", os.path.join(out_dir, "")]


def solo_options(whitelist, cb_length=16, umi_length=12):
    """STARsolo's counting of the vendor's rule on the barcode read written by `compare.starsolo_reads` (the
    comparison of tools): genes by transcript compatibility, each read's gene in the `GX` tag."""
    return ["--soloType", "CB_UMI_Simple", "--soloCBwhitelist", whitelist, "--soloCBstart", "1", "--soloCBlen",
            str(cb_length), "--soloUMIstart", str(cb_length + 1), "--soloUMIlen", str(umi_length),
            "--soloBarcodeReadLength", "0", "--soloFeatures", "Gene", "--soloCBmatchWLtype", "1MM_multi_Nbase_pseudocounts",
            "--soloUMIfiltering", "MultiGeneUMI_CR", "--soloUMIdedup", "1MM_CR", "--soloCellFilter", "None",
            "--outSAMattributes", "NH", "HI", "AS", "nM", "GX", "GN"]


def align_command(index_dir, reads_fastq, out_prefix, threads, gtf=None, extra=(), barcode_fastq=None):
    reads = [reads_fastq] + ([barcode_fastq] if barcode_fastq else [])
    options = list(ALIGN_OPTIONS)
    if "--outSAMattributes" in extra:  # STAR refuses a parameter given twice: the extra one replaces the default
        i = options.index("--outSAMattributes")
        j = next((k for k in range(i + 1, len(options)) if options[k].startswith("--")), len(options))
        del options[i:j]
    cmd = ["STAR", "--runThreadN", str(threads), "--genomeDir", index_dir, "--readFilesIn", *reads,
           "--readFilesCommand", "pigz", "-dc", "--outFileNamePrefix", out_prefix, *options]
    if gtf:
        cmd += ["--sjdbGTFfile", gtf, "--sjdbOverhang", "100"]
    return cmd + list(extra)


def junctions(gtf_paths, out):
    """The union of the annotated introns of several GTFs (one line per intron: sequence, first and last base,
    strand), STAR's `--sjdbFileChrStartEnd`: an alignment guided by every release's junctions alike, so that the
    alignment still favours no release over another."""
    import gzip
    introns = set()
    for path in gtf_paths:
        by_tx = {}
        with (gzip.open if path.endswith(".gz") else open)(path, "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split("\t")
                if len(f) < 9 or f[2] != "exon":
                    continue
                t = f[8].split('transcript_id "', 1)[1].split('"', 1)[0]
                by_tx.setdefault((t, f[0], f[6]), []).append((int(f[3]), int(f[4])))
        for (_, chrom, strand), ex in by_tx.items():
            ex.sort()
            for (_, e0), (s1, _) in zip(ex, ex[1:]):
                if s1 - e0 > 1:
                    introns.add((chrom, e0 + 1, s1 - 1, strand))
    with open(out + ".part", "w") as fh:
        for c, a, b, st in sorted(introns):
            fh.write(f"{c}\t{a}\t{b}\t{st}\n")
    os.replace(out + ".part", out)
    return out


def build_index(genome_gz, out_dir, threads, sa_sparse=1):
    """The genome-only index of an assembly (the sequence unpacked beside it, removed when the index is complete)."""
    os.makedirs(out_dir, exist_ok=True)
    if os.path.exists(os.path.join(out_dir, "SAindex")) and os.path.exists(os.path.join(out_dir, "done")):
        return out_dir
    fa = os.path.join(out_dir, "genome.fa")
    with open(fa + ".part", "wb") as fh:
        subprocess.run(["pigz", "-dc", genome_gz], stdout=fh, check=True)
    os.replace(fa + ".part", fa)
    subprocess.run(index_command(fa, out_dir, threads, sa_sparse), check=True)
    os.unlink(fa)
    open(os.path.join(out_dir, "done"), "w").write(f"STAR {STAR_VERSION}; genome {os.path.basename(genome_gz)}\n")
    return out_dir


def align(index_dir, reads_fastq, out_dir, threads, gtf=None, extra=(), barcode_fastq=None):
    """The alignment `<out_dir>/Aligned.out.bam` (STAR's logs beside it); its temporary folder removed."""
    os.makedirs(out_dir, exist_ok=True)
    bam = os.path.join(out_dir, "Aligned.out.bam")
    if os.path.exists(bam) and os.path.exists(os.path.join(out_dir, "Log.final.out")):
        return bam
    subprocess.run(align_command(index_dir, reads_fastq, os.path.join(out_dir, ""), threads, gtf, extra, barcode_fastq),
                   check=True)
    for d in ("_STARtmp", "_STARpass1", "_STARgenome"):
        p = os.path.join(out_dir, d)
        if os.path.isdir(p):
            shutil.rmtree(p)
    return bam
