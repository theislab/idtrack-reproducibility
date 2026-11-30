"""One alignment per library and assembly, which reads no annotation (docs/experiments/recount.md, "Alignment").

The aligner is STAR (`STAR_VERSION`), splice-aware, on an index of the genome sequence alone (no GTF), with Y's
pseudoautosomal copies masked (`par_regions`, `masked_genome`: Ensembl's primary assembly does not mask them, so the
reads of every pseudoautosomal gene would align to X and Y alike and be dropped). The annotated introns of every
release of the assembly counted here, their union (`junctions`), are inserted at mapping (`--sjdbFileChrStartEnd`), so
that the alignment favours no release over another and a spliced read of a gene with an intronless processed
pseudogene aligns to the gene; then two passes: the junctions the first pass finds in the reads themselves are inserted
before the second (`--twopassMode Basic`). The vendor's adapter clipping (`--clipAdapterType CellRanger4`: the template switch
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


def junctions(gtf_paths, out, sequences=None):
    """The union of the annotated introns of several GTFs (one line per intron: sequence, first and last base,
    strand), STAR's `--sjdbFileChrStartEnd`: an alignment guided by every release's junctions alike, so that the
    alignment still favours no release over another; with `sequences`, only the introns on the genome's sequences."""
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
    if sequences is not None:  # an older GTF also annotates patches and haplotypes, which the genome does not hold
        introns = {x for x in introns if x[0] in sequences}
    with open(out + ".part", "w") as fh:
        for c, a, b, st in sorted(introns):
            fh.write(f"{c}\t{a}\t{b}\t{st}\n")
    os.replace(out + ".part", out)
    return out


def par_regions(exceptions_tsv):
    """The pseudoautosomal copies to mask: the `PAR` rows of Ensembl's assembly exceptions of the release (the truth
    store's `exceptions/<release>.tsv`): (sequence, first base, last base) of each copy, e.g. Y's two copies of X's
    pseudoautosomal regions. An organism whose exceptions list none masks nothing."""
    out = []
    if not os.path.exists(exceptions_tsv):
        return out
    with open(exceptions_tsv) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(head, line.rstrip("\n").split("\t")))
            if r.get("type") == "PAR":
                out.append((r["seqname"], int(r["start"]), int(r["end"])))
    return out


def masked_genome(genome_gz, regions, out_fa):
    """The genome with every base of `regions` replaced by `N` (so that a read of a pseudoautosomal gene aligns once,
    to X, and is not dropped as aligned to two loci); returns the bases masked and those that were `N` already."""
    import subprocess
    by_seq = {}
    for name, a, b in regions:
        by_seq.setdefault(name, []).append((a, b))
    stats = dict(regions=[list(r) for r in regions], bases=0, already_n=0)
    p = subprocess.Popen(["pigz", "-dc", genome_gz], stdout=subprocess.PIPE)
    with open(out_fa + ".part", "wb") as out:
        name, buf = None, []

        def flush():
            if name is None:
                return
            seq = bytearray(b"".join(buf))
            for a, b in by_seq.get(name, ()):
                stats["already_n"] += seq[a - 1:b].count(b"N")
                stats["bases"] += b - a + 1
                seq[a - 1:b] = b"N" * (b - a + 1)
            for i in range(0, len(seq), 60):
                out.write(seq[i:i + 60] + b"\n")

        for line in p.stdout:
            if line.startswith(b">"):
                flush()
                out.write(line)
                name, buf = line[1:].split()[0].decode(), []
            else:
                buf.append(line.rstrip(b"\n"))
        flush()
    if p.wait() != 0:
        raise SystemExit(f"could not read {genome_gz}")
    os.replace(out_fa + ".part", out_fa)
    return stats


def build_index(genome_gz, out_dir, threads, sa_sparse=1, mask=()):
    """The genome-only index of an assembly, its pseudoautosomal copies masked (`mask`, from `par_regions`); the
    sequence is written beside it and removed when the index is complete. `done.json` records what was masked."""
    import json
    os.makedirs(out_dir, exist_ok=True)
    if os.path.exists(os.path.join(out_dir, "SAindex")) and os.path.exists(os.path.join(out_dir, "done.json")):
        return out_dir
    fa = os.path.join(out_dir, "genome.fa")
    stats = masked_genome(genome_gz, mask, fa)
    subprocess.run(index_command(fa, out_dir, threads, sa_sparse), check=True)
    os.unlink(fa)
    with open(os.path.join(out_dir, "done.json"), "w") as fh:
        json.dump(dict(star=STAR_VERSION, genome=os.path.basename(genome_gz), masked=stats), fh, indent=1)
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
