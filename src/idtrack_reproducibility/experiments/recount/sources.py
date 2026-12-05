"""What the recount experiment reads: the libraries, the assemblies, the releases, and where each file comes from.

Every address here is a public file of its publisher (the vendor's sample pages, Ensembl's FTP site over HTTPS); the
store (`store.py`) fetches each once and keeps it. Nothing here names a machine.

The libraries (docs/experiments/recount.md, "Libraries", with the rules that chose the last two):

- human blood: `pbmc_1k_v3` (2018, v3), `500_PBMC_3p_LT_Chromium_X` (2021, v3.1 low throughput), `pbmc3k` (2016, v1:
  the vendor's first chemistry, the library of the common tutorial), `pbmc_10k_v3` (2018, v3, ten times deeper);
- human solid tissue, nuclei: `human_brain_3k` (the gene-expression library of the vendor's multiome dataset of
  healthy brain, 2021), whose reads the vendor publishes only as its aligned BAM: they are read back from it;
- mouse: `neuron_1k_v3` (brain, 2018, v3), `heart_1k_v3` (heart, 2018, v3);
- human blood, counted for the first exception's fresh test, in this order (`FRESH_ORDER`):
  `10k_PBMC_3p_nextgem_Chromium_X` (2021, v3.1), `5k_pbmc_v3` (2019, v3), `pbmc_10k_protein_v3` (2018, v3, with
  antibody libraries), `5k_pbmc_protein_v3_nextgem` (2020, v3.1, with antibody libraries).
"""
from idtrack_reproducibility.target import TARGET

VENDOR = "https://cf.10xgenomics.com/samples/cell-exp"
VENDOR_ARC = "https://cf.10xgenomics.com/samples/cell-arc"
ENSEMBL = "https://ftp.ensembl.org/pub"


def _v(version, name, files):
    return [f"{VENDOR}/{version}/{name}/{name}_{f}" for f in files]


# A library: its organism, its reads (`reads`: one tar of FASTQ files, or the vendor's BAM with `reads_kind="bam"`),
# the vendor's own outputs for it (its matrix, its per-molecule file, its analysis: clusters and each cluster's genes by
# differential expression), the chemistry, and the release of the vendor's reference it was published with.
LIBRARIES = {
    "pbmc_1k_v3": dict(
        organism="homo_sapiens", chemistry="v3", tissue="blood", nuclei=False,
        reads=f"{VENDOR}/3.0.0/pbmc_1k_v3/pbmc_1k_v3_fastqs.tar",
        vendor=_v("3.0.0", "pbmc_1k_v3", ["filtered_feature_bc_matrix.h5", "molecule_info.h5", "analysis.tar.gz"]),
        vendor_release=93),
    "500_PBMC_3p_LT_Chromium_X": dict(
        organism="homo_sapiens", chemistry="v3_lt", tissue="blood", nuclei=False,
        reads=f"{VENDOR}/6.1.0/500_PBMC_3p_LT_Chromium_X/500_PBMC_3p_LT_Chromium_X_fastqs.tar",
        vendor=_v("6.1.0", "500_PBMC_3p_LT_Chromium_X",
                  ["filtered_feature_bc_matrix.h5", "molecule_info.h5", "analysis.tar.gz"]),
        vendor_release=98),
    "pbmc3k": dict(
        organism="homo_sapiens", chemistry="v1", tissue="blood", nuclei=False,
        reads=f"{VENDOR}/1.1.0/pbmc3k/pbmc3k_fastqs.tar",
        vendor=_v("1.1.0", "pbmc3k", ["filtered_gene_bc_matrices.tar.gz", "molecule_info.h5", "analysis.tar.gz"]),
        vendor_release=75),
    "pbmc_10k_v3": dict(
        organism="homo_sapiens", chemistry="v3", tissue="blood", nuclei=False,
        reads=f"{VENDOR}/3.0.0/pbmc_10k_v3/pbmc_10k_v3_fastqs.tar",
        vendor=_v("3.0.0", "pbmc_10k_v3", ["filtered_feature_bc_matrix.h5", "molecule_info.h5", "analysis.tar.gz"]),
        vendor_release=93),
    "human_brain_3k": dict(
        organism="homo_sapiens", chemistry="arc_gex", tissue="brain", nuclei=True,
        reads=f"{VENDOR_ARC}/2.0.0/human_brain_3k/human_brain_3k_gex_possorted_bam.bam", reads_kind="bam",
        vendor=[f"{VENDOR_ARC}/2.0.0/human_brain_3k/human_brain_3k_{f}" for f in
                ("filtered_feature_bc_matrix.h5", "gex_molecule_info.h5", "analysis.tar.gz")],
        vendor_release=98),
    "neuron_1k_v3": dict(
        organism="mus_musculus", chemistry="v3", tissue="brain", nuclei=False,
        reads=f"{VENDOR}/3.0.0/neuron_1k_v3/neuron_1k_v3_fastqs.tar",
        vendor=_v("3.0.0", "neuron_1k_v3", ["filtered_feature_bc_matrix.h5", "molecule_info.h5", "analysis.tar.gz"]),
        vendor_release=93),
    "heart_1k_v3": dict(
        organism="mus_musculus", chemistry="v3", tissue="heart", nuclei=False,
        reads=f"{VENDOR}/3.0.0/heart_1k_v3/heart_1k_v3_fastqs.tar",
        vendor=_v("3.0.0", "heart_1k_v3", ["filtered_feature_bc_matrix.h5", "molecule_info.h5", "analysis.tar.gz"]),
        vendor_release=93),
}


def _blood_v3(version, name, vendor_release):
    return dict(organism="homo_sapiens", chemistry="v3", tissue="blood", nuclei=False,
                reads=f"{VENDOR}/{version}/{name}/{name}_fastqs.tar",
                vendor=_v(version, name, ["filtered_feature_bc_matrix.h5", "molecule_info.h5", "analysis.tar.gz"]),
                vendor_release=vendor_release)


# The further human libraries of the first exception's fresh test, chosen by the rule of docs/experiments/recount.md
# ("Libraries") before any result of theirs was seen, counted one after the other in this order.
FRESH = {"10k_PBMC_3p_nextgem_Chromium_X": ("6.1.0", 98), "5k_pbmc_v3": ("3.0.2", 93),
         "pbmc_10k_protein_v3": ("3.0.0", 93), "5k_pbmc_protein_v3_nextgem": ("3.1.0", 93)}
FRESH_ORDER = tuple(FRESH)
LIBRARIES.update({name: _blood_v3(version, name, release) for name, (version, release) in FRESH.items()})

# Chemistry: the barcode list (the vendor's, shipped with its counting software in `lib/python/cellranger/barcodes/`),
# the lengths of barcode and molecular identifier, the strand of the cDNA read, and where each part is read:
# `layout="r1"` (read 1 holds barcode then molecular identifier, read 2 the cDNA: v2 and later), `layout="v1"` (the
# cDNA and the molecular identifier interleaved in the `RA` file, the barcode in index read `I2`), `layout="bam"` (the
# vendor's raw barcode and molecular identifier tags `CR`, `CY`, `UR`, `UY` of each read of its BAM).
CHEMISTRY = {
    "v3": dict(barcodes="3M-february-2018_TRU.txt.gz", cb_length=16, umi_length=12, cdna_strand="+", layout="r1"),
    "v3_lt": dict(barcodes="9K-LT-march-2021.txt.gz", cb_length=16, umi_length=12, cdna_strand="+", layout="r1"),
    "v1": dict(barcodes="737K-april-2014_rc.txt", cb_length=14, umi_length=10, cdna_strand="+", layout="v1"),
    "arc_gex": dict(barcodes="737K-arc-v1.txt.gz", cb_length=16, umi_length=12, cdna_strand="+", layout="bam"),
}
BARCODE_ORIGIN = "the vendor's counting software Cell Ranger 9.0.1, file lib/python/cellranger/barcodes/{}"

# The releases counted per assembly. Every release of an assembly is an assignment pass on that assembly's one
# alignment; human 108, 111, 113, 114 and mouse 114 are the releases at which models' vocabularies and the largest
# portal's references are written; 115 and the target release (`target.py`) beside it. No later release is counted.
RELEASES = {
    ("homo_sapiens", "GRCh38"): [76, 84, 93, 98, 104, 108, 110, 111, 113, 114, 115, TARGET],
    ("homo_sapiens", "GRCh37"): [75],
    ("mus_musculus", "GRCm38"): [84, 93, 98, 102],
    ("mus_musculus", "GRCm39"): [104, 110, 114, 115, TARGET],
}
# The release whose genome sequence an assembly's alignment uses: the stored genome of the assembly. A genome is
# fetched once per assembly; the primary assembly of a GRC build does not change between Ensembl's releases of that
# build, and GRCh38 and GRCm39 did not change at the target release, so their genome stays the one of release 115.
GENOME_RELEASE = {("homo_sapiens", "GRCh38"): 115, ("homo_sapiens", "GRCh37"): 75,
                  ("mus_musculus", "GRCm38"): 102, ("mus_musculus", "GRCm39"): 115}
# The chain file of the truth store that lifts coordinates from an older assembly to a newer one (Ensembl's own).
CHAINS = {("GRCh37", "GRCh38"): "GRCh37_to_GRCh38.chain.gz", ("GRCm38", "GRCm39"): "GRCm38_to_GRCm39.chain.gz"}

_SPECIES = {"homo_sapiens": "Homo_sapiens", "mus_musculus": "Mus_musculus"}


def assemblies(organism):
    return [a for (o, a) in RELEASES if o == organism]


def assembly_of(organism, release):
    """The assembly whose release list holds `release` (each counted release belongs to one assembly)."""
    hits = [a for (o, a), rs in RELEASES.items() if o == organism and release in rs]
    if len(hits) != 1:
        raise SystemExit(f"release {release} of {organism} is not counted here (sources.RELEASES)")
    return hits[0]


# Across the change of assembly, the last release of the older assembly is joined with these releases of the newer
# (and with the target release, as every release is: `pairs`).
CROSS = {"homo_sapiens": [76, 84, 93, 98, 115], "mus_musculus": [104, 110, 114, 115]}


def pairs(organism):
    """The pairs of releases (a, b), a before b: every earlier release against the target, consecutive releases, and
    the last release of the older assembly against the releases of the newer one in `CROSS`."""
    rs = sorted(r for (o, _), v in RELEASES.items() if o == organism for r in v)
    out = {(r, TARGET) for r in rs if r < TARGET}
    out |= set(zip(rs, rs[1:]))
    for a in assemblies(organism):
        last = max(RELEASES[(organism, a)])
        if last < TARGET:
            out |= {(last, r) for r in CROSS[organism]}
    return sorted(out)


def gtf_url(organism, assembly, release):
    """The GTF of the primary assembly's genes as Ensembl published it (the file without patches and haplotypes)."""
    sp = _SPECIES[organism]
    return f"{ENSEMBL}/release-{release}/gtf/{organism}/{sp}.{assembly}.{release}.gtf.gz"


def genome_url(organism, assembly, release):
    """The unmasked genome sequence of the primary assembly (chromosomes and unplaced scaffolds, no haplotypes)."""
    sp = _SPECIES[organism]
    stem = f"{sp}.{assembly}.{release}" if release <= 75 else f"{sp}.{assembly}"  # names before 76 carry the release
    return f"{ENSEMBL}/release-{release}/fasta/{organism}/dna/{stem}.dna.primary_assembly.fa.gz"


def checksums_url(url):
    """Ensembl's CHECKSUMS file of the folder that holds `url` (BSD `sum` of every file)."""
    return url.rsplit("/", 1)[0] + "/CHECKSUMS"


def store_path(url):
    """Where a fetched file lies in the store, relative to its root: the publisher, then the address's own path."""
    if url.startswith(VENDOR + "/"):
        return "vendor/" + url[len(VENDOR) + 1:]
    if url.startswith(VENDOR_ARC + "/"):
        return "vendor/cell-arc/" + url[len(VENDOR_ARC) + 1:]
    if url.startswith(ENSEMBL + "/"):
        return "ensembl/" + url[len(ENSEMBL) + 1:]
    raise ValueError(f"no place in the store for {url}")


def urls(library=None, organism=None):
    """Every address the experiment reads for a library (its reads and the vendor's outputs) or for an organism (each
    assembly's genome and every release's GTF)."""
    if library:
        lib = LIBRARIES[library]
        return [*lib["vendor"], lib["reads"]]
    out = []
    for a in assemblies(organism):
        out.append(genome_url(organism, a, GENOME_RELEASE[(organism, a)]))
        out += [gtf_url(organism, a, r) for r in RELEASES[(organism, a)]]
    return out
