"""What the recount experiment reads: the libraries, the assemblies, the releases, and where each file comes from.

Every address here is a public file of its publisher (the vendor's sample pages, Ensembl's FTP site over HTTPS); the
store (`store.py`) fetches each once and keeps it. Nothing here names a machine.
"""

VENDOR = "https://cf.10xgenomics.com/samples/cell-exp"
ENSEMBL = "https://ftp.ensembl.org/pub"

# A library: its reads (one tar of FASTQ files), the vendor's own outputs for it (its matrix, its per-molecule file,
# for the first library its analysis: clusters and each cluster's genes by differential expression, the markers),
# the assembly it is aligned to here, the chemistry (barcode list, lengths of barcode and molecular identifier, the
# strand of the cDNA read), and the release of the vendor's reference it was published with.
LIBRARIES = {
    "pbmc_1k_v3": dict(
        organism="homo_sapiens", assembly="GRCh38", chemistry="v3",
        reads=f"{VENDOR}/3.0.0/pbmc_1k_v3/pbmc_1k_v3_fastqs.tar",
        vendor=[f"{VENDOR}/3.0.0/pbmc_1k_v3/pbmc_1k_v3_filtered_feature_bc_matrix.h5",
                f"{VENDOR}/3.0.0/pbmc_1k_v3/pbmc_1k_v3_molecule_info.h5",
                f"{VENDOR}/3.0.0/pbmc_1k_v3/pbmc_1k_v3_analysis.tar.gz"],
        vendor_release=93),
    "500_PBMC_3p_LT_Chromium_X": dict(
        organism="homo_sapiens", assembly="GRCh38", chemistry="v3_lt",
        reads=f"{VENDOR}/6.1.0/500_PBMC_3p_LT_Chromium_X/500_PBMC_3p_LT_Chromium_X_fastqs.tar",
        vendor=[f"{VENDOR}/6.1.0/500_PBMC_3p_LT_Chromium_X/500_PBMC_3p_LT_Chromium_X_filtered_feature_bc_matrix.h5",
                f"{VENDOR}/6.1.0/500_PBMC_3p_LT_Chromium_X/500_PBMC_3p_LT_Chromium_X_molecule_info.h5"],
        vendor_release=98),
    "neuron_1k_v3": dict(
        organism="mus_musculus", assembly="GRCm38", chemistry="v3",
        reads=f"{VENDOR}/3.0.0/neuron_1k_v3/neuron_1k_v3_fastqs.tar",
        vendor=[f"{VENDOR}/3.0.0/neuron_1k_v3/neuron_1k_v3_filtered_feature_bc_matrix.h5",
                f"{VENDOR}/3.0.0/neuron_1k_v3/neuron_1k_v3_molecule_info.h5"],
        vendor_release=93),
}

# Chemistry: the barcode list (the vendor's, shipped with its counting software in `lib/python/cellranger/barcodes/`)
# and the read layout of read 1.
CHEMISTRY = {
    "v3": dict(barcodes="3M-february-2018_TRU.txt.gz", cb_length=16, umi_length=12, cdna_strand="+"),
    "v3_lt": dict(barcodes="9K-LT-march-2021.txt.gz", cb_length=16, umi_length=12, cdna_strand="+"),
}

# The releases counted per assembly, and the release whose genome sequence an assembly's single alignment uses (the
# primary assembly of a GRC build does not change between Ensembl's releases of that build; the newest is taken).
# The releases at which models' vocabularies and the largest portal's references are written (human 108, 111, 113,
# 114; mouse 114) are further assignment passes on the same alignments: they cost no alignment.
RELEASES = {
    ("homo_sapiens", "GRCh38"): [76, 84, 93, 98, 104, 108, 110, 111, 113, 114, 115],
    ("homo_sapiens", "GRCh37"): [75],
    ("mus_musculus", "GRCm38"): [84, 93, 98, 102],
    ("mus_musculus", "GRCm39"): [104, 110, 114, 115],
}
GENOME_RELEASE = {("homo_sapiens", "GRCh38"): 115, ("homo_sapiens", "GRCh37"): 75,
                  ("mus_musculus", "GRCm38"): 102, ("mus_musculus", "GRCm39"): 115}

_SPECIES = {"homo_sapiens": "Homo_sapiens", "mus_musculus": "Mus_musculus"}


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
    if url.startswith(ENSEMBL + "/"):
        return "ensembl/" + url[len(ENSEMBL) + 1:]
    raise ValueError(f"no place in the store for {url}")
