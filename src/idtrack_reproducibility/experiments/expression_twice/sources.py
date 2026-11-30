"""What the expression experiment reads: the two releases of the compendium, their files, and the Ensembl release of
each (docs/experiments/expression_twice.md, "Data").

GTEx publishes its open-access tables in a public bucket. Release v8 was quantified against GENCODE 26 (Ensembl 88)
with RNA-SeQC 1.1.9, release v10 against GENCODE 39 (Ensembl 105) with RNA-SeQC 2.4.2; the file names say both.
Nothing here names a machine.
"""

BUCKET = "https://storage.googleapis.com/adult-gtex"
LISTING = "https://storage.googleapis.com/storage/v1/b/adult-gtex/o?prefix={prefix}&maxResults=1000"

# One release of the compendium: its Ensembl release (from its GENCODE release), the per-sample TPM table, the
# per-tissue median TPM table, the sample attributes and the gene models the makers quantified against.
RELEASES = {
    "v8": dict(
        ensembl=88, gencode=26,
        tpm=f"{BUCKET}/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz",
        median=f"{BUCKET}/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz",
        samples=f"{BUCKET}/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt",
        gtf=f"{BUCKET}/references/v8/reference-tables/gencode.v26.GRCh38.genes.gtf",
        notes=[f"{BUCKET}/annotations/v8/metadata-files/description.tsv",
               f"{BUCKET}/references/v8/reference-tables/description.tsv"]),
    "v10": dict(
        ensembl=105, gencode=39,
        tpm=f"{BUCKET}/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_tpm.gct.gz",
        median=f"{BUCKET}/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz",
        samples=f"{BUCKET}/annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt",
        gtf=f"{BUCKET}/references/v10/reference-tables/gencode.v39.GRCh38.genes.gtf",
        notes=[f"{BUCKET}/bulk-gex/v10/rna-seq/description.tsv",
               f"{BUCKET}/annotations/v10/metadata-files/description.tsv",
               f"{BUCKET}/annotations/v10/metadata-files/GTEx_Analysis_v10_Sample_Tissue_Changes_From_v8.txt",
               f"{BUCKET}/references/v10/reference-tables/description.tsv"]),
}
OLD, NEW = "v8", "v10"
# The paralogs of the hard null: Ensembl Compara's homologies of human genes at the later release (105), protein-coding
# and non-coding gene trees; the rows whose two genes are both human and whose type is a paralogy.
COMPARA = "https://ftp.ensembl.org/pub/release-105/tsv/ensembl-compara/homologies"
HOMOLOGIES = [f"{COMPARA}/homo_sapiens/Compara.105.protein_default.homologies.tsv.gz",
              f"{COMPARA}/homo_sapiens/Compara.105.ncrna_default.homologies.tsv.gz",
              f"{COMPARA}/README.gene_trees.tsv_dumps.txt"]
COMPARA_LISTED = [f"{COMPARA}/", f"{COMPARA}/homo_sapiens/"]
ORGANISM = "homo_sapiens"
# The listings of the bucket's folders that the files above were read from (kept in the store as fetched).
LISTED = ["bulk-gex/v8/rna-seq/", "bulk-gex/v10/rna-seq/", "annotations/v8/", "annotations/v10/", "references/v8/",
          "references/v10/"]


def urls(kinds=("notes", "samples", "median", "gtf", "homologies", "tpm")):
    """Every address to fetch, small files first."""
    out = [LISTING.format(prefix=p) for p in LISTED] + list(COMPARA_LISTED)
    for kind in kinds:
        if kind == "homologies":
            out.extend(HOMOLOGIES)
            continue
        for rel in (OLD, NEW):
            v = RELEASES[rel][kind]
            out.extend(v if isinstance(v, list) else [v])
    return out
