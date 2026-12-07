"""The lists of the roster that later steps read, which the fetch therefore needs (`fetch.needed`), in a module of their
own: the fetch and the steps' declarations import it, and no other step's code."""
DATASETS = ("tenx_hg19_110", "tenx_grch38_300", "tenx_grch38_2020a")  # datasets.DATASETS
# The lists whose tokens IDTrack's answers and the scoring read (answers.VOCABS, the tables beside them, the vendor
# lists): each must be stored for those steps to read it, so the fetch ends non-zero where one cannot be had.
SCORED = ("gf_v1", "gf_v2", "gf_v2_dict", "scgpt_vocab", "scgpt_gene_info", "scfoundation", "nicheformer", "tahoe_x1",
          "uce", "cellfm", "hlca_scarches", "celltypist_immune_low", "gene2vec") + DATASETS
