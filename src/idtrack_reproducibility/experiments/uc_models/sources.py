"""What the uc_models experiment reads from outside: its sources, fixed before any was fetched (docs/experiments/uc_models.md,
"Sources"), and the rule that chooses the public deposits.

- **The classifier's models**: every model of CellTypist's registry (`models.json`, in the vocabularies experiment's
  store); the default model `Immune_All_Low` is read from that store too, every other model is fetched once from its
  registry address.
- **The vendor's datasets** (`TENX`): the ten bead-purified blood populations of 2016 (the vendor's 1.1.0 pipeline on
  hg19, Ensembl 75; the population each library was sorted for is the truth of its cells' type) and the vendor's PBMC
  libraries of four references (hg19 1.1.0; GRCh38 1.2.0; GRCh38 3.0.0; GRCh38 2020-A).
- **The public deposits with their authors' labels** (`GEO_RULE`): from the survey's universe of GEO single-cell series
  (a snapshot of one day, `fetch geo --universe <day>`), the series of human only whose title names blood or immune cells (`IMMUNE_TITLE`),
  stratified by the year of first release (`GEO_YEARS`), ordered within a year by sha256("uc_models-order:" +
  accession), taken in that order until `GEO_PER_YEAR` are accepted: a series is accepted when its files hold a table of
  cells whose name reads as metadata (`META_NAME`) and whose header holds a label column (`LABEL_COLUMN`, 2 to 300
  values), a matrix the reader understands (10x triplets, a 10x HDF5 file, a dense table of genes and cells), and at
  most `GEO_MAX_BYTES` in all. Both halves of the fold are fetched; the sealed half is stored and read by no step.
- **The perturbation screen and the models' tables** (`IMPORTS`): files an earlier fetch of the same address holds,
  imported into the store with their address (the screen's processed data as GEARS distributes it, GEARS's gene list
  and gene-to-GO table, Geneformer's dictionaries and tokenizer, scGPT's perturbation tutorial, the purified
  populations).
- **GENCODE's annotation** (`GENCODE_RELEASES`) of the human releases from 98 on that the routes read and for which
  the stores hold no GENCODE-named table: the names of unnamed genes.
- **Who does the task** (`USAGE`): the package indexes' download counts and Europe PMC's article counts.
"""
import hashlib
import json
import os
import re

from idtrack_reproducibility.experiments.uc_models import store as ST

CELLTYPIST_REGISTRY = "https://celltypist.cog.sanger.ac.uk/models/models.json"
# The vocabularies experiment's store holds the registry and the default model (fetched there; never again here).
VOCAB_HELD = {
    CELLTYPIST_REGISTRY: ("support_celltypist_models", "models.json"),
    "https://celltypist.cog.sanger.ac.uk/models/Pan_Immune_CellTypist/v2/Immune_All_Low.pkl":
        ("celltypist_immune_low", "Immune_All_Low.pkl"),
    "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz":
        ("tenx_hg19_110", "pbmc3k_filtered_gene_bc_matrices.tar.gz"),
    "https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/pbmc_1k_v3_filtered_feature_bc_matrix.tar.gz":
        ("tenx_grch38_300", "pbmc_1k_v3_filtered_feature_bc_matrix.tar.gz"),
    "https://cf.10xgenomics.com/samples/cell-exp/6.1.0/500_PBMC_3p_LT_Chromium_X/"
    "500_PBMC_3p_LT_Chromium_X_filtered_feature_bc_matrix.tar.gz":
        ("tenx_grch38_2020a", "500_PBMC_3p_LT_Chromium_X_filtered_feature_bc_matrix.tar.gz"),
    "https://huggingface.co/ctheodoris/Geneformer/resolve/main/geneformer/token_dictionary_gc104M.pkl":
        ("gf_v2", "token_dictionary_gc104M.pkl"),
    "https://huggingface.co/ctheodoris/Geneformer/resolve/main/geneformer/ensembl_mapping_dict_gc104M.pkl":
        ("gf_v2_dict", "ensembl_mapping_dict_gc104M.pkl"),
    "https://huggingface.co/ctheodoris/Geneformer/resolve/main/geneformer/gene_dictionaries_30m/"
    "token_dictionary_gc30M.pkl": ("gf_v1", "token_dictionary_gc30M.pkl"),
    "https://raw.githubusercontent.com/bowang-lab/scGPT/main/scgpt/tokenizer/default_census_vocab.json":
        ("scgpt_vocab", "default_census_vocab.json"),
    "https://github.com/bowang-lab/scGPT/files/13243634/gene_info.csv": ("scgpt_gene_info", "gene_info.csv"),
    "https://huggingface.co/u-cellm/scGPT-whole-human/resolve/main/vocab.json": ("scgpt_vocab_mirror", "vocab.json"),
    "https://raw.githubusercontent.com/chanzuckerberg/single-cell-curation/v7.0.1/cellxgene_schema_cli/"
    "cellxgene_schema/gencode_files/genes_homo_sapiens.csv.gz": ("cxg_pin_7.0_hs", "genes_homo_sapiens.csv.gz"),
    "https://raw.githubusercontent.com/chanzuckerberg/single-cell-curation/v7.0.1/cellxgene_schema_cli/"
    "cellxgene_schema/gencode_files/genes_mus_musculus.csv.gz": ("cxg_pin_7.0_mm", "genes_mus_musculus.csv.gz"),
}

TENX_BASE = "https://cf.10xgenomics.com/samples/cell-exp/"
# unit: (pipeline version, the file's name stem, the reference the vendor names, its Ensembl release, sorted population)
TENX = {
    "b_cells": ("1.1.0", "b_cells", "hg19 1.1.0", 75, "B cells"),
    "cd14_monocytes": ("1.1.0", "cd14_monocytes", "hg19 1.1.0", 75, "CD14+ monocytes"),
    "cd34": ("1.1.0", "cd34", "hg19 1.1.0", 75, "CD34+ cells"),
    "cd4_t_helper": ("1.1.0", "cd4_t_helper", "hg19 1.1.0", 75, "CD4+ helper T cells"),
    "cd56_nk": ("1.1.0", "cd56_nk", "hg19 1.1.0", 75, "CD56+ NK cells"),
    "cytotoxic_t": ("1.1.0", "cytotoxic_t", "hg19 1.1.0", 75, "CD8+ cytotoxic T cells"),
    "memory_t": ("1.1.0", "memory_t", "hg19 1.1.0", 75, "CD4+/CD45RO+ memory T cells"),
    "naive_cytotoxic": ("1.1.0", "naive_cytotoxic", "hg19 1.1.0", 75, "CD8+/CD45RA+ naive cytotoxic T cells"),
    "naive_t": ("1.1.0", "naive_t", "hg19 1.1.0", 75, "CD4+/CD45RA+/CD25- naive T cells"),
    "regulatory_t": ("1.1.0", "regulatory_t", "hg19 1.1.0", 75, "CD4+/CD25+ regulatory T cells"),
    "pbmc3k": ("1.1.0", "pbmc3k", "hg19 1.1.0", 75, ""),
    "pbmc6k": ("1.1.0", "pbmc6k", "hg19 1.1.0", 75, ""),
    "frozen_pbmc_donor_a": ("1.1.0", "frozen_pbmc_donor_a", "hg19 1.1.0", 75, ""),
    "pbmc4k": ("2.1.0", "pbmc4k", "GRCh38 1.2.0", 84, ""),
    "pbmc8k": ("2.1.0", "pbmc8k", "GRCh38 1.2.0", 84, ""),
    "pbmc_1k_v3": ("3.0.0", "pbmc_1k_v3", "GRCh38 3.0.0", 93, ""),
    "500_PBMC_3p_LT_Chromium_X": ("6.1.0", "500_PBMC_3p_LT_Chromium_X", "GRCh38 2020-A", 98, ""),
}


def tenx_url(unit):
    ver, stem = TENX[unit][0], TENX[unit][1]
    kind = "filtered_gene_bc_matrices" if ver in ("1.1.0", "2.1.0") else "filtered_feature_bc_matrix"
    return f"{TENX_BASE}{ver}/{stem}/{stem}_{kind}.tar.gz"


# The survey's universe and the rule that chooses the deposits (module docstring)
IMMUNE_TITLE = re.compile(r"\b(PBMCs?|peripheral blood|blood|immune|T[- ]cells?|B[- ]cells?|NK[- ]cells?|monocytes?|"
                          r"macrophages?|leukocytes?|lymphocytes?|bone marrow)\b", re.I)
GEO_YEARS = tuple(range(2016, 2026))
GEO_PER_YEAR = 2
GEO_MAX_BYTES = 1_500_000_000
GEO_MAX_LISTINGS_PER_YEAR = 40  # candidates listed per year at most before the year is left short
META_NAME = re.compile(r"(meta|annot|celltype|cell_type|cell-type|label|identit|cluster)", re.I)
LABEL_COLUMN = re.compile(r"(cell.?type|annotation|label|population|lineage|cell.?identity)", re.I)
NOT_LABEL = re.compile(r"(orig|sample|batch|donor|patient|individual|subject|library|barcode)", re.I)  # not a cell's type
GEO_FTP = "https://ftp.ncbi.nlm.nih.gov/geo/"


def order_key(accession):
    return hashlib.sha256(("uc_models-order:" + accession).encode()).hexdigest()


def geo_candidates(universe_path):
    """{year: [accession, ...]} in the rule's order (module docstring)."""
    by = {}
    with open(universe_path) as fh:
        for line in fh:
            d = json.loads(line)
            if d.get("organisms") != ["Homo sapiens"] or d.get("year") not in GEO_YEARS:
                continue
            if not str(d.get("gdstype", "")).startswith("Expression profiling by high throughput sequencing"):
                continue
            if IMMUNE_TITLE.search(d.get("title", "")):
                by.setdefault(d["year"], []).append(d["accession"])
    return {y: sorted(v, key=order_key) for y, v in sorted(by.items())}


# GENCODE's comprehensive annotation of the human releases (from 98 on) at which a list is read or a vocabulary is
# written and for which no other GENCODE-named table is held: Ensembl's tables of these releases leave unnamed genes
# without a name (names.py). GENCODE release v of human is Ensembl release v + 66.
GENCODE_RELEASES = (98, 101, 103, 107)


def gencode_url(release):
    v = release - 66
    return f"https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_{v}/gencode.v{v}.annotation.gtf.gz"


USAGE = [
    ("pypistats celltypist", "https://pypistats.org/api/packages/celltypist/recent"),
    ("pypistats scgpt", "https://pypistats.org/api/packages/scgpt/recent"),
    ("pypistats cell-gears", "https://pypistats.org/api/packages/cell-gears/recent"),
    ("huggingface Geneformer", "https://huggingface.co/api/models/ctheodoris/Geneformer?expand%5B%5D=downloads"),
    ("europepmc CellTypist",
     "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%22CellTypist%22&format=json&pageSize=1"),
    ("europepmc scGPT", "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%22scGPT%22&format=json&pageSize=1"),
    ("europepmc Geneformer",
     "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%22Geneformer%22&format=json&pageSize=1"),
    ("europepmc GEARS perturbation",
     "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%22GEARS%22%20AND%20%22perturbation%22&format=json"
     "&pageSize=1"),
]

# Files an earlier fetch of the same address holds (imported, never fetched again): address -> the date of that fetch.
IMPORTS = {
    "https://dataverse.harvard.edu/api/access/datafile/6154417": "2026-11-30T16:15:44Z",  # GEARS's Adamson data
    "https://dataverse.harvard.edu/api/access/datafile/6934320": "2026-11-30T16:15:22Z",  # GEARS's gene list
    "https://dataverse.harvard.edu/api/access/datafile/6153417": "2026-11-30T16:15:26Z",  # GEARS's gene-to-GO table
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133344/suppl/GSE133344_filtered_cell_identities.csv.gz":
        "2026-11-30T16:15:30Z",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133344/suppl/GSE133344_filtered_genes.tsv.gz":
        "2026-11-30T16:15:33Z",
    "https://huggingface.co/ctheodoris/Geneformer/resolve/main/geneformer/gene_median_dictionary_gc104M.pkl":
        "2026-11-30T16:15:20Z",
    "https://huggingface.co/ctheodoris/Geneformer/resolve/main/geneformer/gene_dictionaries_30m/"
    "gene_median_dictionary_gc30M.pkl": "2026-11-30T16:15:17Z",
    "https://huggingface.co/ctheodoris/Geneformer/resolve/main/geneformer/gene_name_id_dict_gc104M.pkl":
        "2026-11-30T14:13:20+01:00",
    "https://huggingface.co/ctheodoris/Geneformer/raw/main/geneformer/tokenizer.py": "2026-11-30T14:09:25+01:00",
    "https://raw.githubusercontent.com/bowang-lab/scGPT/main/tutorials/Tutorial_Perturbation.ipynb":
        "2026-11-30T14:16:52+01:00",
    "https://pypistats.org/api/packages/celltypist/recent": "2026-11-30T17:36:39+01:00",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%22CellTypist%22&format=json&pageSize=1":
        "2026-11-30T17:37:11+01:00",
}
for _u, _t in (("b_cells", "17:29:21"), ("cd14_monocytes", "17:29:19"), ("cd56_nk", "17:29:24"),
               ("naive_cytotoxic", "17:29:27"), ("naive_t", "17:29:31"), ("regulatory_t", "17:29:34")):
    IMPORTS[tenx_url(_u)] = f"2026-11-30T{_t}+01:00"

# Names in the store of addresses whose path holds no file name
NAMES = {
    "https://dataverse.harvard.edu/api/access/datafile/6154417": "dataverse.harvard.edu/datafile/6154417/adamson.zip",
    "https://dataverse.harvard.edu/api/access/datafile/6934320":
        "dataverse.harvard.edu/datafile/6934320/essential_all_data_pert_genes.pkl",
    "https://dataverse.harvard.edu/api/access/datafile/6153417": "dataverse.harvard.edu/datafile/6153417/gene2go_all.pkl",
}


def path_of(url):
    return NAMES.get(url) or ST.store_path(url)


def held_by_vocab(layout, url):
    """The vocabularies store's file of an address it holds, or None."""
    if url not in VOCAB_HELD:
        return None
    lid, name = VOCAB_HELD[url]
    p = layout.vocab("raw", lid, name)
    return p if os.path.exists(p) else None


def file_of(layout, url):
    """The stored file of an address: the vocabularies store's, else this experiment's (raises if neither has it)."""
    p = held_by_vocab(layout, url)
    if p:
        return p
    s = ST.Store(layout.raw())
    if s.has(path_of(url)):
        return s.full(path_of(url))
    raise FileNotFoundError(f"{url} is in no store: run the experiment's fetch first")


def registry(layout):
    with open(file_of(layout, CELLTYPIST_REGISTRY)) as fh:
        return json.load(fh)["models"]


def model_name(row):
    """A model's name: the registry's file name without its extension (the fold's unit)."""
    return row["filename"].rsplit(".", 1)[0]

# The fine-tuning arms (finetune.py): scGPT's instructions and package records, and the pretrained model its
# perturbation tutorial loads (`../save/scGPT_human`: the model the README calls whole-human, in its Google Drive folder).
SCGPT_INSTRUCTIONS = [
    "https://raw.githubusercontent.com/bowang-lab/scGPT/main/README.md",
    "https://raw.githubusercontent.com/bowang-lab/scGPT/main/pyproject.toml",
    "https://raw.githubusercontent.com/bowang-lab/scGPT/main/poetry.lock",
    "https://pypi.org/pypi/scgpt/json",
    "https://pypi.org/pypi/cell-gears/json",
]
SCGPT_HUMAN_FOLDER = "https://drive.google.com/drive/folders/1oWh_-ZRdhtoGQ2Fw24HP41FgLoomVo-y"
SCGPT_HUMAN_FILES = ("best_model.pt", "args.json", "vocab.json")


def drive_files(page):
    """{file name: Google Drive file id} of the files `SCGPT_HUMAN_FILES` a stored folder page lists."""
    text = open(page, encoding="utf-8", errors="replace").read()
    out = {}
    for fid, name in re.findall(r'data-id="([A-Za-z0-9_-]+)"[^>]*?data-tooltip="([^"]+?) [A-Z][a-z]', text):
        if name in SCGPT_HUMAN_FILES:
            out.setdefault(name, fid)
    return out


def drive_url(fid):
    return f"https://drive.usercontent.google.com/download?id={fid}&export=download&confirm=t"


def drive_path(fid, name):
    return f"drive.usercontent.google.com/download/{fid}/{name}"
