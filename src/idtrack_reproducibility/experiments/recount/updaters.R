# The symbol updaters of the recount experiment (docs/experiments/recount.md, "Routes"), in family G's R environment
# (environments/g_r.yml), offline:
#   Rscript updaters.R <routes folder> <species code: Hs | Mm>
# Reads <routes folder>/a_genes.tsv (gene id of release a, the name a matrix holds) and writes
# <routes folder>/updaters/<tool>.tsv with a_gene, name, updated (the updater's symbol; the name itself where the
# updater gives none, as a user keeps a name the tool does not know; several symbols joined by ";") and the tool's
# version in <routes folder>/updaters/versions.tsv.
# - hgnchelper: checkGeneSymbols(names, unmapped.as.na = FALSE) with the package's own map (its built-in HGNC table;
#   no download); "Suggested.Symbol", whose " /// " separates several symbols.
# - limma: alias2SymbolTable(names, species) from the org package of the environment.
args <- commandArgs(trailingOnly = TRUE)
folder <- args[1]
species <- args[2]
a <- read.delim(file.path(folder, "a_genes.tsv"), colClasses = "character", na.strings = character(0))
out <- file.path(folder, "updaters")
dir.create(out, showWarnings = FALSE)
versions <- data.frame(tool = character(0), version = character(0))

suppressPackageStartupMessages(library(HGNChelper))
if (species == "Hs") {
  h <- suppressWarnings(checkGeneSymbols(a$name, unmapped.as.na = FALSE, species = "human"))
} else {
  h <- suppressWarnings(checkGeneSymbols(a$name, unmapped.as.na = FALSE, species = "mouse"))
}
upd <- gsub(" /// ", ";", h$Suggested.Symbol, fixed = TRUE)
upd[is.na(upd) | upd == ""] <- a$name[is.na(upd) | upd == ""]
write.table(data.frame(a_gene = a$a_gene, name = a$name, updated = upd), file.path(out, "hgnchelper.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
versions <- rbind(versions, data.frame(tool = "hgnchelper", version = paste0("HGNChelper ", packageVersion("HGNChelper"))))

suppressPackageStartupMessages(library(limma))
l <- suppressWarnings(alias2SymbolTable(a$name, species = species))
l[is.na(l) | l == ""] <- a$name[is.na(l) | l == ""]
org <- if (species == "Hs") "org.Hs.eg.db" else "org.Mm.eg.db"
write.table(data.frame(a_gene = a$a_gene, name = a$name, updated = l), file.path(out, "limma.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
versions <- rbind(versions, data.frame(tool = "limma", version = paste0("limma ", packageVersion("limma"), "; ", org, " ",
                                                                         packageVersion(org))))
write.table(versions, file.path(out, "versions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
