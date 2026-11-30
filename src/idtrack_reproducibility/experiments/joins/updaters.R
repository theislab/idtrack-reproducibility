# The symbol updaters of experiment `joins` (docs/experiments/joins.md, "Routes"), asked as their documentation says,
# offline, in the environment of family G (environments/g_r.yml).
#
# Usage: Rscript updaters.R <organism> <symbols.txt> <out.tsv>
#   symbols.txt: one symbol per line (every name of the organism's primary genes over all releases)
#   out.tsv: symbol, hgnchelper (checkGeneSymbols' Suggested.Symbol, "" where none; human and mouse), limma
#            (alias2SymbolTable's symbol, "" where none; every organism with an org package), versions in the header
#            comment line.
suppressPackageStartupMessages({library(limma); library(AnnotationDbi)})
args <- commandArgs(trailingOnly = TRUE)
organism <- args[1]; syms <- readLines(args[2]); out <- args[3]
pkg <- switch(organism, homo_sapiens = "org.Hs.eg.db", mus_musculus = "org.Mm.eg.db", sus_scrofa = "org.Ss.eg.db",
              macaca_mulatta = "org.Mmu.eg.db", NA)
code <- switch(organism, homo_sapiens = "Hs", mus_musculus = "Mm", sus_scrofa = "Ss", macaca_mulatta = "Mmu", NA)
hg <- rep("", length(syms)); li <- rep("", length(syms)); ver <- c()
if (!is.na(pkg)) {
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  li <- suppressWarnings(alias2SymbolTable(syms, species = code))
  li[is.na(li)] <- ""
  ver <- c(ver, paste0("limma ", packageVersion("limma")), paste0(pkg, " ", packageVersion(pkg)))
}
if (organism %in% c("homo_sapiens", "mus_musculus")) {
  suppressPackageStartupMessages(library(HGNChelper))
  ck <- suppressWarnings(checkGeneSymbols(syms, species = if (organism == "homo_sapiens") "human" else "mouse"))
  hg <- ck$Suggested.Symbol
  hg[is.na(hg)] <- ""
  ver <- c(ver, paste0("HGNChelper ", packageVersion("HGNChelper")))
}
con <- file(out, "w")
writeLines(paste0("# ", paste(ver, collapse = "; ")), con)
writeLines("symbol\thgnchelper\tlimma", con)
writeLines(paste(syms, hg, li, sep = "\t"), con)
close(con)
