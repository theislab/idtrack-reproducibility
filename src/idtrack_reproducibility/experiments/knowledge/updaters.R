# The symbol updaters in daily use, run as their documentation says, over one file of symbols.
#
# Usage: Rscript updaters.R <symbols.txt> <out.tsv>
#
# - HGNChelper::checkGeneSymbols(x, species = "human"): its shipped map (the default a user gets); `Suggested.Symbol`
#   may hold several symbols joined by " /// ".
# - limma::alias2SymbolTable(x, species = "Hs"): one symbol per input (org.Hs.eg.db's NCBI symbols and aliases;
#   NA when none).
# - limma's every-symbol reading (`alias2Symbol(x, species = "Hs")` symbol by symbol) is made from org.Hs.eg.db's
#   tables, written to <out.tsv>.org_alias (alias, gene id, symbol) and <out.tsv>.org_symbol (gene id, symbol).
# Each tool's version and the date of its table are written to <out.tsv>.meta.
suppressMessages({
  library(HGNChelper)
  library(limma)
  library(org.Hs.eg.db)
})
args <- commandArgs(trailingOnly = TRUE)
x <- readLines(args[1])
x <- x[nzchar(x)]
h <- suppressWarnings(checkGeneSymbols(x, species = "human"))
lt <- alias2SymbolTable(x, species = "Hs")
out <- data.frame(symbol = x, hgnchelper_approved = h$Approved, hgnchelper = h$Suggested.Symbol,
                  limma_table = lt, stringsAsFactors = FALSE)
al <- toTable(org.Hs.egALIAS2EG); sy <- toTable(org.Hs.egSYMBOL)
al$symbol <- sy$symbol[match(al$gene_id, sy$gene_id)]
write.table(al, paste0(args[2], ".org_alias"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sy, paste0(args[2], ".org_symbol"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(out, args[2], sep = "\t", quote = FALSE, row.names = FALSE, na = "")
meta <- c(
  paste("HGNChelper", as.character(packageVersion("HGNChelper"))),
  paste("HGNChelper map rows", nrow(HGNChelper::hgnc.table)),
  paste("limma", as.character(packageVersion("limma"))),
  paste("org.Hs.eg.db", as.character(packageVersion("org.Hs.eg.db"))),
  paste("org.Hs.eg.db source", paste(capture.output(org.Hs.eg_dbInfo())[grepl("EGSOURCEDATE|ENTREZGENESOURCEDATE|Date", capture.output(org.Hs.eg_dbInfo()))], collapse = "; ")),
  paste("R", R.version.string))
writeLines(meta, paste0(args[2], ".meta"))
