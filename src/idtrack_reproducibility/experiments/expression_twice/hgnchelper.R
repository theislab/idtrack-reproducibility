# The symbol updater of the expression experiment (docs/experiments/expression_twice.md, "Routes").
#
# Usage: Rscript hgnchelper.R <symbols.txt> <out.tsv>
#   symbols.txt: one symbol per line; out.tsv: symbol, approved, suggested (`;`-joined), version, map date.
#
# HGNChelper's checkGeneSymbols(<symbols>, species = "human") with the map bundled in the package, as its documentation
# says: each symbol to its approved symbol (several where HGNChelper suggests several, written "///").
suppressPackageStartupMessages(library(HGNChelper))
args <- commandArgs(trailingOnly = TRUE)
x <- readLines(args[1])
ck <- suppressWarnings(checkGeneSymbols(x, species = "human"))
sug <- vapply(ck$Suggested.Symbol, function(s) if (is.na(s)) "" else paste(trimws(strsplit(s, "///", fixed = TRUE)[[1]]), collapse = ";"), character(1))
out <- data.frame(symbol = x, approved = ck$Approved, suggested = unname(sug),
                  version = as.character(packageVersion("HGNChelper")), stringsAsFactors = FALSE)
write.table(out, args[2], sep = "\t", quote = FALSE, row.names = FALSE)
