# Export the genes of a chromatin tool's gene annotation (an R data file holding a list with a GRanges `genes`) as a
# table: seqnames, start, end, strand and the genes' metadata columns (the NCBI gene id and the symbol).
# Usage: Rscript export.R <annotation .rda> <object name> <out .tsv>
suppressPackageStartupMessages(library(GenomicRanges))
a <- commandArgs(trailingOnly = TRUE)
e <- new.env()
load(a[1], envir = e)
g <- get(a[2], envir = e)$genes
df <- data.frame(seqnames = as.character(seqnames(g)), start = start(g), end = end(g), strand = as.character(strand(g)),
                 as.data.frame(mcols(g)), stringsAsFactors = FALSE)
write.table(df, a[3], sep = "\t", quote = FALSE, row.names = FALSE)
cat(a[2], "genes", nrow(df), "\n")
