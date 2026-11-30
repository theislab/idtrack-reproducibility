# The toolkit's shipped cell-cycle lists, side by side, from the installed package (its version is written).
# Usage: Rscript seurat_cc.R <out.tsv>
suppressMessages(library(Seurat))
data(cc.genes); data(cc.genes.updated.2019)
o <- do.call(rbind, lapply(c("s.genes", "g2m.genes"), function(k)
  data.frame(phase = k, position = seq_along(cc.genes[[k]]), cc_genes = cc.genes[[k]],
             cc_genes_updated_2019 = cc.genes.updated.2019[[k]])))
a <- commandArgs(trailingOnly = TRUE)
write.table(o, a[1], sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(paste("Seurat", as.character(packageVersion("Seurat"))), paste0(a[1], ".meta"))
