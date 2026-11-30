# Export genefu's signatures and its two small public cohorts as plain tables (no genefu install needed: the
# package's data files are read from its source tarball, extracted into <dir>).
# Usage: Rscript genefu_export.R <extracted genefu/data dir> <out dir>
args <- commandArgs(trailingOnly = TRUE)
d <- args[1]; out <- args[2]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
L <- function(f) { e <- new.env(); load(file.path(d, paste0(f, ".rda")), envir = e); e }
w <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
for (m in c("pam50", "pam50.robust")) {
  o <- get(m, L(m))
  w(data.frame(centroid_row = rownames(o$centroids), o$centroids, check.names = FALSE), paste0(m, "_centroids.tsv"))
  w(o$centroids.map, paste0(m, "_map.tsv"))
  writeLines(c(paste("method.cor", o$method.cor), paste("method.centroids", o$method.centroids), paste("std", o$std),
               paste("rescale.q", o$rescale.q), paste("mins", o$mins)), file.path(out, paste0(m, "_params.txt")))
}
w(get("sig.gene70", L("sig.gene70")), "sig.gene70.tsv")
w(get("sig.oncotypedx", L("sig.oncotypedx")), "sig.oncotypedx.tsv")
for (c in c("nkis", "vdxs")) {
  e <- L(c)
  w(get(paste0("annot.", c), e), paste0(c, "_annot.tsv"))
  x <- get(paste0("data.", c), e)
  w(data.frame(sample = rownames(x), x, check.names = FALSE), paste0(c, "_data.tsv"))
  w(data.frame(sample = rownames(get(paste0("demo.", c), e)), get(paste0("demo.", c), e), check.names = FALSE), paste0(c, "_demo.tsv"))
}
