# The two samples of one series joined and compared by Seurat as shipped (docs/experiments/survey.md, "The opening
# example through the toolkits as shipped"; the rule is the docstring of opening_toolkits.py, which writes the inputs
# and reads what this writes).
#   Rscript opening_toolkits.R <folder>
# <folder> holds, per sample (older, newer), <sample>.mtx (features by cells, Matrix Market), <sample>.features.tsv
# and <sample>.cells.tsv (one name per line). Writes <folder>/markers.tsv (FindMarkers' table in its own order, with
# the feature's name), <folder>/features.tsv (each input feature beside the name Seurat gives it) and
# <folder>/session.json (the versions, and every message and warning the calls gave).
suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(jsonlite)
})
args <- commandArgs(trailingOnly = TRUE)
folder <- args[1]
said <- character(0)
keep <- function(expr) {
  withCallingHandlers(expr,
    message = function(m) { said <<- c(said, paste("message:", conditionMessage(m))); invokeRestart("muffleMessage") },
    warning = function(w) { said <<- c(said, paste("warning:", conditionMessage(w))); invokeRestart("muffleWarning") })
}
objects <- list()
named <- list()
for (role in c("older", "newer")) {
  m <- as(readMM(file.path(folder, paste0(role, ".mtx"))), "CsparseMatrix")
  feats <- readLines(file.path(folder, paste0(role, ".features.tsv")))
  cells <- readLines(file.path(folder, paste0(role, ".cells.tsv")))
  dimnames(m) <- list(feats, paste0(role, "_", cells))
  o <- keep(CreateSeuratObject(counts = m, project = role))
  named[[role]] <- data.frame(sample = role, input = feats, seurat = rownames(o), stringsAsFactors = FALSE)
  objects[[role]] <- o
}
obj <- keep(merge(x = objects[["older"]], y = objects[["newer"]]))
obj <- keep(NormalizeData(obj))
obj <- keep(JoinLayers(obj))
Idents(obj) <- "orig.ident"
markers <- keep(FindMarkers(obj, ident.1 = "older", ident.2 = "newer"))
out <- cbind(feature = rownames(markers), markers)
write.table(out, file.path(folder, "markers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, named), file.path(folder, "features.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
versions <- list(R = R.version.string, Seurat = as.character(packageVersion("Seurat")),
                 SeuratObject = as.character(packageVersion("SeuratObject")),
                 Matrix = as.character(packageVersion("Matrix")),
                 presto = requireNamespace("presto", quietly = TRUE),
                 limma = if (requireNamespace("limma", quietly = TRUE)) as.character(packageVersion("limma")) else "")
writeLines(toJSON(list(versions = versions, said = said, cells = as.list(table(obj$orig.ident)),
                       features = nrow(obj)), auto_unbox = TRUE, pretty = TRUE),
           file.path(folder, "session.json"))
