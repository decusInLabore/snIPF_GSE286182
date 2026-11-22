## sc_base.R - R side of the single-cell base conventions (skill sc-rnaseq-base-skill).
## Seurat is used only when an R method is needed. Objects arrive from scanpy as .rds (sc_base.py
## anndata_to_seurat_rds); results go back as a CSV keyed by cell id - Seurat is NEVER converted back to AnnData.

## export selected meta.data columns (the results of the R package) for import into the AnnData object
export_seurat_results <- function(seu, cols, file, cell_col = "cell_id") {
  md <- seu@meta.data
  miss <- setdiff(cols, colnames(md)); if (length(miss)) stop("not in meta.data: ", paste(miss, collapse = ", "))
  out <- data.frame(cell_id = rownames(md), md[, cols, drop = FALSE], check.names = FALSE)
  names(out)[1] <- cell_col
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(out, file, row.names = FALSE)
  message("exported ", length(cols), " column(s) for ", nrow(out), " cells -> ", file)
  invisible(file)
}

## embeddings computed in R (e.g. a new reduction) can be exported the same way
export_seurat_reduction <- function(seu, reduction, file, dims = NULL, cell_col = "cell_id") {
  emb <- Seurat::Embeddings(seu, reduction); if (!is.null(dims)) emb <- emb[, dims, drop = FALSE]
  out <- data.frame(cell_id = rownames(emb), emb, check.names = FALSE); names(out)[1] <- cell_col
  utils::write.csv(out, file, row.names = FALSE); invisible(file)
}
