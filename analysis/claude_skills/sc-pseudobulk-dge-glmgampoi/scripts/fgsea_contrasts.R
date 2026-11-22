## fgsea_contrasts.R - preranked GSEA per contrast (sc-pseudobulk-dge-glmgampoi, self-contained).
## Input: <dir>/dge_results_long_annotated.csv (gene, logFC, contrast); collections CSV with columns label, file (GMT path).
## Output: <dir>/fgsea_results.csv.  Use: Rscript fgsea_contrasts.R <dir> <collections.csv> [min_size] [max_size]
## GMT export example: m <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")   # msigdbr >= 10: 'collection'
suppressMessages({ library(fgsea); library(data.table); library(BiocParallel) })
run_fgsea_contrasts <- function(dd, collections_csv, min_size = 15, max_size = 500, seed = 42) {
  res <- fread(file.path(dd, "dge_results_long_annotated.csv")); cols <- fread(collections_csv); set.seed(seed); out <- list()
  for (k in seq_len(nrow(cols))) {
    pw <- gmtPathways(cols$file[k])
    for (cn in unique(res$contrast)) {
      d <- res[contrast == cn & is.finite(logFC)]; r <- setNames(d$logFC, d$gene); r <- r[!duplicated(names(r))]
      f <- fgsea(pathways = pw, stats = r, minSize = min_size, maxSize = max_size, BPPARAM = SerialParam())
      if (nrow(f)) { f$contrast <- cn; f$collection <- cols$label[k]; f$leadingEdge <- vapply(f$leadingEdge, paste, "", collapse = ","); out[[length(out) + 1]] <- f }
    }
  }
  fg <- if (length(out)) rbindlist(out) else data.table(pathway = character(), pval = numeric(), padj = numeric(), NES = numeric(), contrast = character())
  fwrite(fg, file.path(dd, "fgsea_results.csv")); cat("fgsea", as.character(packageVersion("fgsea")), ":", nrow(fg), "tests\n"); invisible(fg)
}
if (!interactive() && length(commandArgs(trailingOnly = TRUE)) >= 2) {
  a <- commandArgs(trailingOnly = TRUE)
  run_fgsea_contrasts(a[1], a[2], if (length(a) > 2) as.integer(a[3]) else 15, if (length(a) > 3) as.integer(a[4]) else 500)
}
