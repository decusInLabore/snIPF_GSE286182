## glmgampoi_contrasts.R - R half of the sc-pseudobulk-dge-glmgampoi recipe (self-contained).
## Input (written by pseudobulk_dge.py::make_pseudobulk): <dir>/pb/counts.mtx (genes x pseudobulks), pb/genes.txt,
## pb/coldata.csv (pb_id, celltype_col, group, condition, sample, n_cells[, covariate]), contrasts.csv.
## Output: <dir>/dge_contrast_info.csv, <dir>/dge_results_long.csv (glmGamPoi::test_de columns + baseMean + contrast).
## Use:  Rscript glmgampoi_contrasts.R <dir> <min_cells> <min_samples> <covariate|NONE> <min_gene_count> <workers>
##   or: source("glmgampoi_contrasts.R"); run_glmgampoi_contrasts(dir, 10, 3, TRUE, 5, 8)
suppressMessages({ library(glmGamPoi); library(Matrix); library(BiocParallel) })

run_glmgampoi_contrasts <- function(dd, min_cells = 10, min_samples = 3, use_covariate = TRUE, min_gene_count = 5, workers = 4) {
  cnt <- as(readMM(file.path(dd, "pb", "counts.mtx")), "CsparseMatrix")
  rownames(cnt) <- readLines(file.path(dd, "pb", "genes.txt"))
  cd <- read.csv(file.path(dd, "pb", "coldata.csv"), stringsAsFactors = FALSE); colnames(cnt) <- cd$pb_id
  ctr <- read.csv(file.path(dd, "contrasts.csv"), stringsAsFactors = FALSE)
  has_cov <- use_covariate && "covariate" %in% names(cd)
  run_one <- function(i) {
    r <- ctr[i, ]
    m <- cd[cd$celltype_col == r$celltype_col & cd$group %in% c(r$group_a, r$group_b) & cd$n_cells >= min_cells, ]
    n_a <- sum(m$group == r$group_a); n_b <- sum(m$group == r$group_b)
    mode <- if ("mode" %in% names(m) && nrow(m)) m$mode[1] else "pseudobulk"
    n_bio_a <- if ("bio_sample" %in% names(m)) length(unique(m$bio_sample[m$group == r$group_a])) else n_a
    n_bio_b <- if ("bio_sample" %in% names(m)) length(unique(m$bio_sample[m$group == r$group_b])) else n_b
    info <- data.frame(contrast = r$contrast, mode = mode, n_replicates_a = n_a, n_replicates_b = n_b, n_bio_samples_a = n_bio_a,
                       n_bio_samples_b = n_bio_b, cells_a = sum(m$n_cells[m$group == r$group_a]),
                       cells_b = sum(m$n_cells[m$group == r$group_b]), status = "ok", design_used = NA)
    if (n_a < min_samples || n_b < min_samples) { info$status <- "skipped: < min samples per group"; return(list(info = info, res = NULL)) }
    y <- as.matrix(cnt[, m$pb_id, drop = FALSE]); y <- y[rowSums(y >= min_gene_count) >= min_samples, , drop = FALSE]
    m$grp <- factor(ifelse(m$group == r$group_a, "A", "B"), levels = c("B", "A"))
    rownames(m) <- m$pb_id                                     # REQUIRED: design rows must match count columns
    if (isTRUE(as.logical(r$paired))) {
      pc <- if ("bio_sample" %in% names(m)) "bio_sample" else "sample"     # pair by the biological sample
      shared <- intersect(m[[pc]][m$grp == "A"], m[[pc]][m$grp == "B"])
      m <- m[m[[pc]] %in% shared, ]; y <- y[, m$pb_id, drop = FALSE]
      if (length(shared) < min_samples) { info$status <- "skipped: < min paired samples"; return(list(info = info, res = NULL)) }
      X <- model.matrix(~ factor(m[[pc]]) + grp, data = m); info$design_used <- "~ sample + group (paired)"
    } else if (has_cov && length(unique(m$covariate)) > 1) {
      X <- model.matrix(~ grp + factor(covariate), data = m); info$design_used <- "~ group + covariate"
      if (qr(X)$rank < ncol(X)) { X <- model.matrix(~ grp, data = m); info$design_used <- "~ group (covariate confounded)" }
    } else { X <- model.matrix(~ grp, data = m); info$design_used <- "~ group" }
    stopifnot(identical(rownames(X), colnames(y)))
    fit <- glm_gp(y, design = X, size_factors = "normed_sum", on_disk = FALSE)
    res <- test_de(fit, contrast = grpA)                       # quasi-likelihood F test, A (numerator) vs B
    res$baseMean <- rowMeans(t(t(y) / fit$size_factors)); res$contrast <- r$contrast
    list(info = info, res = res)
  }
  out <- bplapply(seq_len(nrow(ctr)), function(i) tryCatch(run_one(i), error = function(e) list(
    info = data.frame(contrast = ctr$contrast[i], mode = NA, n_replicates_a = NA, n_replicates_b = NA, n_bio_samples_a = NA,
                      n_bio_samples_b = NA, cells_a = NA, cells_b = NA,
                      status = paste("error:", conditionMessage(e)), design_used = NA), res = NULL)),
    BPPARAM = MulticoreParam(workers = max(1, workers)))
  info <- do.call(rbind, lapply(out, `[[`, "info")); res <- do.call(rbind, lapply(out, `[[`, "res"))
  write.csv(info, file.path(dd, "dge_contrast_info.csv"), row.names = FALSE)
  if (!is.null(res)) write.csv(res, file.path(dd, "dge_results_long.csv"), row.names = FALSE)
  cat("glmGamPoi", as.character(packageVersion("glmGamPoi")), ":", sum(info$status == "ok"), "of", nrow(info), "contrasts tested\n")
  if (sum(info$status == "ok") == 0) stop("no contrast could be tested - see dge_contrast_info.csv")
  invisible(info)
}

if (!interactive() && length(commandArgs(trailingOnly = TRUE)) >= 1) {
  a <- commandArgs(trailingOnly = TRUE)
  run_glmgampoi_contrasts(a[1], as.integer(a[2]), as.integer(a[3]), a[4] != "NONE", as.integer(a[5]), as.integer(a[6]))
}
