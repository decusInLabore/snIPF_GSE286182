# 08_discovery H01.a / H04.a check: patient-level glmGamPoi IPF vs Control per cell type, identical to book
# 03_dge_analysis (01_dge_pseudobulk: >= 10 nuclei per pseudobulk, >= 3 patients per group, keep genes with >= 5
# counts in >= 3 pseudobulks, size_factors normed_sum, QL F test). Usage: Rscript 04_glmgampoi_patient.R <dir>
suppressMessages({library(glmGamPoi); library(Matrix); library(BiocParallel)})
dd <- commandArgs(TRUE)[1]; MINC <- 10; MINS <- 3
cnt <- as(readMM(file.path(dd, "pb", "counts.mtx")), "CsparseMatrix")
rownames(cnt) <- readLines(file.path(dd, "pb", "genes.txt"))
cd <- read.csv(file.path(dd, "pb", "coldata.csv"), stringsAsFactors = FALSE); colnames(cnt) <- cd$pb_id
ctr <- read.csv(file.path(dd, "contrasts.csv"), stringsAsFactors = FALSE)
run_contrast <- function(i) {
  r <- ctr[i, ]
  sel <- cd$group %in% c(r$group_a, r$group_b) & cd$n_cells >= MINC
  m <- cd[sel, ]; n_a <- sum(m$group == r$group_a); n_b <- sum(m$group == r$group_b)
  info <- data.frame(contrast = r$contrast, n_samples_a = n_a, n_samples_b = n_b, status = "ok", n_genes_tested = NA)
  if (n_a < MINS || n_b < MINS) { info$status <- "skipped"; return(list(info = info, res = NULL)) }
  y <- as.matrix(cnt[, m$pb_id, drop = FALSE]); y <- y[rowSums(y >= 5) >= MINS, , drop = FALSE]
  m$grp <- factor(ifelse(m$group == r$group_a, "A", "B"), levels = c("B", "A")); rownames(m) <- m$pb_id
  X <- model.matrix(~ grp, data = m); stopifnot(identical(rownames(X), colnames(y)))
  fit <- glm_gp(y, design = X, size_factors = "normed_sum", on_disk = FALSE)
  res <- test_de(fit, contrast = grpA); res$baseMean <- rowMeans(t(t(y) / fit$size_factors)); res$contrast <- r$contrast
  info$n_genes_tested <- nrow(y); list(info = info, res = res)
}
out <- bplapply(seq_len(nrow(ctr)), run_contrast,
                BPPARAM = MulticoreParam(workers = max(1, min(8, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))))))
info <- do.call(rbind, lapply(out, `[[`, "info")); res <- do.call(rbind, lapply(out, `[[`, "res"))
names(res)[names(res) == "name"] <- "gene"; names(res)[names(res) == "lfc"] <- "logFC"; names(res)[names(res) == "adj_pval"] <- "padj"
write.csv(info, file.path(dd, "dge_contrast_info.csv"), row.names = FALSE)
write.csv(res, file.path(dd, "dge_results_long.csv"), row.names = FALSE)
cat(dd, ": glmGamPoi", as.character(packageVersion("glmGamPoi")), ":", sum(info$status == "ok"), "contrasts\n")
