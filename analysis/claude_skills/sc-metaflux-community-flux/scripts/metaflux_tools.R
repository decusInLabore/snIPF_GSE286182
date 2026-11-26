## metaflux_tools.R - METAFlux single-cell (community) pipeline for one sample, Seurat-independent
## (skill sc-metaflux-community-flux). Uses METAFlux (KChen-lab, c904a9c) for the
## reaction scores (calculate_reaction_score) and the community QP (compute_sc_flux, OSQP).
## Differences to the package wrappers, results unchanged:
##  * bootstrap means are computed from the log-normalised matrix directly (the package's calculate_avg_exp uses Seurat 4
##    slots, `@assays$RNA@counts`, which fail on Seurat 5 objects). Per-cell normalisation does not depend on the
##    resample, so the mean of a bootstrap = log1p(mean(expm1(lognorm))) of the drawn cells (Seurat AverageExpression).
##  * compute_sc_flux tests sum(fraction) != 1 exactly; floating-point fractions can fail that test, so the check is
##    replaced by a tolerance of 1e-8 (body of the package function otherwise unchanged).
suppressMessages({library(Matrix); library(METAFlux); library(osqp); library(stringi); library(SeuratObject)})

boot_means <- function(X, groups, n_boot, seed) {
  ## X: genes x cells (log-normalised, dgCMatrix); groups: factor (cells); returns genes x (n_boot * n_groups),
  ## columns ordered bootstrap-major: b1:g1..gn, b2:g1..gn, ... (layout expected by compute_sc_flux)
  set.seed(seed)
  E <- X; E@x <- expm1(E@x)                       # back to normalised counts
  lv <- levels(groups); idx <- split(seq_along(groups), groups)
  out <- vector("list", n_boot)
  for (b in seq_len(n_boot)) {
    W <- Matrix(0, ncol(X), length(lv), sparse = TRUE)
    for (g in seq_along(lv)) {
      s <- idx[[lv[g]]]; d <- s[sample.int(length(s), length(s), replace = TRUE)]
      tb <- table(d); W[as.integer(names(tb)), g] <- as.numeric(tb) / length(s)
    }
    M <- as.matrix(E %*% W); M <- log1p(M)
    colnames(M) <- paste0(lv, "_b", b); out[[b]] <- M
  }
  do.call(cbind, out)
}

compute_sc_flux_tol <- local({
  f <- METAFlux::compute_sc_flux
  b <- body(f)
  b[[2]] <- quote(if (abs(sum(fraction) - 1) > 1e-08) stop("Sum of fractions must be equal to 1"))
  body(f) <- b
  environment(f) <- asNamespace("METAFlux")
  f
})

run_sample <- function(sample, in_dir, out_dir, medium = "human_blood", n_boot = 50, seed = 1) {
  t0 <- Sys.time()
  X <- readMM(file.path(in_dir, "X.mtx.gz")); X <- as(X, "CsparseMatrix")
  genes <- readLines(file.path(in_dir, "genes.txt")); cells <- read.csv(file.path(in_dir, "cells.csv"))
  rownames(X) <- genes
  lv <- readLines(file.path(in_dir, "groups.txt"))       # compartments in model order (present in this sample)
  grp <- factor(cells$group, levels = lv)
  stopifnot(ncol(X) == nrow(cells), !anyNA(grp))
  frac <- as.numeric(table(grp)) / length(grp); names(frac) <- lv
  mean_exp <- boot_means(X, grp, n_boot, seed)
  scores <- suppressMessages(calculate_reaction_score(data = mean_exp))
  med <- get(data(list = medium, package = "METAFlux", envir = environment()))
  flux <- compute_sc_flux_tol(num_cell = length(lv), fraction = frac, fluxscore = scores, medium = med)
  flux <- as.matrix(flux)
  cbrt <- function(x) sign(x) * abs(x)^(1/3)
  ## reaction rows: "celltype <i> <reaction>" (i = position in lv) and "external_medium <reaction>"
  rn <- rownames(flux)
  grp_of <- ifelse(startsWith(rn, "external_medium"), "community", lv[suppressWarnings(as.integer(sub("^celltype (\\d+) .*", "\\1", rn)))])
  reaction <- sub("^(celltype \\d+|external_medium) ", "", rn)
  summ <- data.frame(sample = sample, group = grp_of, reaction = reaction,
                     flux_mean = rowMeans(flux), flux_sd = apply(flux, 1, sd),
                     cbrt_mean = rowMeans(cbrt(flux)), cbrt_sd = apply(cbrt(flux), 1, sd))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(summ, file.path(out_dir, "flux_summary.csv.gz"))
  ex <- grepl("internal_medium|external_medium", rn)              # exchange reactions: keep every bootstrap
  data.table::fwrite(data.table::data.table(row = rn[ex], flux[ex, , drop = FALSE]), file.path(out_dir, "exchange_bootstrap.csv.gz"))
  info <- list(sample = sample, groups = lv, fractions = frac, n_cells = as.list(table(grp)), n_boot = n_boot, seed = seed,
               medium = medium, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")),
               metabolic_genes_found = round(mean(rownames(METAFlux:::gene_num) %in% genes) * 100, 1))
  jsonlite::write_json(info, file.path(out_dir, "run_info.json"), auto_unbox = TRUE, digits = NA)
  cat(sprintf("%s: %d compartments, %d cells, %d bootstraps, %.1f min\n", sample, length(lv), ncol(X), n_boot, info$minutes))
  invisible(summ)
}
