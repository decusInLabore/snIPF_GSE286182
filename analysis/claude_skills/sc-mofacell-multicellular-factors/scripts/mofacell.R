## mofacell.R - R parts of sc-mofacell-multicellular-factors (self-contained).
## edger_markers(): background markers, each cell type vs mean of the rest (pseudobulk of ALL cell types).
## covariate_heatmap(): ComplexHeatmap of sample covariates (annotation-only heatmap).
suppressPackageStartupMessages({ library(edgeR); library(limma) })

edger_markers <- function(pb_counts_csv, pb_meta_csv, marker_csv, fdr = 0.01, lfc = 1, method = "voom") {
  ## method "voom" (limma; minutes) or "edgeR" (QL, template; > 2 h for ~900 profiles x ~110 coefficients)
  cnt <- as.matrix(read.csv(pb_counts_csv, row.names = 1, check.names = FALSE)); meta <- read.csv(pb_meta_csv, row.names = 1, check.names = FALSE)
  meta <- meta[colnames(cnt), ]; ct <- factor(make.names(meta$clusterName)); smp <- factor(meta$sampleName)
  y <- DGEList(cnt, group = ct); y <- y[filterByExpr(y, group = ct), , keep.lib.sizes = FALSE]; y <- calcNormFactors(y, method = "TMM")
  design <- model.matrix(~ 0 + ct + smp); colnames(design) <- sub("^ct", "", colnames(design))
  lv <- levels(ct); res <- list()
  if (method == "edgeR") { y <- estimateDisp(y, design); fit <- glmQLFit(y, design, robust = TRUE)
  } else { fit <- lmFit(voom(y, design), design) }   # voom: eBayes runs after contrasts.fit, per contrast
  for (k in lv) {
    w <- setNames(rep(-1 / (length(lv) - 1), length(lv)), lv); w[k] <- 1; con <- c(w, rep(0, ncol(design) - length(lv)))
    tt <- if (method == "edgeR") topTags(glmQLFTest(fit, contrast = con), n = Inf)$table else {
      x <- topTable(eBayes(contrasts.fit(fit, matrix(con, ncol = 1, dimnames = list(colnames(design), k))), robust = TRUE), coef = 1, number = Inf, sort.by = "none")
      data.frame(logFC = x$logFC, logCPM = x$AveExpr, F = x$t^2, PValue = x$P.Value, FDR = x$adj.P.Val, row.names = rownames(x)) }
    tt$gene <- rownames(tt); tt$clusterName <- unique(meta$clusterName[make.names(meta$clusterName) == k]); res[[k]] <- tt
  }
  res <- do.call(rbind, res); res$marker <- res$FDR < fdr & res$logFC > lfc
  write.csv(res, marker_csv, row.names = FALSE); invisible(res)
}

covariate_heatmap <- function(cov_csv, fig_stem, groups, split_col, sample_col = "sampleName", cat_cols = list(), width = NULL, height = 9) {
  ## groups: named list of covariate blocks, e.g. list(design = c("meta_Diagnosis", "meta_Dataset"), technical = c("cells_postQC"))
  ## cat_cols: optional named list of named colour vectors for categorical covariates; numeric ones get white -> colour ramps
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize); library(RColorBrewer) })
  d <- read.csv(cov_csv, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "nan")); n <- nrow(d)
  vars <- unlist(groups); pal <- c(brewer.pal(8, "Set2"), brewer.pal(8, "Dark2"), brewer.pal(12, "Set3")); cols <- list()
  for (v in vars) {
    x <- d[[v]]
    if (!is.null(cat_cols[[v]])) cols[[v]] <- cat_cols[[v]]
    else if (is.numeric(x)) { r <- range(x, na.rm = TRUE); if (diff(r) == 0) r <- r + c(-1, 1); cols[[v]] <- colorRamp2(r, c("#FFFFFF", "#4066AA")) }
    else { lv <- sort(unique(x[!is.na(x)])); cols[[v]] <- setNames(pal[seq_along(lv)], lv) }
  }
  gaps <- rep(0.6, length(vars)); gaps[cumsum(lengths(groups))[-length(groups)]] <- 3
  args <- lapply(vars, function(v) d[[v]]); names(args) <- vars
  ha <- do.call(HeatmapAnnotation, c(args, list(col = cols, na_col = "#FFFFFF", border = TRUE, gap = unit(gaps, "mm"),
        annotation_name_side = "left", annotation_name_gp = gpar(fontsize = 9), simple_anno_size = unit(4, "mm"))))
  hm <- Heatmap(matrix(nrow = 0, ncol = n, dimnames = list(NULL, d[[sample_col]])), top_annotation = ha, column_split = d[[split_col]],
                cluster_columns = FALSE, show_column_names = TRUE, column_names_gp = gpar(fontsize = 6), column_gap = unit(3, "mm"))
  w <- if (is.null(width)) 10 + 0.11 * n else width
  for (dev in c("pdf", "png")) {
    if (dev == "pdf") pdf(paste0(fig_stem, ".pdf"), width = w, height = height) else png(paste0(fig_stem, ".png"), width = w, height = height, units = "in", res = 150)
    draw(hm, merge_legends = TRUE, padding = unit(c(2, 30, 2, 25), "mm")); invisible(dev.off())
  }
}
