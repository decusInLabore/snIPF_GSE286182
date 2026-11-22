## milo_da.R - R half of sc-milo-differential-abundance (self-contained). source() then run_milo(...).
## Input (milo_io.py::write_inputs): milo_input_cells.csv, milo_input_embedding.csv, milo_sample_sheet.csv in `dir`.
## Output: milo_da_results.csv (testNhoods + annotation + groups + nhood_size + index_cell), milo_nhood_graph_edges.csv,
##         milo_parameters.csv.
suppressPackageStartupMessages({ library(miloR); library(SingleCellExperiment); library(BiocParallel); library(data.table)
                                 library(Matrix); library(igraph) })

run_milo <- function(dir, k = 50, d = 30, prop = 0.05, numerator, denominator, covariates = character(0), alpha = 0.1,
                     mixed = 0.7, max_lfc_delta = 2, n_cpu = 4, seed = 42) {
  set.seed(seed); t0 <- Sys.time()
  ## barcodes may contain '|': fread would auto-detect it as separator -> always sep = ","
  cells <- as.data.frame(fread(file.path(dir, "milo_input_cells.csv"), sep = ",", colClasses = "character")); rownames(cells) <- cells$barcode
  e <- fread(file.path(dir, "milo_input_embedding.csv"), sep = ",", colClasses = list(character = 1))
  bc <- e[[1]]; e[[1]] <- NULL; emb <- as.matrix(e); rownames(emb) <- bc
  stopifnot(setequal(rownames(emb), cells$barcode)); emb <- emb[cells$barcode, , drop = FALSE]
  dummy <- sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(1L, nrow(cells)), dimnames = list("dummy_gene", cells$barcode))
  milo <- Milo(SingleCellExperiment(assays = list(counts = dummy), colData = DataFrame(cells), reducedDims = list(EMB = emb)))
  d <- min(d, ncol(emb))
  milo <- buildGraph(milo, k = k, d = d, reduced.dim = "EMB", BPPARAM = MulticoreParam(n_cpu))
  milo <- makeNhoods(milo, prop = prop, k = k, d = d, refined = TRUE, reduced_dims = "EMB", refinement_scheme = "reduced_dim")
  milo <- countCells(milo, meta.data = as.data.frame(colData(milo)), samples = "sampleName")
  milo <- buildNhoodGraph(milo); nh_size <- colSums(nhoods(milo))
  sheet <- read.csv(file.path(dir, "milo_sample_sheet.csv"), stringsAsFactors = FALSE); rownames(sheet) <- sheet$sampleName
  nc <- nhoodCounts(milo); sheet <- sheet[colnames(nc), , drop = FALSE]
  sheet$group <- factor(sheet$group, levels = c(denominator, numerator)); for (cv in covariates) sheet[[cv]] <- factor(sheet[[cv]])
  forms <- list(as.formula(paste("~ 0 + group", paste0(if (length(covariates)) " + ", paste(covariates, collapse = " + ")))), ~ 0 + group)
  form <- NULL
  for (f in forms) { mm <- model.matrix(f, sheet); if (qr(mm)$rank == ncol(mm) && nrow(mm) > ncol(mm)) { form <- f; break } }
  stopifnot(!is.null(form)); con <- sprintf("group%s - group%s", numerator, denominator)
  da <- testNhoods(milo, design = form, design.df = sheet, model.contrasts = con, fdr.weighting = "graph-overlap", reduced.dim = "EMB")
  da <- annotateNhoods(milo, da, coldata_col = "celltype")
  da$celltype_majority <- da$celltype; da$celltype <- ifelse(da$celltype_fraction < mixed, "Mixed", da$celltype)
  grp <- "groupNhoods(da.fdr = alpha)"
  g <- tryCatch(groupNhoods(milo, da, da.fdr = alpha, max.lfc.delta = max_lfc_delta), error = function(e) e)
  if (inherits(g, "error") || all(is.na(g$NhoodGroup))) { g <- groupNhoods(milo, da, da.fdr = 1, max.lfc.delta = max_lfc_delta); grp <- "groupNhoods(da.fdr = 1) [fallback]" }
  da <- g; da$DA <- ifelse(!is.na(da$SpatialFDR) & da$SpatialFDR < alpha, ifelse(da$logFC > 0, "up", "down"), "n.s.")
  da$nhood_size <- nh_size[da$Nhood]; da$index_cell <- colnames(milo)[unlist(nhoodIndex(milo))][da$Nhood]
  write.csv(da, file.path(dir, "milo_da_results.csv"), row.names = FALSE)
  gr <- nhoodGraph(milo)
  ord <- if (!is.null(V(gr)$name)) match(V(gr)$name, colnames(nhoods(milo))) else seq_len(vcount(gr)); if (anyNA(ord)) ord <- seq_len(vcount(gr))
  ed <- igraph::ends(gr, E(gr), names = FALSE)
  write.csv(data.frame(from = ord[ed[, 1]], to = ord[ed[, 2]], weight = if (is.null(E(gr)$weight)) 1 else E(gr)$weight),
            file.path(dir, "milo_nhood_graph_edges.csv"), row.names = FALSE)
  params <- data.frame(parameter = c("cells", "samples", "k", "d", "prop", "neighbourhoods", "median_nhood_size", "mean_nhood_size",
                                     "design", "contrast", "grouping", "DA_up", "DA_down", "minutes"),
                       value = c(ncol(milo), ncol(nc), k, d, prop, ncol(nhoods(milo)), median(nh_size), round(mean(nh_size), 1),
                                 paste(deparse(form), collapse = ""), con, grp, sum(da$DA == "up"), sum(da$DA == "down"),
                                 round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)))
  write.csv(params, file.path(dir, "milo_parameters.csv"), row.names = FALSE); print(params); invisible(da)
}
