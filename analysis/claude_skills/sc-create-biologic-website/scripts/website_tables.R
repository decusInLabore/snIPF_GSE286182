## website_tables.R - BioLOGIC data object (Obio) and the website tables of a single-cell project
## (skill sc-create-biologic-website). Self-contained: Seurat, dplyr, biologicSeqTools2, data.table, jsonlite, yaml.
##   source("scripts/website_tables.R")
##   P   <- yaml::read_yaml("params.yaml")$website
##   OsC <- readRDS("viewer_seurat.rds")            # cleaned, log-normalised Seurat object (skill sc-biologic-viewer-shinyapp)
##   pw  <- read_db_password(P)
##   Obio <- build_obio(P, OsC)                      # table names <project_id>_PCA / _sc_rna_seq_table / _cat_reference_db_table
##   Obio <- add_average_expression(Obio, OsC)
##   upload_cell_table(Obio, OsC, pw)
##   Obio <- build_gene_table(Obio, OsC, dge_csv = "biologic_dge_table.csv", dge_cols_csv = "biologic_dge_columns.csv")
##   upload_gene_table(Obio, pw); upload_category_table(Obio, pw)
##   write_settings_json(Obio, OsC, "settings.json", default_x, default_y)
suppressMessages({library(Seurat); library(dplyr); library(biologicSeqTools2)})

read_db_password <- function(P) as.vector(read.delim(P$db_password_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)[1, 1])

build_obio <- function(P, OsC, work_dir = paste0(getwd(), "/")) {
  dbDetailList <- list(primDataDB = P$data_db, ref.cat.db = P$ref_cat_db, db.user = P$db_user, host = P$db_host, port = as.integer(P$db_port))
  pd <- list(folder = paste0(normalizePath(P$project_folder), "/"), lab.categories.table = P$lab_categories_table,
    experiment.type = "sc_rna_seq", species = P$species, release = P$release, project_id = P$project_id, labname = P$lab_name,
    count.table.headline = "lg10 Expr for all Samples", count.table.sidelabel = "lg10 Expr", heamap.headline.text = "Heatmap: Row-averaged Expr")
  html <- paste0(pd$folder, "html_local/")
  s <- sort(unique(OsC$sampleName))
  Obio <- new("bioLOGIC",
    clusterSigEnrichmentList = list("GO-MF" = "mysigdb_c5_MF", "Pathways" = "mysigdb_c2_1329_canonical_pathways", "Hallmarks" = "mysigdb_h_hallmarks"),
    documentationParams = list(title = P$title, subtitle = P$subtitle, abstract = P$description),
    dbDetailList = dbDetailList, projectDetailList = pd,
    sampleDetailList = setNames(lapply(s, function(x) list(type = "scRNAseq")), s),
    referenceTableList = P$reference_tables,
    scDetailList = list(scIntegrationMethod = "integrated", primReduction = "umap"),
    parameterList = c(pd[c("lab.categories.table", "folder", "experiment.type", "species", "release", "project_id", "labname",
        "count.table.headline", "count.table.sidelabel", "heamap.headline.text")],
      list(db.user = P$db_user, host = P$db_host, singleCellPercExpressedMinCutOff = 2, localWorkDir = work_dir,
           workdir = work_dir, html_local = html, html_local_dir = html)))
  Obio <- setMountingPoint(Obio); Obio <- setAnalysisPaths(Obio)
  Obio <- setCrickGenomeAndGeneNameTable(Obio); Obio <- setDataBaseParameters(Obio)
  stopifnot(all(startsWith(c(Obio@parameterList$rnaseqdbTableName, Obio@parameterList$PCAdbTableName,
                             Obio@parameterList$cat.ref.db.table), paste0(P$project_id, "_"))))
  Obio
}

.avg_by <- function(obj, ident) {
  Idents(obj) <- ident
  ca <- AggregateExpression(obj, return.seurat = TRUE, verbose = FALSE)
  df <- data.frame(ca@assays$RNA$data, check.names = TRUE)
  df <- df[, sort(names(df)), drop = FALSE]; df[["gene"]] <- rownames(df)
  names(df) <- gsub("\\.", "_", names(df)); df
}

add_average_expression <- function(Obio, OsC, max_cluster_sample_cols = 100) {
  OsC$all <- "all"; OsC@meta.data[1:2, "all"] <- "fix"           # AggregateExpression needs >= 2 groups
  dfAll <- .avg_by(OsC, "all"); dfAll$fix <- NULL; OsC$all <- "all"
  Obio@dataTableList[["dfAvglg10ExprAll"]] <- dfAll
  Obio@dataTableList[["dfAvglg10ExprPerCluster"]] <- .avg_by(OsC, "clusterName")
  Obio@dataTableList[["dfAvglg10ExprBySample"]] <- .avg_by(OsC, "sampleName")
  if (length(unique(paste(OsC$clusterName, OsC$sampleName))) <= max_cluster_sample_cols) {
    OsC$cluster_sample <- paste0(OsC$clusterName, "_", OsC$sampleName)
    Obio@dataTableList[["dfAvglg10ExprByClusterBySample"]] <- .avg_by(OsC, "cluster_sample")
  } else Obio@dataTableList[["dfAvglg10ExprByClusterBySample"]] <- Obio@dataTableList[["dfAvglg10ExprPerCluster"]]
  OsC <- FindVariableFeatures(OsC, nfeatures = 2000, verbose = FALSE)
  Obio@dataTableList$referenceList <- list(integrated_top2000var = VariableFeatures(OsC))
  Obio
}

.upload <- function(Obio, pw, table, df, index = NULL) {
  upload.datatable.to.database(host = Obio@dbDetailList$host, port = Obio@dbDetailList$port, user = Obio@dbDetailList$db.user,
    password = pw, prim.data.db = Obio@dbDetailList$primDataDB, dbTableName = table, df.data = df,
    db.col.parameter.list = inferDBcategories(df), new.table = TRUE, cols2Index = index)
  killDbConnections()
  cat("uploaded", nrow(df), "rows x", ncol(df), "columns to", Obio@dbDetailList$primDataDB, ".", table, "\n")
}

upload_cell_table <- function(Obio, OsC, pw) {
  d <- OsC@meta.data
  d$sample_group <- d$clusterName; d$sample_group_colors <- d$clusterColor
  pos <- grep("integrated_|snn_", names(d)); if (length(pos)) d <- d[, -pos]
  names(d) <- gsub("\\.", "_", names(d)); d <- d[, !duplicated(names(d))]
  .upload(Obio, pw, Obio@parameterList$PCAdbTableName, d)
}

## gene table: annotation + norm_counts per cell type + percent expressing + add_counts (all, per sample) + DGE columns
build_gene_table <- function(Obio, OsC, dge_csv = NULL, dge_cols_csv = NULL) {
  Obio <- addGeneAnnotation(Obio)
  anno <- Obio@dfGeneAnnotation; col <- Obio@parameterList$geneIDcolumn
  jg <- function(a, b) { a <- dplyr::full_join(a, b, by = setNames("gene", col)); a[is.na(a)] <- 0; a }
  pc <- Obio@dataTableList$dfAvglg10ExprPerCluster
  nc <- pc; names(nc) <- paste0("norm_counts_Avg_log10_Expr_", names(nc)); names(nc)[names(nc) == "norm_counts_Avg_log10_Expr_gene"] <- "gene"
  anno <- unique(anno[anno[, col] %in% unique(nc$gene), ])
  db <- jg(anno, nc)
  l2 <- pc; rownames(l2) <- l2$gene; l2$gene <- NULL; l2 <- l2[apply(l2, 1, mean) != 0, ]
  l2 <- data.frame(t(apply(l2, 1, function(x) log2(x / mean(x))))); l2[l2 == -Inf] <- 0
  names(l2) <- paste0("Avg_log10_Expr_Sc_", names(l2)); l2$gene <- rownames(l2); db <- jg(db, l2)
  m <- OsC[["RNA"]]$data
  db <- dplyr::full_join(db, data.frame(gene = rownames(m), count_cut_off = round(Matrix::rowSums(m > 0) / ncol(m) * 100, 1)), by = setNames("gene", col))
  for (nm in c("dfAvglg10ExprAll", "dfAvglg10ExprBySample")) {
    a <- Obio@dataTableList[[nm]]; names(a) <- paste0("add_counts_Avg_log10_Expr_", names(a))
    names(a)[names(a) == "add_counts_Avg_log10_Expr_gene"] <- "gene"; db <- jg(db, a)
  }
  if (!is.null(dge_csv)) {
    dge <- as.data.frame(data.table::fread(dge_csv, sep = ","))           # explicit sep (barcodes / names may contain '|')
    bc <- as.data.frame(data.table::fread(dge_cols_csv, sep = ","))
    if (!all(bc$ma %in% names(dge))) stop("MA columns missing: compute them with biologic_names.ma_columns() and merge into the DGE table")
    dge[is.na(dge)] <- 0
    db <- dplyr::left_join(db, dge, by = setNames("gene", col))
    for (p in grep("_padj_", names(dge), value = TRUE)) db[[p]][is.na(db[[p]])] <- 1
  }
  db[is.na(db)] <- 0
  db$contrast_X_logFC_Expressed_in_N_Percent_Cells <- db$count_cut_off
  db$logFC_cut_off <- 0
  hv <- as.vector(Obio@dataTableList$referenceList$integrated_top2000var)
  hv <- hv[hv %in% db[db$count_cut_off > Obio@parameterList$singleCellPercExpressedMinCutOff, col]]
  db[db[, col] %in% hv, "logFC_cut_off"] <- 1
  db <- db[db[, col] != 0 & db[, col] != "", ]
  Obio@databaseTable <- datatable.to.website.ptm(df.data = db, gene.id.column = col, heatmap.genes = "", n.cluster.genes = 2000,
    count.data = FALSE, logFC.cut.off = 1, selector4heatmap.cols = "Avg_log10_Expr_Sc", heatmap.preprocessing = "none",
    hm.cut.off = 3, n.hm.cluster = 10, count.cut.off.filter = 0)
  rm <- grep("^Avg_log10_Expr_Sc_", names(Obio@databaseTable)); if (length(rm)) Obio@databaseTable <- Obio@databaseTable[, -rm]
  Obio@databaseTable$Gene_description <- NULL
  n <- names(Obio@databaseTable)
  if (!is.null(dge_csv)) stopifnot(all(c(bc$logFC, bc$padj, bc$lg10p, bc$ma) %in% n))
  stopifnot(max(nchar(n)) <= 64)
  cat("gene table:", nrow(Obio@databaseTable), "genes x", length(n), "columns\n")
  Obio
}

upload_gene_table <- function(Obio, pw) .upload(Obio, pw, Obio@parameterList$rnaseqdbTableName, Obio@databaseTable, Obio@parameterList$geneIDcolumn)

upload_category_table <- function(Obio, pw) {
  q <- Obio@parameterList$geneIDcolumn
  refList <- Obio@referenceTableList
  refList[[paste0(Obio@parameterList$labname, " Lab")]] <- Obio@parameterList$lab.categories.table
  genes <- as.vector(unique(Obio@databaseTable[Obio@databaseTable$cluster_order, q]))
  out <- NULL
  for (i in seq_along(refList)) {
    r <- try(import.db.table.from.db(dbname = Obio@dbDetailList$ref.cat.db, dbtable = refList[[i]], user = Obio@dbDetailList$db.user,
      password = pw, host = Obio@dbDetailList$host, port = Obio@dbDetailList$port), silent = TRUE)
    if (inherits(r, "try-error") || is.null(r) || !nrow(r)) { cat(names(refList)[i], ": not available - skipped\n"); next }
    r <- r[!grepl("temp_", r$cat_type), ]
    t <- add2labCatSelectionDBtable(df.ref = r, cat_group_name = names(refList)[i], reference.gene.vector = genes, ref.gene.vec.id = q, cat_views = NA)
    out <- if (is.null(out)) t else rbind(t, out); cat(names(refList)[i], ":", nrow(t), "categories\n")
  }
  .upload(Obio, pw, Obio@parameterList$cat.ref.db.table, out, "cat_id")
}

write_settings_json <- function(Obio, OsC, file, default_x, default_y, public = FALSE) {
  n <- names(Obio@databaseTable); so <- n[grep("norm_counts_", n)]; lg <- n[grep("lg2_avg", n)]
  Obio@databaseTable <- Obio@databaseTable[, c(n[!(n %in% c(so, lg))], so, lg)]
  cl <- unique(OsC@meta.data[, c("clusterName", "clusterColor")])
  key <- function(x) tolower(gsub("[^A-Za-z0-9]", "", x))
  cl <- setNames(cl$clusterColor, key(cl$clusterName))
  col <- unname(cl[key(gsub("^norm_counts_Avg_log10_Expr_", "", so))]); col[is.na(col)] <- "#707173"
  n <- names(Obio@databaseTable); stopifnot(default_x %in% n, default_y %in% n)
  sel <- unique(c(default_x, default_y, n[grep("_logFC_", n)], n[grep("_lg10p_", n)], n[grep("_padj_", n)], n[grep("add_MA_cts_", n)],
                  sort(n[grep("Avg_log10_Expr", n)]), n[grep("add_counts", n)], n[grep("norm_counts", n)]))
  venn <- c(n[grep("contrast_", n)], n[grep("add_venn_", n)])
  venn <- venn[!grepl("contrast_P_|_lg2BaseMean_|_padj_LRT_|_lg10p_|_stat_|pValueCor_", venn)]
  js <- createSettingsJSON(obj = Obio, df.data = Obio@databaseTable, defaultXcolName = default_x, defaultYcolName = default_y,
    primDataTable = Obio@parameterList$rnaseqdbTableName, pcaDbTable = Obio@parameterList$PCAdbTableName, sample.order = so,
    heatmapSampleOrder = "", sample.names = "", count.sample.colors = col, ptm.colum = "",
    count.table.headline = Obio@parameterList$count.table.headline, count.table.sidelabel = Obio@parameterList$count.table.sidelabel,
    venn.slider.selector.strings = venn, plot.selection.strings = sel, upper_heatmap_limit = 3, lower_heatmap_limit = -3,
    heamap.headline.text = Obio@parameterList$heamap.headline.text, project_id = Obio@parameterList$project_id, publicDataset = public)
  s <- gsub(" ", "", gsub("[\n]", "", toString(js))); writeLines(s, file)
  cat("settings JSON written:", file, nchar(s), "characters\n"); invisible(s)
}
