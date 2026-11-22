## viewer_build.R - build / replace a biologicViewerSC shiny app from a Seurat object (skill sc-biologic-viewer-shinyapp)
## Self-contained: Seurat, dplyr, biologicViewerSC, DBI, RMySQL, yaml.
##   source("scripts/viewer_build.R")
##   P <- yaml::read_yaml("params.yaml")$viewer
##   OsC <- prepare_viewer_object("viewer_input.rds")             # clean metadata, NormalizeData, drop reductions
##   params <- viewer_params(OsC, P$default_split, unlist(P$split_levels), P$max_split_levels)
##   backup_app(P)                                                 # moves an existing <id>_app to <id>_app_bak_<stamp>
##   build_viewer(OsC, params, P)                                  # app folder + <id>_geneID_tb / <id>_gene_expr_tb
##   write_gateway(P)                                              # iframe page (FeatureView tab on BioLOGIC)
suppressMessages({library(Seurat); library(dplyr)})

clean_label <- function(x) {
  x <- gsub(" ", "_", x); x <- gsub("\\+", "pos", x); x <- gsub("-", "neg", x)
  x <- gsub("[^A-Za-z0-9_]", "_", x); x <- gsub("_+", "_", x); gsub("^_|_$", "", x)
}

prepare_viewer_object <- function(rds, save_to = NULL) {
  OsC <- readRDS(rds)
  if ("originalexp" %in% names(OsC@assays)) OsC <- RenameAssays(OsC, assay.name = "originalexp", new.assay.name = "RNA")
  DefaultAssay(OsC) <- "RNA"
  for (a in setdiff(names(OsC@assays), "RNA")) OsC[[a]] <- NULL
  rd <- sapply(Reductions(OsC), function(r) ncol(Embeddings(OsC, r)))   # template: drop reductions with > 50 dims
  for (r in names(rd)[rd > 50]) OsC[[r]] <- NULL
  if (length(Reductions(OsC)) == 0) stop("keep at least one reduction (e.g. PCA): seuratObjectToViewer loops over 1:length(reductions)")
  md <- OsC@meta.data
  for (i in seq_len(ncol(md))) {                       # numbers stored as text -> numeric
    cd <- as.character(md[, i]); nd <- suppressWarnings(as.numeric(cd))
    md[, i] <- if (!all(is.na(nd)) && sum(is.na(nd)) == sum(is.na(cd) | cd %in% c("NA", "nan", "NaN"))) nd else cd
  }
  keep <- grep("(Color$|_color$|^cellID$|_key$|Colors$)", names(md), value = TRUE)
  for (cn in names(md)) {
    if (is.character(md[[cn]])) {
      md[[cn]][is.na(md[[cn]]) | md[[cn]] %in% c("nan", "NaN")] <- "NA"
      if (!(cn %in% keep)) md[[cn]] <- clean_label(md[[cn]])
    } else md[[cn]][is.na(md[[cn]])] <- 0
  }
  names(md) <- gsub("\\.", "_", names(md)); md <- md[, !duplicated(names(md))]
  md$all <- "all"; md$cellID <- rownames(md)
  OsC@meta.data <- md
  OsC <- NormalizeData(OsC, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  if (!is.null(save_to)) saveRDS(OsC, save_to)
  OsC
}

## default split = FIRST entry of params$splitPlotsBy; panel order = order of that column in params$catColorList
viewer_params <- function(OsC, split, levels, max_split = 42) {
  params <- biologicViewerSC::scanObjParams(obj = OsC, NmaxSplit = max_split, NcatColorMax = max_split)
  md <- OsC@meta.data
  cc <- grep("(Color$|_color$)", names(md), value = TRUE)
  partner <- function(cn) {                            # one-to-one hex colour column for a label column
    pref <- intersect(c(paste0(cn, "Color"), paste0(cn, "_color"), sub("Name$", "Color", cn)), cc)
    for (pc in unique(c(pref, cc))) {
      if (pc == cn) next
      d <- unique(md[, c(cn, pc)])
      if (nrow(d) == length(unique(md[[cn]])) && all(grepl("^#[0-9A-Fa-f]{6}", d[[pc]]))) return(pc)
    }
    NA
  }
  for (cn in names(params$catColorList)) {
    pc <- partner(cn)
    if (!is.na(pc)) { d <- unique(md[, c(cn, pc)]); params$catColorList[[cn]] <- setNames(as.vector(d[[pc]]), as.vector(d[[cn]])) }
  }
  levels <- clean_label(levels)                        # labels were cleaned in prepare_viewer_object
  if (!(split %in% params$splitPlotsBy)) stop("split column ", split, " is not a split option (character column with <= ", max_split, " levels?)")
  if (!all(levels %in% unique(md[[split]]))) stop("split levels not found: ", paste(setdiff(levels, unique(md[[split]])), collapse = ", "))
  lv <- c(levels, setdiff(unique(md[[split]]), levels))
  if (is.null(params$catColorList[[split]])) params$catColorList[[split]] <- setNames(scales::hue_pal()(length(lv)), lv)
  params$catColorList[[split]] <- params$catColorList[[split]][lv]
  params$splitPlotsBy <- c(params$splitPlotsBy[params$splitPlotsBy == split], params$splitPlotsBy[params$splitPlotsBy != split])
  params
}

backup_app <- function(P) {
  stamp <- if (is.null(P$backup_stamp)) format(Sys.Date(), "%Y%m%d") else P$backup_stamp
  app <- file.path(P$shiny_base_path, paste0(P$project_id, "_app")); bak <- paste0(app, "_bak_", stamp)
  if (dir.exists(app) && !dir.exists(bak)) { stopifnot(file.rename(app, bak)); message("existing app moved to ", bak) }
  invisible(bak)
}

build_viewer <- function(OsC, params, P) {
  db.pwd <- as.vector(read.delim(P$db_password_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)[1, 1])
  gene <- P$gene_default; if (!is.null(gene) && !(gene %in% rownames(OsC))) { warning("gene_default not found"); gene <- NULL }
  biologicViewerSC::seuratObjectToViewer(params = params, project_id = P$project_id, projectPath = P$shiny_base_path,
    OsC = OsC, dataMode = "MySQL", host = P$db_host, port = as.integer(P$db_port), dbname = P$data_db, db.pwd = db.pwd,
    db.user = P$db_user, appDomains = unlist(P$app_domains), geneDefault = gene, defaultSplitOption = P$default_split)
  rm(db.pwd)
  app <- file.path(P$shiny_base_path, paste0(P$project_id, "_app"))
  file.create(file.path(app, "restart.txt"))           # shiny server: new sessions use the new app
  mp <- read.delim(file.path(app, "parameters", "menuParameters.txt"))
  cp <- read.delim(file.path(app, "parameters", "colorParameters.txt"))
  cat("default split:", mp[mp$menuName == "splitPlotsBy", "colOption"][1], "| panel order:",
      paste(cp[cp$menuName == P$default_split, "colOption"], collapse = " | "), "\n")
  invisible(app)
}

write_gateway <- function(P, file = P$gateway_html) {
  url <- paste0(P$shiny_url, P$project_id, "_app/")
  writeLines(c('<!DOCTYPE html>', '<html lang="en">', '<head>', '<meta charset="UTF-8">',
    paste0('<title>', P$project_id, ' single-cell viewer</title>'),
    '<style> body { margin: 0; } iframe { display: block; background: #000; border: none; height: 100vh; width: 100vw; } </style>',
    '</head>', '<body>', paste0('<iframe src="', url, '" title="', P$project_id, ' single-cell viewer"></iframe>'),
    '</body>', '</html>'), file)
  invisible(file)
}
