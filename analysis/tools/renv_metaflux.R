## renv of the METAFlux book (04_metaflux_analysis): house packages hydrated from R_LIBS, METAFlux from GitHub (pinned)
book <- commandArgs(trailingOnly = TRUE)[1]
setwd(book)
if (!file.exists("renv.lock")) renv::init(bare = TRUE, restart = FALSE)
renv::load(getwd())
renv::settings$snapshot.type("explicit")
pkgs <- c("knitr", "rmarkdown", "reticulate", "jsonlite", "yaml", "BiocManager", "osqp", "stringr", "stringi", "dplyr",
          "Seurat", "SeuratObject", "Matrix", "data.table", "remotes")
renv::hydrate(packages = pkgs, sources = Sys.getenv("R_LIBS"), prompt = FALSE)
miss <- pkgs[!vapply(pkgs, function(p) nzchar(system.file(package = p)), logical(1))]
if (length(miss)) { options(repos = BiocManager::repositories()); renv::install(miss, prompt = FALSE) }
renv::install("KChen-lab/METAFlux@c904a9c", prompt = FALSE)
library(METAFlux)
renv::snapshot(packages = c(pkgs, "METAFlux"), prompt = FALSE, force = TRUE)
for (p in c(pkgs, "METAFlux")) cat(sprintf("%-14s %s\n", p, as.character(packageVersion(p))))
data("human_blood", package = "METAFlux"); print(dim(human_blood)); print(head(human_blood, 3))
cat("RENV_OK\n")
