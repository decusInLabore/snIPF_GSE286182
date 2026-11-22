## renv_init_module.R - set up renv for ONE analysis module (run inside the container, in the module folder)
##   Rscript <skill>/scripts/renv_init_module.R  [pkg1 pkg2 ...]
## Always installs knitr, rmarkdown, reticulate, jsonlite, yaml (needed by the Quarto book).
## Creates a bare renv project in the working directory, installs the packages given (CRAN or Bioconductor
## via BiocManager, "user/repo" from GitHub), and writes renv.lock. The renv cache is global (container setting).
args <- commandArgs(trailingOnly = TRUE)
## always present: packages the Quarto book and the notebooks need inside the module renv
base_pkgs <- c("knitr", "rmarkdown", "reticulate", "jsonlite", "yaml")
args <- unique(c(base_pkgs, args))
if (!requireNamespace("renv", quietly = TRUE)) stop("renv not available in this R")
if (!file.exists("renv.lock")) renv::init(bare = TRUE, restart = FALSE)
renv::load(getwd())
renv::settings$snapshot.type("all")
if (length(args)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) renv::install("BiocManager")
  options(repos = BiocManager::repositories())
  renv::install(args, prompt = FALSE)
}
renv::snapshot(prompt = FALSE)
cat("renv.lock written:", normalizePath("renv.lock"), "\n")
