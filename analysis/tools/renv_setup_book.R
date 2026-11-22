## renv_setup_book.R - one renv per book (module); packages copied (hydrated) from the house R library (R_LIBS),
## missing ones installed from Bioconductor/CRAN; writes renv.lock in the book folder.
##   Rscript tools/renv_setup_book.R <book_dir> <pkg1,pkg2,...>
args <- commandArgs(trailingOnly = TRUE)
book <- args[1]; pkgs <- unique(c("knitr", "rmarkdown", "reticulate", "jsonlite", "yaml", "BiocManager", strsplit(args[2], ",")[[1]]))
setwd(book)
if (!file.exists("renv.lock")) renv::init(bare = TRUE, restart = FALSE)
renv::load(getwd())
renv::settings$snapshot.type("explicit")
src <- Sys.getenv("R_LIBS"); cat("hydrating from", src, "\n")
renv::hydrate(packages = pkgs, sources = src, prompt = FALSE)
have <- vapply(pkgs, function(p) nzchar(system.file(package = p)), logical(1))
if (any(!have)) {
  cat("installing from repositories:", pkgs[!have], "\n")
  options(repos = BiocManager::repositories())
  renv::install(pkgs[!have], prompt = FALSE)
}
# record only this book's packages and their recursive dependencies (the shared library holds unrelated packages)
renv::snapshot(packages = pkgs, prompt = FALSE, force = TRUE)
for (p in pkgs) cat(sprintf("%-22s %s\n", p, as.character(packageVersion(p))))
cat("RENV_OK", normalizePath("renv.lock"), "\n")
