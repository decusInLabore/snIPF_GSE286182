## renv_fix_book.R - load-test every package of a book in a fresh R process (with the book's renv active); packages that
## fail to load (e.g. copied from another Bioconductor release) are reinstalled from the Bioconductor release that
## matches the library, then the lock file is re-written.   Rscript tools/renv_fix_book.R <book_dir> <pkg1,pkg2,...>
args <- commandArgs(trailingOnly = TRUE); book <- normalizePath(args[1]); pkgs <- strsplit(args[2], ",")[[1]]
test <- function(p) {
  cmd <- sprintf("setwd('%s'); suppressMessages(renv::load(getwd(), quiet = TRUE)); suppressMessages(library(%s)); cat('LOADOK')", book, p)
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(cmd)), stdout = TRUE, stderr = TRUE))
  ok <- any(grepl("LOADOK", out)); if (!ok) cat(p, "FAILED:", tail(out, 3), sep = "\n  "); ok
}
setwd(book); renv::load(getwd())
for (round in 1:3) {
  bad <- pkgs[!vapply(pkgs, test, logical(1))]
  cat("round", round, "- failing:", if (length(bad)) bad else "none", "\n")
  if (!length(bad)) break
  options(repos = BiocManager::repositories())
  cat("Bioconductor", as.character(BiocManager::version()), "\n")
  renv::install(paste0("bioc::", bad), prompt = FALSE, rebuild = FALSE)
}
if (length(bad)) stop("packages still failing: ", paste(bad, collapse = ", "))
renv::snapshot(packages = unique(c("knitr", "rmarkdown", "reticulate", "jsonlite", "yaml", "BiocManager", pkgs)), prompt = FALSE, force = TRUE)
for (p in pkgs) cat(sprintf("%-22s %s\n", p, as.character(packageVersion(p))))
cat("RENV_FIX_OK\n")
