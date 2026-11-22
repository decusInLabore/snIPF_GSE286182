## _common.R - sourced by every chapter: python via the project venv, renv of the module.
library(reticulate)                     # py$<obj> in R chunks
pv <- Sys.getenv("PROJECT_VENV")
if (nzchar(pv)) use_python(file.path(pv, "bin", "python"), required = TRUE)
if (file.exists("../renv.lock") && requireNamespace("renv", quietly = TRUE)) {
  invisible(renv::load(".."))           # module renv library (renv.lock one level up, in the module folder)
}
knitr::opts_chunk$set(fig.width = 7, fig.height = 5, dpi = 150)
