## project_root.R - locate the project folder from any working directory
## (skill general-setup-folder-structure-and-project-directory). The project root is the nearest folder above
## `start` that contains the marker file .project_structure.json. Never hard-code absolute paths.
project_root <- function(start = getwd(), marker = ".project_structure.json") {
  p <- normalizePath(start)
  repeat {
    if (file.exists(file.path(p, marker))) return(p)
    if (dirname(p) == p) stop("no ", marker, " found above ", start, " - run the folder set-up skill first")
    p <- dirname(p)
  }
}
## usage:
## ROOT <- project_root()
## DATA <- file.path(ROOT, "data"); WORK <- file.path(ROOT, "workdir"); HTML <- file.path(ROOT, "html_local")
