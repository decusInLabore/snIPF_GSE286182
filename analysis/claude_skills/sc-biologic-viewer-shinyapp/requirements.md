# Requirements (tested)

* Container `r450.python310.ubuntu.22.04.v3.sif` (R 4.5.0, Bioconductor 3.22, Python 3.10) on the Crick HPC; binds
  `/nemo`, `/camp`, `/flask`.
* R: `biologicViewerSC` 0.0.1.0 (GitHub, Stefan Boeing; golem app template in `scAppTemplate/`), `Seurat` 5.x,
  `SeuratObject`, `dplyr`, `DBI`, `RMySQL`, `jsonlite`. On the Crick system these are in the shared R library
  (`R_LIBS=/nemo/lab/rouhanif/home/users/boeings/R/library/linux-ubuntu-jammy/R-4.5/x86_64-pc-linux-gnu`); record the versions
  with `renv::snapshot(project = getwd(), library = .libPaths()[1], packages = pk, prompt = FALSE)` (no renv activation).
* Python: `anndata` >= 0.10, `scanpy` 1.11, `anndata2ri` 1.3.2, `rpy2` 3.5, `geosketch` 1.3, `pyyaml`.
* rpy2 start-up in the container: `R_HOME=/usr/local/lib/R`, preload `libR.so` with `RTLD_GLOBAL` before importing rpy2.
* Network/DB: write access to the MySQL data schema (tables `<project_id>_geneID_tb`, `<project_id>_gene_expr_tb`) and to
  the shiny server folder.
* Compute: 50k cells x 20k genes: ~30 min, 64-128 GB. Full objects (250k+ cells): 256 GB; the expression table upload
  dominates (~50 M rows).
