# Requirements (tested)

* Container `r450.python310.ubuntu.22.04.v3.sif` (R 4.5.0, Bioconductor 3.22, Python 3.10), binds `/nemo`, `/camp`, `/flask`.
* R: `biologicSeqTools2` (GitHub, BABS; Obio class `bioLOGIC`, `setCrickGenomeAndGeneNameTable`, `datatable.to.website.ptm`,
  `upload.datatable.to.database`, `createSettingsJSON`), `Seurat` 5.x, `dplyr`, `data.table`, `DBI`, `RMySQL`, `jsonlite`,
  `yaml`. Crick: shared library `R_LIBS=/nemo/lab/rouhanif/home/users/boeings/R/library/linux-ubuntu-jammy/R-4.5/x86_64-pc-linux-gnu`.
* Python: `pandas`, `numpy`, `pyyaml`; slides: `pdftoppm` (`ml poppler` on the Crick HPC) or `PyMuPDF`; `.pptx` -> pdf
  needs LibreOffice (`soffice`; not in the container) - otherwise export the presentation as PDF.
* Access: write access to the MySQL data schema and to `operational` (experiments, settings, reports, report_revisions,
  permissions) on the BioLOGIC database server; write access to the web data folder
  (`/nemo/stp/babs/www/boeings/bioLOGIC_external/data/<project_id>`). The password is read from the house file, never printed.
* Server code for reference: github.com/FrancisCrickInstitute/biologic (branch `dev`).
* Compute: gene / cell / category tables for 50k cells: ~20-40 min, 64-128 GB; web copy: minutes.
