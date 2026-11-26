# Requirements (reference run on the Crick NEMO cluster, Nov 2026)

Compute: Crick NEMO Slurm cluster, partition `ncpu`, account `u_babs` (default target for all work of this module).
Container: `/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif` (R 4.5.0, Python 3.10).

R (renv of the analysis book, `renv.lock`):
- METAFlux  KChen-lab/METAFlux@c904a9c (GitHub)
- osqp      1.0.0
- Seurat 5.4.0, SeuratObject 5.x, Matrix, data.table, jsonlite, stringi, renv

Python (project venv): anndata, scanpy, numpy, pandas, scipy, statsmodels, matplotlib, seaborn.

METAFlux data used: Human1 GEM (13,082 reactions, 8,378 metabolites, 1,648 exchange reactions, 142 pathways);
medium `human_blood` (64 nutrients).
