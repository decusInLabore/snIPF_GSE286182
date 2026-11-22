# snIPF_GSE286182 — single-nuclei RNA-seq of microCT-graded IPF lung cores (project 632)

Self-contained analysis repository (BABS, The Francis Crick Institute). Public data: GEO **GSE286182**
(Adams, Schupp et al., bioRxiv 2025.06.10.658504): 514,988 nuclei from 54 lung cores (30 control cores / 10 donors,
24 IPF cores / 9 patients) with microCT alveolar surface density per core.

| folder | content |
|---|---|
| `design/` | `SNIPF632.design.yaml`, `SNIPF632.samples.csv`, sample colour sheet, manuscript cell-type colours |
| `analysis/claude_skills/` | all skill modules governing this analysis (project skill: `snipf632-project-conventions`) |
| `analysis/00_celltypist_model/` | CellTypist model built from the project 578 IPF geosketch (model + colours in `analysis/models/`) |
| `analysis/01_main_analysis/` | main Quarto book (Jupyter notebooks): QC, ambient RNA, doublets, sweeps (cell cycle, integration, UMAP), annotation |
| `analysis/02_fibrosis_progression/` | separate Quarto book: fibrosis grades and healthy -> disease ordering per cell type |
| `analysis/notebook_sources/` | `.py` sources of the notebooks (`tools/build_notebooks.py`) |
| `analysis/lib/`, `analysis/tools/`, `analysis/slurm/` | helpers, build tools, Slurm jobs (Crick HPC) |
| `analysis/envs_record/` | pinned python stack (`venv.578.lock`) and environment choice |

Large objects are not in git: `<project>/data/anndata/SNIPF632_full.h5ad`, `SNIPF632_geosketch.h5ad` (50,000 nuclei).
Environment: container `r450.python310.ubuntu.22.04.v3`, venv `envs/snipf632_venv_310` (`analysis/slurm/setup_venv.sh`).
Reports render to `<project>/html_local/`.
