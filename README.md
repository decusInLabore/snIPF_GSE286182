# snIPF_GSE286182 — single-nuclei RNA-seq of microCT-graded IPF lung cores (project 632)

This is a self-contained analysis repository (BABS, The Francis Crick Institute).

- **Public data:** GEO **GSE286182** (Adams, Schupp et al., bioRxiv 2025.06.10.658504).
- **Samples:** 514,988 nuclei from 54 lung cores: 30 control cores from 10 donors and 24 IPF cores from 9 patients.
- **Fibrosis measure:** microCT alveolar surface density per core.
- **Status:** all books are currently a **geosketch pilot** (50,000 of 488,392 nuclei after QC). The full-data run follows after the analyst's review.

## Contents

| folder | content |
|---|---|
| `design/` | `SNIPF632.design.yaml`, `SNIPF632.samples.csv`, sample colour sheet, manuscript cell-type colours |
| `analysis/claude_skills/` | all skill modules governing this analysis (project skill: `snipf632-project-conventions`) |
| `analysis/00_celltypist_model/` | CellTypist model built from the project 578 IPF geosketch (model + colours in `analysis/models/`) |
| `analysis/01_main_analysis/` | main Quarto book: GEO extraction, QC, ambient RNA, doublets, sweeps (cell cycle, integration, UMAP), annotation |
| `analysis/02_fibrosis_progression/` | fibrosis grades and healthy -> disease ordering per cell type |
| `analysis/03_dge_analysis/` | pseudobulk DGE IPF vs Control per cell type (glmGamPoi, patient level), ORA, fgsea |
| `analysis/04_biologic/` | BioLOGIC shiny viewer, website tables, web deploy, operational database rows (`operational_db_changes.md`) |
| `analysis/05_metaflux_analysis/`, `06_has1_plin2_fibroblasts/`, `07_bahler_gene_scan/` | further analysis modules |
| `analysis/notebook_sources/` | `.py` sources of all notebooks (`analysis/tools/build_notebooks.py <book>`) |
| `analysis/lib/`, `analysis/tools/`, `analysis/slurm/` | helpers, build tools, Slurm jobs (Crick HPC) |
| `analysis/envs_record/` | pinned python stack (`venv.578.lock`) and environment choice |

Large objects are not in git. They are `<project>/data/anndata/SNIPF632_full.h5ad` and `SNIPF632_geosketch.h5ad`.
Reports render to `<project>/html_local/analysis/<book>/`.

- **Website:** https://biologic.crick.ac.uk/GSE286182/report. Login required. Tabs: Main_Analysis, Fibrosis_Progression, DGE_Analysis, FeatureView, GitHub_Repo.
- **Single-nuclei viewer:** https://bioinformatics.crick.ac.uk/shiny/users/boeings/GSE286182_app/

`<project>` = `/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182`

---

## Reproducible analysis environment (apptainer / singularity)

All analyses run in one container image, **`r450.python310.ubuntu.22.04`**. It contains:

- R 4.5.0 (`R_HOME=/usr/local/lib/R`)
- Python 3.10
- Jupyter
- Quarto 1.7
- renv
- Miniconda (`/opt/conda`)

The image is built from the definition file
https://github.com/decusInLabore/singularityInstance/blob/main/definition_files/r450.python310.ubuntu.22.04.def.

On top of the image:

- **Python packages** live in a venv inside the container: `envs/snipf632_venv_310`, pinned to `analysis/envs_record/venv.578.lock`.
- **R packages** use renv, with one `renv.lock` per book folder.

### 1. Get the image

**Option A — inside the Crick (NEMO/CAMP file system).** The image is already on the shared file system; nothing needs to be downloaded:

```bash
ml Singularity/3.6.4        # apptainer/singularity is a module on the Crick nodes
IMG=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
# the project copy <project>/envs/r450.python310.ubuntu.22.04.v3.sif is a symlink to the same file
```

**Option B — outside the Crick, from Docker Hub (account `boeings`).** Pull the image into the project's `envs/` folder.
Tags: `2026.11` (= `latest`) and `2026.02`. For full reproducibility, pin the digest:

```bash
cd <project>/envs
apptainer pull r450.python310.ubuntu.22.04.v3.sif docker://boeings/r450.python310.ubuntu.22.04:2026.11
# pinned (digest of 2026.11 / latest, checked 2026-11-26):
apptainer pull r450.python310.ubuntu.22.04.v3.sif \
  docker://boeings/r450.python310.ubuntu.22.04@sha256:224110de13b8c71294e0c37d544dd55e982d7187ce8a953ad952a9fdb59b1b2c
IMG=<project>/envs/r450.python310.ubuntu.22.04.v3.sif
```

Use `singularity pull ...` instead if your system has singularity rather than apptainer. With Docker (no apptainer), the same image runs as:

```bash
docker pull boeings/r450.python310.ubuntu.22.04:2026.11
docker run -it --rm -v <project>:<project> -w <project> -p 8888:8888 boeings/r450.python310.ubuntu.22.04:2026.11 bash
```

`analysis/claude_skills/general-reproducible-analysis-environment/scripts/get_container.sh <project> [tag]` does both
steps automatically. It uses the Crick path if it is readable and otherwise pulls from Docker Hub into `envs/`.

### 2. Start the container

On the Crick HPC, work on a compute node, not on a login node. For example:

```bash
ssh -L 8888:localhost:8888 <username>@login.nemo.thecrick.org
screen     # or tmux, so the session survives a disconnect
srun --ntasks=1 --cpus-per-task=8 --partition=nint --time=08:00:00 --mem=256G --pty bash
#   GPU (scVI/scANVI faster):  srun --partition=ga100 --gres=gpu:1 --cpus-per-task=8 --mem=200G --time=16:00:00 --pty bash
```

Open the container with the file systems bound. Bind both `/nemo` and `/camp`; otherwise the working directory is lost.
Outside the Crick, bind your own data paths.

```bash
cd <project>/scripts/snIPF_GSE286182/analysis
singularity shell --bind /nemo:/nemo,/camp:/camp,/flask:/flask $IMG          # CPU
singularity shell --nv --bind /nemo:/nemo,/camp:/camp,/flask:/flask $IMG     # GPU
```

### 3. Python venv and R libraries (inside the container)

```bash
source <project>/envs/env.boeings.sh          # per-user paths: CONTAINER_IMG, PROJECT_VENV, renv caches
# Copy envs/env.example.sh to envs/env.$USER.sh and adapt the paths.
source $PROJECT_VENV/bin/activate             # <project>/envs/snipf632_venv_310
```

If the venv does not exist yet (new clone, or outside the Crick), build it from the pinned lock file:

```bash
sbatch slurm/setup_venv.sh                    # Crick: Slurm job (submit from analysis/)
# or interactively inside the container:
export PROJECT_VENV=<project>/envs/snipf632_venv_310
bash claude_skills/general-reproducible-analysis-environment/scripts/create_venv.sh
grep -v -E ' @ |^-e ' envs_record/venv.578.lock > /tmp/req.txt && $PROJECT_VENV/bin/pip install -r /tmp/req.txt
```

R packages: each book folder holds a `renv.lock`, or a `.no_renv` marker when the book uses the shared library.
`renv::restore()` in the book folder installs the recorded versions. At the Crick, the shared caches are set in `env.<user>.sh`:

```bash
export RENV_PATHS_LIBRARY=/nemo/stp/babs/working/boeings/package_caches/R/library/
export RENV_PATHS_CACHE=/nemo/stp/babs/working/boeings/package_caches/renv/cache/
export RENV_PATHS_ROOT=/nemo/stp/babs/working/boeings/package_caches/renv/
```

### 4. Work interactively (Jupyter) or in batch (Slurm)

Interactive use, inside the container with the venv active:

```bash
jupyter lab --no-browser --port=8888 --ip=127.0.0.1
# then forward the port from your computer:  ssh -L 8888:localhost:8888 <username>@<node>
```

Open the printed URL (`http://127.0.0.1:8888/lab?token=...`) in your browser. Choose the kernel **`snipf632_venv_310`**.
The notebooks call R through rpy2 (`%%R` cells).

Batch use: all books were executed on Slurm from `analysis/`. For example:

```bash
sbatch --export=ALL,BOOK=01_main_analysis,NOTEBOOKS="06a_qc_cell_cycle_scan 06b_qc_integration_scan" slurm/run_notebooks.sh
sbatch --export=ALL,BOOKS="01_main_analysis 02_fibrosis_progression" slurm/render_books.sh
```

- **Rebuilding notebooks:** they are generated from `notebook_sources/<book>/*.py` with `python tools/build_notebooks.py <book>`. To build single chapters, set `SNIPF632_BUILD_ONLY="stem ..."`.
- **Geosketch vs full object:** the books run on the geosketch by default. `SNIPF632_USE_GEOSKETCH=0` switches to the full object.
- **Notebooks in git:** they are committed without outputs (nbstripout). Run `bash claude_skills/general-reproducible-analysis-environment/scripts/setup_nbstripout.sh <repo>` once per clone.

### Troubleshooting

- `can't open file '/camp/home/<user>/...'`: the container lost the working directory. Bind both `/nemo` and `/camp`, and use `--pwd`.
- Different R package versions in a batch job than interactively: set `R_LIBS` to the platform subdirectory (see `slurm/lib/preamble.sh`).
- `channel N: open failed: connect failed` after stopping Jupyter: a browser tab is still connected to the old server. Close it.
- `pertpy` import error about `multipletests`: this is the known statsmodels 0.15 incompatibility. Use the shim in `claude_skills/sc-cell-proportion-analysis/scripts/proportions.py`.
