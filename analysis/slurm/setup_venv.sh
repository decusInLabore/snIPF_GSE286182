#!/usr/bin/env bash
#SBATCH --job-name=snipf632_venv
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
# Creates envs/snipf632_venv_310 inside the container with the versions pinned in envs_record/venv.578.lock
# (identical stack to the project 578 template), then records envs/venv.lock.
# Note: pertpy 0.10 needs the statsmodels multipletests shim at import (see claude_skills/sc-cell-proportion-analysis/scripts/proportions.py).
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
SK=$MOD/claude_skills/general-reproducible-analysis-environment/scripts
$SING bash -c "export PROJECT_VENV=$VENV; bash $SK/create_venv.sh"
grep -v -E ' @ |^-e ' $MOD/envs_record/venv.578.lock > $PROJECT_DIR/envs/.venv_req.txt
$SING bash -c "source $VENV/bin/activate && pip install --no-cache-dir -r $PROJECT_DIR/envs/.venv_req.txt && pip freeze > $PROJECT_DIR/envs/venv.lock"
$SING bash -c "source $VENV/bin/activate && python -c 'import scanpy,scvi,scib_metrics,bbknn,harmonypy,celltypist,decoupler,rpy2,anndata2ri,geosketch; print(\"scanpy\",scanpy.__version__,\"scvi\",scvi.__version__,\"scib\",scib_metrics.__version__,\"celltypist\",celltypist.__version__)'"
$SING Rscript -e 'cat(R.version.string,"\n"); for(p in c("Seurat","SeuratObject","glmGamPoi","celda","scDblFinder","SingleCellExperiment","ComplexHeatmap","zellkonverter","renv")) cat(p, tryCatch(as.character(packageVersion(p)),error=function(e)"MISSING"),"\n")'
echo SETUP_OK
