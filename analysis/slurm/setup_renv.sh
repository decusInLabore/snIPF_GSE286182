#!/usr/bin/env bash
#SBATCH --job-name=snipf632_renv
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
$SING Rscript tools/renv_setup_book.R "$MOD/01_main_analysis" "celda,scDblFinder,DropletUtils,SingleCellExperiment,Matrix,BiocParallel,msigdbr,Seurat,data.table"
$SING Rscript tools/renv_setup_book.R "$MOD/02_dge_analysis" "glmGamPoi,fgsea,msigdbr,SingleCellExperiment,Matrix,BiocParallel,data.table"
