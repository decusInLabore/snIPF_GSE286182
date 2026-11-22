#!/usr/bin/env bash
#SBATCH --job-name=snipf632_inspect
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=200G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
$SING Rscript $PROJECT_DIR/workdir/inspect_rds.R
