#!/usr/bin/env bash
## METAFlux: one community model per sample, one Slurm array task per sample.
## DEFAULT COMPUTE TARGET: the local HPC cluster - here the Crick NEMO cluster (partition ncpu, account u_babs).
## On another cluster change partition/account/container/venv paths only.
#SBATCH --job-name=metaflux
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=3-00:00:00          # heavy runtime tail: single 5-compartment samples > 24 h (see SKILL.md, Pitfall 1)
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --output=logs/%x.%A_%a.out
#SBATCH --error=logs/%x.%A_%a.err
## Usage (submit from a login node, from the analysis root):
##   sbatch --array=1-<n>%20 --export=ALL,RUN_DIR=<run_dir> metaflux_array.sh
##   smoke test: sbatch --array=1 --export=ALL,RUN_DIR=<run_dir>,NBOOT=3 metaflux_array.sh
##   timeouts:   sbatch --array=<i,j> --time=4-00:00:00 --export=ALL,RUN_DIR=<run_dir> metaflux_array.sh
set -euo pipefail
SIF=${SIF:-/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif}
SKILL_DIR=${SKILL_DIR:-$(cd "$(dirname "$0")" && pwd)}
export METAFLUX_RENV=${METAFLUX_RENV:-$PWD} METAFLUX_TOOLS=$SKILL_DIR/metaflux_tools.R OMP_NUM_THREADS=1
module load Singularity 2>/dev/null || true
singularity exec -B /nemo -B /flask "$SIF" bash -c \
  "cd $METAFLUX_RENV && Rscript $SKILL_DIR/run_metaflux_sample.R $RUN_DIR $SLURM_ARRAY_TASK_ID ${NBOOT:-}"
