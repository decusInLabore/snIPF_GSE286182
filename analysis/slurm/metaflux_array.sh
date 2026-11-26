#!/usr/bin/env bash
#SBATCH --job-name=snipf632_metaflux
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=3-00:00:00          # heavy runtime tail: single 5-compartment models can exceed 24 h (skill sc-metaflux-community-flux)
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --output=slurm/logs/%x.%A_%a.out
#SBATCH --error=slurm/logs/%x.%A_%a.err
# METAFlux: one community model per lung core, one array task per core (skill sc-metaflux-community-flux).
# Submit from the analysis folder (scripts/snIPF_GSE286182/analysis):
#   sbatch --array=1-<n>%20 --export=ALL,RUN_DIR=<run_dir> slurm/metaflux_array.sh
#   smoke test: sbatch --array=1 --export=ALL,RUN_DIR=<run_dir>,NBOOT=3 slurm/metaflux_array.sh   (writes <run_dir>/smoke/)
#   timeouts:   sbatch --array=<i,j> --time=5-00:00:00 --export=ALL,RUN_DIR=<run_dir> slurm/metaflux_array.sh
# Finished cores are skipped, so a whole range can be resubmitted safely.
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
RUN_DIR=${RUN_DIR:?set RUN_DIR}
BOOK=$MOD/05_metaflux_analysis
export OMP_NUM_THREADS=1 SINGULARITYENV_OMP_NUM_THREADS=1
export SINGULARITYENV_METAFLUX_RENV=$BOOK SINGULARITYENV_METAFLUX_TOOLS=$BOOK/R/metaflux_tools.R
echo "== $(hostname) task ${SLURM_ARRAY_TASK_ID} run_dir=$RUN_DIR nboot=${NBOOT:-design}"
$SING bash -c "cd $BOOK && Rscript $BOOK/R/run_metaflux_sample.R $RUN_DIR ${SLURM_ARRAY_TASK_ID} ${NBOOT:-}"
echo METAFLUX_TASK_OK
