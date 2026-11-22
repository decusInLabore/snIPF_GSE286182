#!/usr/bin/env bash
#SBATCH --job-name=analysis
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
#
# Run one analysis step inside the project container. Override resources and
# parameters at submit time instead of editing this file:
#
#   sbatch --export=ALL,STEP=py,SCRIPT=py/05_tensor.py \
#          --cpus-per-task=32 --mem=128G --time=08:00:00 \
#          --job-name=tensor_robust slurm/job_template.sh
#
#   sbatch --export=ALL,STEP=R,SCRIPT=R/08_nichenet.R \
#          --cpus-per-task=4 --mem=32G slurm/job_template.sh
#
# Any extra variables passed through --export=ALL,... reach the script as
# environment variables (use them for parameters, not for editing the file).
set -euo pipefail
# Slurm stages this script into /tmp/slurmd/job<id>/, so "$(dirname $0)" is NOT
# the module directory. $SLURM_SUBMIT_DIR is the directory sbatch was run from.
. "${SLURM_SUBMIT_DIR:-$(dirname "$0")}/slurm/lib/preamble.sh"

STEP=${STEP:?set STEP=py or STEP=R}
SCRIPT=${SCRIPT:?set SCRIPT=<path relative to the module>}
export WS=${WS:-$MOD/results}
mkdir -p "$WS" slurm/logs

echo "== node =="; hostname
echo "cpus=${SLURM_CPUS_PER_TASK:-?} mem=${SLURM_MEM_PER_NODE:-?} step=$STEP script=$SCRIPT"
start=$SECONDS

case "$STEP" in
  py) $SING "$VENV/bin/python" -u "$MOD/$SCRIPT" ;;
  R)  $SING Rscript "$MOD/$SCRIPT" ;;
  *)  echo "STEP must be 'py' or 'R'"; exit 2 ;;
esac

echo "== done in $(( (SECONDS - start) / 60 )) min; outputs newer than the job start =="
find "$WS" -newermt "-$(( SECONDS - start + 5 )) seconds" -type f -printf '%10s  %p\n' | head -20
