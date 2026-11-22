#!/usr/bin/env bash
#SBATCH --job-name=snipf632_pip
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
# pynndescent 0.7 returns csr_array (handled by patch_scanpy_neighbors in lib/snipf632.py). umap-learn 0.6.0: needed by scanpy 1.11 neighbours (0.5.9 returns csr_array); scib-metrics compatibility via patch_scib_umap()
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
$SING bash -c "source $VENV/bin/activate && pip install 'umap-learn==0.6.0' && pip freeze > $PROJECT_DIR/envs/venv.lock && python -c 'import umap, scib_metrics; print(umap.__version__, scib_metrics.__version__)'"
echo PIP_OK
