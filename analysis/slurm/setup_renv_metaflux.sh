#!/usr/bin/env bash
#SBATCH --job-name=snipf632_renv_metaflux
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
# renv of book 05_metaflux_analysis: house packages hydrated from R_LIBS, METAFlux pinned to KChen-lab/METAFlux@c904a9c
# (skill sc-metaflux-community-flux, scripts/setup_renv_metaflux.R). Submit from the analysis folder.
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
export SINGULARITYENV_RENV_PATHS_CACHE=${RENV_PATHS_CACHE:-} SINGULARITYENV_RENV_PATHS_ROOT=${RENV_PATHS_ROOT:-}
$SING Rscript $MOD/claude_skills/sc-metaflux-community-flux/scripts/setup_renv_metaflux.R "$MOD/05_metaflux_analysis"
