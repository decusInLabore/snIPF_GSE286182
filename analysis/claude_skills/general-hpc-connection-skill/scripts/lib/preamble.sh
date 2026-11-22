#!/usr/bin/env bash
# Crick NEMO house environment for batch jobs. Source this from every job
# script: . "$(dirname "$0")/lib/preamble.sh"
#
# Project-specific values are the four variables under "PROJECT" below.

# ---- Singularity is a module on the login/compute nodes ---------------------
ml Singularity/3.6.4

# ---- PROJECT ---------------------------------------------------------------
# FILL THESE IN for the current project (or export them before sourcing this
# file). The preamble stops with an error if any of them is unset.
MOD=${MOD:?set MOD to the analysis module directory of the current project}
IMG=${IMG:?set IMG to the container image (.sif) used by the current project}
VENV=${VENV:?set VENV to the python venv activated before entering the container}
RLIB_ROOT=${RLIB_ROOT:?set RLIB_ROOT to the R library root (holds library/, cache/, renv/)}
SCRATCH=${SCRATCH:?set SCRATCH to the shared reference-data directory}

# ---- python venv (house practice: activate before entering the container) ---
# shellcheck disable=SC1091
source "$VENV/bin/activate"

# ---- R / renv paths --------------------------------------------------------
export R_LIBS_USER="$RLIB_ROOT/library/"
export RENV_PATHS_LIBRARY="$RLIB_ROOT/library"
export RENV_PATHS_CACHE="$RLIB_ROOT/cache"
export RENV_PATHS_ROOT="$RLIB_ROOT/renv"

# GOTCHA 1: R_LIBS_USER above points at the library ROOT, which holds an older
# layout (e.g. Seurat 5.3.0, no CellChat). Inside the analysis container renv
# expands to the platform subdirectory; a batch job does not get that, so pin it
# or cluster jobs silently use different package versions than the session.
export R_LIBS="$RLIB_ROOT/library/linux-ubuntu-jammy/R-4.5/x86_64-pc-linux-gnu"

# ---- keep caches off the small home directory ------------------------------
export PYTHONPYCACHEPREFIX="$RLIB_ROOT/pycache"
export SINGULARITY_CACHEDIR="$SCRATCH/.singularity_cache"
export APPTAINER_CACHEDIR="$SINGULARITY_CACHEDIR"
export MPLCONFIGDIR="$SCRATCH/.mplconfig"
export NUMBA_CACHE_DIR="$SCRATCH/.numba_cache"
export TMPDIR="${TMPDIR:-$SCRATCH/.tmp}"
mkdir -p "$SINGULARITY_CACHEDIR" "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR" "$TMPDIR" "$PYTHONPYCACHEPREFIX"

# ---- thread pinning --------------------------------------------------------
# Nodes have 256 cores; numpy/OpenBLAS/tensorly size their pools from that
# rather than from the allocation and will thrash a shared node otherwise.
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

# ---- container invocation --------------------------------------------------
# GOTCHA 2: the filesystem is visible as BOTH /nemo and /camp (HOME=/camp/home/
# <user>). Binding only /nemo makes singularity fall back to $HOME as the
# working directory, and relative paths fail with
#   can't open file '/camp/home/<user>/py/script.py'
# Bind both, pin --pwd, and use absolute paths inside the container.
SING="singularity exec --bind /nemo:/nemo --bind /camp:/camp --pwd $MOD $IMG"
export SING MOD IMG VENV

cd "$MOD"
