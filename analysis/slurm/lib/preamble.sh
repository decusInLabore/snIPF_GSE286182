#!/usr/bin/env bash
# Crick NEMO house environment for project 632 batch jobs (general-hpc-connection-skill). Source from every job script.
ml Singularity/3.6.4
# ---- PROJECT ---------------------------------------------------------------
PROJECT_DIR=/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182
MOD=${MOD:-$PROJECT_DIR/scripts/snIPF_GSE286182/analysis}
source "$PROJECT_DIR/envs/env.boeings.sh"          # CONTAINER_IMG, PROJECT_VENV, R_LIBS_USER, RENV_PATHS_*
IMG=${IMG:-$CONTAINER_IMG}
VENV=${VENV:-$PROJECT_VENV}
SCRATCH=${SCRATCH:-/nemo/stp/babs/working/boeings/projects/reference_data}
# GOTCHA 1: pin R_LIBS to the platform sub-directory (batch jobs do not get the renv expansion)
export R_LIBS="${R_LIBS_USER%/}/linux-ubuntu-jammy/R-4.5/x86_64-pc-linux-gnu"
export R_LIBS_USER RENV_PATHS_LIBRARY RENV_PATHS_CACHE RENV_PATHS_ROOT
# ---- caches off the small home directory ------------------------------------
export PYTHONPYCACHEPREFIX="$SCRATCH/.pycache_boeings"
export SINGULARITY_CACHEDIR="$SCRATCH/.singularity_cache"; export APPTAINER_CACHEDIR="$SINGULARITY_CACHEDIR"
export MPLCONFIGDIR="$SCRATCH/.mplconfig_boeings"; export NUMBA_CACHE_DIR="$SCRATCH/.numba_cache_boeings"
export PIP_CACHE_DIR="$SCRATCH/.pip_cache_boeings"; export XDG_CACHE_HOME="$SCRATCH/.xdg_cache_boeings"
export TMPDIR="$PROJECT_DIR/workdir/tmp"; export JUPYTER_RUNTIME_DIR="$TMPDIR/jupyter_runtime"
mkdir -p "$SINGULARITY_CACHEDIR" "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR" "$TMPDIR" "$PYTHONPYCACHEPREFIX" "$PIP_CACHE_DIR" "$XDG_CACHE_HOME" "$JUPYTER_RUNTIME_DIR"
# ---- thread pinning --------------------------------------------------------
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
# ---- container: bind /nemo AND /camp (GOTCHA 2), R paths for rpy2 -------------
export SINGULARITYENV_R_HOME=/usr/local/lib/R
export SINGULARITYENV_LD_LIBRARY_PATH=/usr/local/lib/R/lib:/.singularity.d/libs
export SINGULARITYENV_R_LIBS="$R_LIBS"
# host PATH must not leak into the container (host python 3.14 would shadow the container python 3.10)
export SINGULARITYENV_PATH=/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin
SING="singularity exec --bind /nemo:/nemo --bind /camp:/camp --bind /flask:/flask --pwd $MOD $IMG"
export SING MOD IMG VENV PROJECT_DIR
cd "$MOD"
