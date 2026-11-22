#!/usr/bin/env bash
# envs/env.example.sh - copy to envs/env.$USER.sh, fill in, then:  source envs/env.$USER.sh
# Per-user locations; code and notebooks READ these variables and never hard-code the paths.

# --- container --------------------------------------------------------------------------------
# Crick nemo: pre-built image.  Outside the Crick: pull from Docker Hub into envs/ (scripts/get_container.sh)
export CONTAINER_IMG=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
# export CONTAINER_IMG=$PROJECT_DIR/envs/r450.python310.ubuntu.22.04_2026.11.sif

# --- python venv inside the container ----------------------------------------------------------
export PROJECT_VENV=$HOME/venvs/single_cell_venv_310          # created by scripts/create_venv.sh

# --- R / renv (the renv cache is set globally in the container; override only if needed) -------
# export RENV_PATHS_CACHE=/path/to/shared/renv/cache
# export RENV_PATHS_LIBRARY=/path/to/renv/libraries

# --- misc -------------------------------------------------------------------------------------
export PYTHONPYCACHEPREFIX=${PYTHONPYCACHEPREFIX:-$HOME/.cache/pycache}
export BIND_PATHS=${BIND_PATHS:-/nemo,/camp,/flask}           # folders visible inside the container

# activate the venv when sourced inside the container
if [ -n "${APPTAINER_CONTAINER:-${SINGULARITY_CONTAINER:-}}" ] && [ -f "$PROJECT_VENV/bin/activate" ]; then
  source "$PROJECT_VENV/bin/activate"
fi
