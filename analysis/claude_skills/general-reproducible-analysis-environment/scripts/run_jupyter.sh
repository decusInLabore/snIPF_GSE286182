#!/usr/bin/env bash
# run_jupyter.sh <project_dir> [port] - start Jupyter in the container with the project folders bound.
set -euo pipefail
P=${1:?project folder}; PORT=${2:-8888}
source "$P/envs/env.$USER.sh"
APP=$(command -v apptainer || command -v singularity)
exec "$APP" exec --bind "${BIND_PATHS}" --pwd "$P" "$CONTAINER_IMG" bash -c \
  "source '$P/envs/env.$USER.sh' && jupyter lab --no-browser --ip=0.0.0.0 --port=$PORT --notebook-dir='$P'"
