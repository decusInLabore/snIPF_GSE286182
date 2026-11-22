#!/usr/bin/env bash
# get_container.sh <project_dir> [tag]
# Crick nemo: use the pre-built image under /flask. Otherwise pull boeings/r450.python310.ubuntu.22.04:<tag>
# from Docker Hub into <project_dir>/envs/. Prints the image path to use as CONTAINER_IMG.
set -euo pipefail
PROJECT_DIR=${1:?project folder}; TAG=${2:-2026.11}
CRICK=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
HERE=$(cd "$(dirname "$0")" && pwd)
if [ -r "$CRICK" ]; then
  echo "Crick image available: $CRICK"
  bash "$HERE/image_fingerprint.sh" "$CRICK" "$PROJECT_DIR/envs" "$TAG"
  echo "CONTAINER_IMG=$CRICK"; exit 0
fi
APP=$(command -v apptainer || command -v singularity || true)
[ -n "$APP" ] || { echo "apptainer/singularity not found - install it or load the module first" >&2; exit 1; }
OUT="$PROJECT_DIR/envs/r450.python310.ubuntu.22.04_${TAG}.sif"
if [ ! -f "$OUT" ]; then
  "$APP" pull "$OUT" "docker://boeings/r450.python310.ubuntu.22.04:${TAG}"
fi
sha256sum "$OUT" > "$OUT.sha256"
bash "$HERE/image_fingerprint.sh" "$OUT" "$PROJECT_DIR/envs" "$TAG"
echo "CONTAINER_IMG=$OUT"
