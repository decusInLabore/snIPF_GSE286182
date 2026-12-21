#!/bin/bash
# pull_libreoffice_image.sbatch - one-off: pull the pinned headless LibreOffice image into <project>/envs/libreoffice/
# (skill bulkRNAseq-publish-powerpoint-presentation-on-biologic). NEMO has no LibreOffice module.
#   sbatch --export=ALL,PROJECT=<project> pull_libreoffice_image.sbatch
#SBATCH --job-name=libreoffice_pull
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=%x.%j.out
set -euo pipefail
: "${PROJECT:?set PROJECT to the project folder}"
IMAGE_REF=${IMAGE_REF:-docker://gotenberg/gotenberg@sha256:e33b622c3bdea412eed6790d4e9cf0c63aa356157703409f9052a6b11ca6e08f}
IMAGE_TAG=${IMAGE_TAG:-gotenberg/gotenberg:9.11.1-libreoffice}
OUT=$PROJECT/envs/libreoffice
SIF=$OUT/gotenberg_9.11.1-libreoffice.sif
module load Singularity/3.11.3
mkdir -p "$OUT" "$PROJECT/workdir/tmp/singularity_cache"
export SINGULARITY_CACHEDIR=$PROJECT/workdir/tmp/singularity_cache
export SINGULARITY_TMPDIR=$PROJECT/workdir/tmp
[ -s "$SIF" ] || singularity pull "$SIF" "$IMAGE_REF"
VER=$(singularity exec "$SIF" bash -c 'soffice --version 2>/dev/null || /usr/lib/libreoffice/program/soffice --version' | head -1)
SHA=$(sha256sum "$SIF" | cut -d' ' -f1)
cat > "$OUT/libreoffice_image.json" <<EOF
{"image": "$IMAGE_TAG", "pulled_from": "$IMAGE_REF", "sif": "$SIF", "sif_sha256": "$SHA",
 "libreoffice_version": "$VER", "pulled_on": "$(date -I)", "purpose": "headless pptx -> pdf for the slide export"}
EOF
cat "$OUT/libreoffice_image.json"
