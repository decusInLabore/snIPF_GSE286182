#!/usr/bin/env bash
#SBATCH --job-name=cellxgene_convert
#SBATCH --partition=ncpu
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --output=cellxgene_convert.%j.out
#
# Stand-alone Slurm wrapper for sc-main-convert-anndata-object-to-CELLxGENE-andata-object.
# Copy into the project's Slurm folder, set the four paths below (or export them), add --account if your site needs it.
#   sbatch --export=ALL,CXG_WHICH=geosketch cellxgene_convert.sh
#   sbatch --export=ALL,CXG_WHICH=full --mem=96G --time=04:00:00 cellxgene_convert.sh   # ~500k cells; after analyst approval
# Memory seen: 50k cells x 41k genes ~7 GB; 490k cells ~36 GB (14 min incl. validation).
# Fill the GENCODE cache once on a node with internet:
#   $PYTHON cellxgene_convert.py --project-dir $CXG_PROJECT_DIR --params $CXG_PARAMS --download-only
set -euo pipefail
export CXG_PROJECT_DIR=${CXG_PROJECT_DIR:?set the project folder}
export CXG_PARAMS=${CXG_PARAMS:?set the parameter yaml (absolute or relative to the project folder)}
export CXG_WHICH=${CXG_WHICH:-}
SKILL_DIR=${SKILL_DIR:?set the folder of this skill}
PYTHON=${PYTHON:?set the python of a venv with cellxgene-schema installed}
# optional: modules to load (e.g. MODULES="Singularity/3.6.4") and a container prefix
# (e.g. CONTAINER="singularity exec --bind /nemo:/nemo --bind /camp:/camp /path/image.sif")
if [ -n "${MODULES:-}" ]; then ml $MODULES; fi
CONTAINER=${CONTAINER:-}
echo "node $(hostname)  which=${CXG_WHICH:-default}  params=$CXG_PARAMS"
$CONTAINER "$PYTHON" -u "$SKILL_DIR/scripts/cellxgene_convert.py"
