#!/usr/bin/env bash
#SBATCH --job-name=snipf632_cellxgene
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
#
# Convert the final project AnnData object to the CELLxGENE schema (skill
# sc-main-convert-anndata-object-to-CELLxGENE-andata-object). Submit from analysis/:
#   sbatch --export=ALL,CXG_WHICH=geosketch slurm/cellxgene_convert.sh
#   sbatch --export=ALL,CXG_WHICH=full --mem=400G --time=24:00:00 slurm/cellxgene_convert.sh   # after analyst approval
# The GENCODE cache (workdir/cellxgene/reference) must be filled first on a node with internet:
#   python .../cellxgene_convert.py --project-dir <project> --params <yaml> --download-only
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
export CXG_PROJECT_DIR="$PROJECT_DIR"
export CXG_PARAMS=${CXG_PARAMS:-scripts/snIPF_GSE286182/design/SNIPF632.cellxgene.yaml}
export CXG_WHICH=${CXG_WHICH:-geosketch}
echo "node $(hostname)  which=$CXG_WHICH  params=$CXG_PARAMS"
$SING "$VENV/bin/python" -u \
  "$MOD/claude_skills/sc-main-convert-anndata-object-to-CELLxGENE-andata-object/scripts/cellxgene_convert.py"
