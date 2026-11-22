#!/usr/bin/env bash
#SBATCH --job-name=snipf632_nb
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=64
#SBATCH --mem=500G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
# Execute chapter notebooks IN PLACE (outputs stored in the .ipynb; Quarto renders them later without re-executing).
#   sbatch --export=ALL,BOOK=01_main_analysis,NOTEBOOKS="03_load_qc 04_ambient_doublets",SNIPF632_DEV=0 slurm/run_notebooks.sh
#   full-data re-run of downstream chapters: add SNIPF632_USE_GEOSKETCH=0 to --export
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
BOOK=${BOOK:?set BOOK}; NOTEBOOKS=${NOTEBOOKS:?set NOTEBOOKS}
export SNIPF632_DEV=${SNIPF632_DEV:-0}
export SINGULARITYENV_PROJECT_VENV=$VENV SINGULARITYENV_SNIPF632_DEV=$SNIPF632_DEV
# central geosketch / full switch (lib/snipf632.py geosketch_mode): SNIPF632_USE_GEOSKETCH=0 -> full object, 1 -> geosketch,
# unset -> design objects.use_geosketch. Pre-processing chapters always use all cells.
export SINGULARITYENV_SNIPF632_USE_GEOSKETCH=${SNIPF632_USE_GEOSKETCH:-}
# Stan toolchain for sccomp (09_da_proportions): shared CmdStan install and compiled-model cache
export CMDSTAN=${CMDSTAN:-/nemo/stp/babs/working/boeings/package_caches/cmdstan/cmdstan-2.38.0}
export SCCOMP_CACHE=${SCCOMP_CACHE:-/nemo/stp/babs/working/boeings/package_caches/sccomp_models}
export SINGULARITYENV_CMDSTAN=$CMDSTAN SINGULARITYENV_SCCOMP_CACHE=$SCCOMP_CACHE
export CELLTYPIST_FOLDER=$PROJECT_DIR/workdir/analysis_cache/celltypist_models; export SINGULARITYENV_CELLTYPIST_FOLDER=$CELLTYPIST_FOLDER
echo "== $(hostname) cpus=${SLURM_CPUS_PER_TASK} book=$BOOK dev=$SNIPF632_DEV geosketch=${SNIPF632_USE_GEOSKETCH:-design} notebooks: $NOTEBOOKS"
for nb in $NOTEBOOKS; do
  t0=$SECONDS; echo "== $(date +%T) start $nb"
  $SING bash -c "source $VENV/bin/activate && cd $MOD/$BOOK && jupyter nbconvert --to notebook --execute --inplace \
      --ExecutePreprocessor.timeout=-1 --ExecutePreprocessor.kernel_name=snipf632_venv_310 $nb.ipynb"
  $SING bash -c "source $VENV/bin/activate && python $MOD/tools/coalesce_streams.py $MOD/$BOOK/$nb.ipynb"   # rpy2 output fragments -> one block
  echo "== $(date +%T) done $nb in $(( (SECONDS - t0) / 60 )) min"
done
echo NOTEBOOKS_OK
