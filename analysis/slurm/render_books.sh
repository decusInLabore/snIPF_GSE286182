#!/usr/bin/env bash
#SBATCH --job-name=snipf632_render
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
# Render the Quarto books from the executed notebooks (inside the container), then run the house report check.
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
export SINGULARITYENV_QUARTO_PYTHON=$VENV/bin/python SINGULARITYENV_PROJECT_VENV=$VENV
export SINGULARITYENV_SNIPF632_USE_GEOSKETCH=${SNIPF632_USE_GEOSKETCH:-}
$SING bash -c "source $VENV/bin/activate && python $MOD/tools/make_mode_banner.py"
CHK=$MOD/claude_skills/general-html-report-style/style/check_report.py
$SING bash -c "source $VENV/bin/activate && cd $MOD/01_main_analysis && bash render_book.sh"
$SING bash -c "source $VENV/bin/activate && cd $MOD/02_dge_analysis && quarto render"
if [ -f $MOD/04_metaflux_analysis/03_metaflux_compartments.ipynb ]; then
  $SING bash -c "source $VENV/bin/activate && cd $MOD/04_metaflux_analysis && quarto render"
fi
for b in 01_main_analysis 02_dge_analysis 04_metaflux_analysis; do
  [ -d $PROJECT_DIR/html_local/analysis/$b ] || continue
  $SING bash -c "source $VENV/bin/activate && python $CHK $PROJECT_DIR/html_local/analysis/$b --quarto $MOD/$b/_quarto.yml" || echo "CHECK_FAILED $b"
done
echo RENDER_DONE
