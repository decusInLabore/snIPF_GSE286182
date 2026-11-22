#!/usr/bin/env bash
#SBATCH --job-name=snipf632_render
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
# Render the Quarto book(s) from the executed notebooks (inside the container), then run the house report check.
# Books: BOOKS="01_main_analysis" (sketch pilot default; the DGE / metaflux / biologic books of the template are not part of the pilot).
#   sbatch --export=ALL,BOOKS="01_main_analysis 02_fibrosis_progression" slurm/render_books.sh
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
BOOKS=${BOOKS:-01_main_analysis}
export SINGULARITYENV_QUARTO_PYTHON=$VENV/bin/python SINGULARITYENV_PROJECT_VENV=$VENV
export SINGULARITYENV_SNIPF632_USE_GEOSKETCH=${SNIPF632_USE_GEOSKETCH:-}
$SING bash -c "source $VENV/bin/activate && python $MOD/tools/make_mode_banner.py"
CHK=$MOD/claude_skills/general-html-report-style/style/check_report.py
for b in $BOOKS; do
  if [ -f $MOD/$b/render_book.sh ]; then
    $SING bash -c "source $VENV/bin/activate && cd $MOD/$b && bash render_book.sh"      # process map chapter rendered last
  else
    $SING bash -c "source $VENV/bin/activate && cd $MOD/$b && quarto render"
  fi
done
for b in $BOOKS; do
  [ -d $PROJECT_DIR/html_local/analysis/$b ] || continue
  $SING bash -c "source $VENV/bin/activate && python $CHK $PROJECT_DIR/html_local/analysis/$b --quarto $MOD/$b/_quarto.yml" || echo "CHECK_FAILED $b"
done
echo RENDER_DONE
