#!/usr/bin/env bash
#SBATCH --job-name=snipf632_webdeploy
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
# Guarded BioLOGIC web deploy (skill sc-create-biologic-website): re-run the house report check
# (general-html-report-style/style/check_report.py) on the books in CHECK_BOOKS and abort on any FAIL;
# then execute notebook 04_biologic/03_biologic_web_deploy (flat copy to the web folder, backup, verify).
#   sbatch --export=ALL,CHECK_BOOKS="05_metaflux_analysis" slurm/web_deploy_checked.sh
set -euo pipefail
. "${SLURM_SUBMIT_DIR}/slurm/lib/preamble.sh"
CHK=$MOD/claude_skills/general-html-report-style/style/check_report.py
for b in ${CHECK_BOOKS:-05_metaflux_analysis}; do
  $SING bash -c "source $VENV/bin/activate && python $CHK $PROJECT_DIR/html_local/analysis/$b --quarto $MOD/$b/_quarto.yml" \
    || { echo "REPORT CHECK FAILED for $b - web deploy aborted"; exit 3; }
done
export SINGULARITYENV_PROJECT_VENV=$VENV SINGULARITYENV_SNIPF632_DEV=0
$SING bash -c "source $VENV/bin/activate && cd $MOD/04_biologic && jupyter nbconvert --to notebook --execute --inplace \
    --ExecutePreprocessor.timeout=-1 --ExecutePreprocessor.kernel_name=snipf632_venv_310 03_biologic_web_deploy.ipynb"
$SING bash -c "source $VENV/bin/activate && python $MOD/tools/coalesce_streams.py $MOD/04_biologic/03_biologic_web_deploy.ipynb"
echo WEB_DEPLOY_OK
