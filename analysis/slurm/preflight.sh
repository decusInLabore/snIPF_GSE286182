#!/usr/bin/env bash
#SBATCH --job-name=preflight
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=00:10:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=slurm/logs/%x.%j.out
#SBATCH --error=slurm/logs/%x.%j.err
#
# Validate the environment INSIDE the container before committing hours to a
# real job. Edit PY_PKGS / R_PKGS / INPUTS for the analysis at hand.
set -euo pipefail
# Slurm stages this script into /tmp/slurmd/job<id>/, so "$(dirname $0)" is NOT
# the module directory. $SLURM_SUBMIT_DIR is the directory sbatch was run from.
. "${SLURM_SUBMIT_DIR:-$(dirname "$0")}/slurm/lib/preamble.sh"

PY_PKGS=${PY_PKGS:-"numpy pandas scipy"}
R_PKGS=${R_PKGS:-"Seurat ComplexHeatmap edgeR"}
INPUTS=${INPUTS:-""}

echo "== node =="; hostname; nproc; free -g | head -2
echo "== container =="; echo "$IMG"

echo "== python stack inside the image =="
$SING "$VENV/bin/python" - <<EOF
import importlib
for m in "${PY_PKGS}".split():
    try:
        mod = importlib.import_module(m)
        print(f"{m:<16}", getattr(mod, "__version__", "(no __version__)"))
    except Exception as e:
        print(f"{m:<16} MISSING -> {type(e).__name__}"); raise SystemExit(1)
EOF

echo "== R stack inside the image (resolved libPaths) =="
$SING Rscript -e "
cat('R', as.character(getRversion()), '\n'); print(.libPaths())
pk <- strsplit('${R_PKGS}', ' ')[[1]]
missing <- character(0)
for (p in pk) {
  v <- tryCatch(as.character(packageVersion(p)), error = function(e) NA_character_)
  cat(sprintf('%-18s %s\n', p, ifelse(is.na(v), 'MISSING', v)))
  if (is.na(v)) missing <- c(missing, p)
}
if (length(missing)) { cat('MISSING:', paste(missing, collapse=', '), '\n'); quit(status = 1) }
"

if [ -n "$INPUTS" ]; then
  echo "== inputs =="
  for f in $INPUTS; do
    [ -e "$f" ] && ls -la "$f" || { echo "MISSING INPUT: $f"; exit 1; }
  done
fi
echo "PREFLIGHT OK"
