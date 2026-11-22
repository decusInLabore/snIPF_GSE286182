#!/usr/bin/env bash
# document_env.sh <project_dir> - run INSIDE the container with the env file sourced.
# Writes the environment record to <project_dir>/envs/:
#   r450.python310.ubuntu.22.04.def   container definition (copied from the skill reference, or downloaded)
#   venv.lock                         pip freeze of $PROJECT_VENV
#   container_info.txt                image path, size, sha256 (when the image is in envs/), apptainer + tool versions
#   R_sessionInfo.txt, quarto_version.txt, conda_envs.txt (if conda is used)
#   renv_locks.txt                    list of renv.lock files of all analysis modules
#   ENVIRONMENT.md                    human-readable summary (regenerated)
set -euo pipefail
P=${1:?project folder}; E="$P/envs"; mkdir -p "$E"
HERE=$(cd "$(dirname "$0")" && pwd); SKILL=$(dirname "$HERE")
DEF_URL=https://raw.githubusercontent.com/decusInLabore/singularityInstance/main/definition_files/r450.python310.ubuntu.22.04.def
# 1 .def
if curl -fsSL -m 30 "$DEF_URL" -o "$E/r450.python310.ubuntu.22.04.def.new" 2>/dev/null; then
  mv "$E/r450.python310.ubuntu.22.04.def.new" "$E/r450.python310.ubuntu.22.04.def"; DEF_SRC="$DEF_URL"
else
  rm -f "$E/r450.python310.ubuntu.22.04.def.new"
  cp "$SKILL/reference/r450.python310.ubuntu.22.04.def" "$E/"; DEF_SRC="skill reference copy (download failed)"
fi
# 2 pip freeze
if [ -n "${PROJECT_VENV:-}" ] && [ -x "$PROJECT_VENV/bin/python" ]; then
  "$PROJECT_VENV/bin/python" -m pip freeze > "$E/venv.lock"; PYV=$("$PROJECT_VENV/bin/python" --version 2>&1)
else
  echo "WARNING: PROJECT_VENV not set or missing - venv.lock not written" >&2; PYV="n/a"
fi
# 3 container info
IMG=${APPTAINER_CONTAINER:-${SINGULARITY_CONTAINER:-${CONTAINER_IMG:-unknown}}}
{
  echo "image: $IMG"
  [ -f "$IMG" ] && echo "size_bytes: $(stat -c%s "$IMG")" && echo "modified: $(stat -c%y "$IMG")"
  echo "docker_hub: docker://boeings/r450.python310.ubuntu.22.04"
  echo "crick_path: /flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif"
  echo "apptainer: $( (apptainer --version || singularity --version) 2>/dev/null || echo 'n/a (run inside the container)')"
  echo "os: $(. /etc/os-release 2>/dev/null && echo "$PRETTY_NAME")"
  echo "python_venv: ${PROJECT_VENV:-n/a} ($PYV)"
  echo "R: $(R --version 2>/dev/null | grep -m1 '^R version')"
  echo "renv_cache: ${RENV_PATHS_CACHE:-<container default>}"
  echo "def_source: $DEF_SRC"
  echo "date: $(date -Iseconds)  user: $USER"
} > "$E/container_info.txt"
# 3b image checksum + Docker Hub digest (sha256 cached; only hashed again when the image changes)
if [ -f "$IMG" ]; then bash "$HERE/image_fingerprint.sh" "$IMG" "$E" "${DOCKER_TAG:-2026.11}" > /dev/null || true; fi
# 4 R / quarto / conda
Rscript -e 'sessionInfo(); cat("\nrenv", as.character(packageVersion("renv")), "\n")' > "$E/R_sessionInfo.txt" 2>&1 || true
(quarto --version 2>/dev/null || echo n/a) > "$E/quarto_version.txt"
if command -v conda >/dev/null 2>&1 && conda env list 2>/dev/null | grep -qv '^#'; then conda env list > "$E/conda_envs.txt" 2>&1 || true; fi
# 5 renv locks of all modules
find "$P/scripts" -name renv.lock -not -path '*/renv/*' -printf '%TY-%Tm-%Td  %p\n' 2>/dev/null | sed "s|$P/||" | sort > "$E/renv_locks.txt" || true
# 6 summary
{
  echo "# Analysis environment"; echo
  echo "Generated $(date -Iseconds) by document_env.sh (skill general-reproducible-analysis-environment)."; echo
  echo "| item | value |"; echo "|---|---|"
  while IFS=': ' read -r k v; do echo "| $k | $v |"; done < "$E/container_info.txt"
  echo; echo "Files: \`r450.python310.ubuntu.22.04.def\`, \`venv.lock\` ($(wc -l < "$E/venv.lock" 2>/dev/null || echo 0) packages),"
  echo "\`R_sessionInfo.txt\`, \`quarto_version.txt\`, \`renv_locks.txt\` ($(wc -l < "$E/renv_locks.txt") module lock files)."
  echo; echo "Re-create: see \`envs/README.md\`."
} > "$E/ENVIRONMENT.md"
echo "environment documented in $E"; ls -1 "$E"
