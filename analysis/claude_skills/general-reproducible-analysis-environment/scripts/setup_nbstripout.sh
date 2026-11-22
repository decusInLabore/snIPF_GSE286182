#!/usr/bin/env bash
# setup_nbstripout.sh <repo_dir> - commit notebooks WITHOUT outputs (run inside the container, venv active).
# Writes/extends <repo>/.gitattributes (committed) and installs the nbstripout git filter in this clone
# (.git/config, per clone: every co-worker runs this once in their own clone).
set -euo pipefail
REPO=${1:?git repository folder}
cd "$REPO"; git rev-parse --git-dir >/dev/null
PY=${PROJECT_VENV:+$PROJECT_VENV/bin/python}; PY=${PY:-python3}
"$PY" -m nbstripout --version >/dev/null 2>&1 || "$PY" -m pip install nbstripout
grep -qs '^\*\.ipynb filter=nbstripout' .gitattributes || echo '*.ipynb filter=nbstripout' >> .gitattributes
grep -qs '^\*\.ipynb diff=ipynb' .gitattributes || echo '*.ipynb diff=ipynb' >> .gitattributes
"$PY" -m nbstripout --install --attributes .gitattributes
git config filter.nbstripout.required true
"$PY" -m nbstripout --status
echo "nbstripout active in $REPO - commit .gitattributes; notebooks are committed without outputs"
