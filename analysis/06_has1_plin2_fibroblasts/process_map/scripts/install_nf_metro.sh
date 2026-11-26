#!/usr/bin/env bash
# Install nf-metro into the ACTIVE Python environment (venv / conda). Picks the newest release for the interpreter:
# nf-metro >= 1.0 requires Python >= 3.11; 0.7.2 is the newest release for Python 3.10.
set -euo pipefail
PY=${PYTHON:-python3}
if "$PY" -c 'import sys; sys.exit(0 if sys.version_info >= (3, 11) else 1)'; then SPEC="nf-metro"; else SPEC="nf-metro==0.7.2"; fi
"$PY" -m pip install "$SPEC" "cairosvg>=2.5"
"$PY" -c 'import nf_metro, cairosvg; print("nf-metro", nf_metro.__version__, "| cairosvg", cairosvg.__version__)'
