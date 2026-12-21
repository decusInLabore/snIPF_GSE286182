#!/usr/bin/env bash
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
. slurm/lib/preamble.sh
$SING "$VENV/bin/python" -u claude_skills/bulkRNAseq-powerpoint-presentation/scripts/build_presentation.py 08_discovery/presentation_spec.yaml
