#!/usr/bin/env bash
# Render book 08_discovery (run inside the container from slurm/render_books.sh, BOOKS=08_discovery).
set -euo pipefail
quarto render
