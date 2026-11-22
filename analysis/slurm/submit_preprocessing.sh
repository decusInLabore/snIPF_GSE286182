#!/usr/bin/env bash
# submit_preprocessing.sh - chapters 01-05 of 01_main_analysis on ALL nuclei (run on the login node from analysis/).
#   bash slurm/submit_preprocessing.sh            # real run (64 cores, 500G)
#   DEV=1 bash slurm/submit_preprocessing.sh      # smoke test on 1,500 nuclei per core (outputs in workdir/analysis_dev)
set -euo pipefail
DEV=${DEV:-0}
sbatch --parsable --job-name=snipf632_pre$([ "$DEV" = 1 ] && echo _dev) --time=24:00:00 --cpus-per-task=64 --mem=500G \
  --export=ALL,BOOK=01_main_analysis,NOTEBOOKS="01_setup_design 02_reference_gene_sets 03_load_qc 04_ambient_doublets 05_normalise_pca_sketch",SNIPF632_DEV=$DEV,DX_WORKERS=24 slurm/run_notebooks.sh
