#!/usr/bin/env bash
# submit_pipeline.sh - submit the sketch-pilot analysis as a chain of Slurm jobs (run on the login node from analysis/).
#   bash slurm/submit_pipeline.sh [first_dependency_jobid]
# 1 pre-processing (all nuclei, chapters 01-05) -> 2 geosketch chapters (06a ... 13, in book order: figure numbers are baked in at execution) -> 3 render + check
# geosketch vs full: SNIPF632_USE_GEOSKETCH=0 bash slurm/submit_pipeline.sh  (exported to every job; unset = design yaml)
# The DGE / CCC / DA / MOFA, metaflux and biologic books of the template are not part of the pilot.
set -euo pipefail
DEP=${1:+--dependency=afterok:$1}
j1=$(sbatch --parsable $DEP --job-name=snipf632_pre --time=24:00:00 --cpus-per-task=64 --mem=500G \
     --export=ALL,BOOK=01_main_analysis,NOTEBOOKS="01_setup_design 02_reference_gene_sets 03_load_qc 04_ambient_doublets 05_normalise_pca_sketch",SNIPF632_DEV=0 slurm/run_notebooks.sh)
j2=$(sbatch --parsable --dependency=afterok:$j1 --job-name=snipf632_sketch --time=48:00:00 --cpus-per-task=32 --mem=200G \
     --export=ALL,BOOK=01_main_analysis,NOTEBOOKS="06a_qc_cell_cycle_scan 06b_qc_integration_scan 06_integration 06c_umap_parameter_sweep 07_clustering_annotation 08_dimred_plots 09_cell_cycle 10_cell_numbers 11_average_expression 12_cluster_markers 13_heatmaps_dotplots_violins",SNIPF632_DEV=0 slurm/run_notebooks.sh)
j3=$(sbatch --parsable --dependency=afterok:$j2 slurm/render_books.sh)
echo "pre=$j1 sketch=$j2 render=$j3"
