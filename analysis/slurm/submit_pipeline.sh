#!/usr/bin/env bash
# submit_pipeline.sh - submit the whole V2 analysis as a chain of Slurm jobs (run on the login node from analysis/).
#   bash slurm/submit_pipeline.sh [first_dependency_jobid]
# 1 pre-processing (all cells) -> 2 downstream main-book chapters -> 3 DGE book (DGE, CCC, DA, MOFAcell) -> 4 render + check
# geosketch vs full: SNIPF632_USE_GEOSKETCH=0 bash slurm/submit_pipeline.sh  (exported to every job; unset = design yaml)
set -euo pipefail
DEP=${1:+--dependency=afterok:$1}
j1=$(sbatch --parsable $DEP --job-name=snipf632_pre --time=24:00:00 --cpus-per-task=64 --mem=500G \
     --export=ALL,BOOK=01_main_analysis,NOTEBOOKS="01_setup_design 02_reference_gene_sets 03_load_qc 04_ambient_doublets 05_normalise_pca_sketch",SNIPF632_DEV=0 slurm/run_notebooks.sh)
j2=$(sbatch --parsable --dependency=afterok:$j1 --job-name=snipf632_sketch --time=24:00:00 --cpus-per-task=32 --mem=200G \
     --export=ALL,BOOK=01_main_analysis,NOTEBOOKS="06a_qc_cell_cycle_scan 06b_qc_integration_scan 06_integration 07_clustering_annotation 08_dimred_plots 09_cell_cycle 10_cell_numbers 11_average_expression 12_cluster_markers 13_heatmaps_dotplots_violins",SNIPF632_DEV=0 slurm/run_notebooks.sh)
j3=$(sbatch --parsable --dependency=afterok:$j2 --job-name=snipf632_dge --time=48:00:00 --cpus-per-task=16 --mem=128G \
     --export=ALL,BOOK=02_dge_analysis,NOTEBOOKS="01_dge_pseudobulk 02_dge_tables 03_dge_volcano_ma 04_dge_ora 05_dge_fgsea 06_ccc_consensus 07_ccc_differential 08_ccc_tensor 09_da_proportions 10_da_milo 11_mofa_covariates 12_mofa_model 13_mofa_interpretation",SNIPF632_DEV=0 slurm/run_notebooks.sh)
j4=$(sbatch --parsable --dependency=afterok:$j3 slurm/render_books.sh)
echo "pre=$j1 sketch=$j2 dge=$j3 render=$j4"
