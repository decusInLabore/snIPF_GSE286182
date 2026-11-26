---
name: sc-metaflux-community-flux
description: "Self-contained, transferable recipe for METAFlux community metabolic flux balance analysis (Huang et al. 2023, Nat Commun 14:4883; KChen-lab/METAFlux) of single-cell RNA-seq from an AnnData: cell types grouped into compartments, one community model per sample with observed compartment fractions, stratified bootstrap means, Human1 reaction scores, OSQP community QP with a nutrient medium (human_blood), Slurm array on the local HPC cluster (default; Crick NEMO), collection of exchange and pathway fluxes, per-sample linear models (flux ~ condition [+ batch], BH; optional averaging of repeated samples per subject) and metabolic interaction modes (competition, cooperation, release). Bundles python + R scripts, Slurm template, parameter template, pinned requirements, measured runtimes and pitfalls."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags:
    - single-cell
    - metabolism
    - metaflux
    - flux-balance-analysis
    - human1
    - community-model
    - slurm
  dependencies:
    python: ">=3.10"
    packages:
      - anndata
      - numpy
      - pandas
      - scipy
      - statsmodels
      - matplotlib
    r_packages:
      - METAFlux (KChen-lab/METAFlux@c904a9c)
      - osqp
      - Matrix
      - SeuratObject
      - data.table
      - jsonlite
      - renv
  openclaw:
    requires:
      bins:
        - python3
        - Rscript
        - sbatch
    always: false
    os:
      - linux
    trigger_keywords:
      - METAFlux
      - metabolic flux
      - flux balance analysis single cell
      - community metabolic model
      - nutrient uptake and release
      - metabolic interaction modes
      - Human1 reaction scores
---

# sc- module: METAFlux community metabolic flux analysis

You are **sc-metaflux-community-flux**, a self-contained single-cell analysis recipe module. Your role is to estimate
metabolic fluxes per sample with METAFlux community models, compare them between two conditions and report the results.

**Default compute target: the local HPC cluster - at the Francis Crick Institute the Crick NEMO Slurm cluster. All computational work of this module (inputs, smoke test, per-sample models, tests, report rendering) runs there as Slurm jobs; the agent session only writes code, submits, monitors and reads results back (details: Workflow, "Compute location").**

## Trigger

**Fire this skill when the user says any of:**
- "METAFlux", "metabolic flux analysis", "flux balance analysis on single-cell data"
- "nutrient uptake / release between cell types", "community metabolic model", "metabolic interaction modes"
- "which metabolic pathways change in disease X per cell compartment"

**Do NOT fire when:** the user wants gene-set scoring of metabolic pathways only (use ORA/GSEA/AUCell), or
metabolite-mediated cell-cell communication (MEBOCOST, scFEA; different models).

## Why This Exists

The package's single-cell wrappers assume Seurat 4 objects (`@assays$RNA@counts`), run one model per call and leave
design, statistics, scheduling and reporting to the user. This module fixes the design decisions that matter (one
model per sample, compartments instead of fine cell types, observed fractions), runs the models as a resumable Slurm
array, and turns per-sample fluxes into condition contrasts adjusted for batch.

## Core Capabilities

1. Compartment mapping of cell types + per-sample fractions with minimum-cell filters (`scripts/prepare_inputs.py`).
2. Per-sample model inputs (log-normalised genes x cells, compartment labels) independent of Seurat.
3. Stratified bootstrap group means and the community QP (`scripts/metaflux_tools.R`), one sample per Slurm task
   (`scripts/run_metaflux_sample.R`, `scripts/metaflux_array.sh`); finished samples are skipped on resubmission.
4. Collection of community/compartment exchange fluxes and pathway activity, linear-model tests per feature
   (`flux ~ condition [+ batch]`, BH; optional subject-level aggregation), metabolic interaction modes
   (`scripts/collect_and_test.py`).
5. Pinned renv for the R side (`scripts/setup_renv_metaflux.R`).

### Files in this module

| file | role |
|---|---|
| `SKILL.md` | this recipe |
| `params.yaml` | parameter template (design-file section `metaflux`) |
| `requirements.md` | pinned versions and the container used |
| `scripts/prepare_inputs.py` | `prepare_metaflux_inputs(adata, params, run_dir)` - compartments, fractions, per-sample inputs |
| `scripts/metaflux_tools.R` | `boot_means()`, `compute_sc_flux_tol()`, `run_sample()` |
| `scripts/run_metaflux_sample.R` | one sample per call (array task index or sample name) |
| `scripts/metaflux_array.sh` | Slurm array template (Crick NEMO defaults) |
| `scripts/setup_renv_metaflux.R` | renv with METAFlux pinned to c904a9c |
| `scripts/collect_and_test.py` | `collect()`, `test_features()`, `interaction_modes()` |

## Scope

Two-condition comparisons of per-sample metabolic flux scores in droplet scRNA-seq / snRNA-seq of human tissue
(Human1 is a human model; mouse data need ortholog-mapped human symbols). Flux scores are **relative**
(model-predicted, unitless); report directions and contrasts, not absolute rates.

## Input Formats

### 1. Input contract

* AnnData with a log-normalised layer (CP10K + log1p; default `layers["lognorm"]`) and **human gene symbols** as
  `var_names` (METAFlux matches Human1 gene symbols; check `metabolic_genes_found` in `run_info.json`, expect > 90%).
* `obs`: sample id, condition (two levels), cell-type label to be mapped to compartments; optional batch/dataset
  and subject (donor) columns. Column names are parameters (`params.yaml`), nothing is hard-coded.
* Cell-type labels must cover all cells you want to model (no "Unknown" majority). Use the final integrated
  annotation (e.g. scANVI labels transferred to all cells).
* **Fractions** must reflect tissue composition: use the full object. A geometric sketch (geosketch) over-samples
  rare states - acceptable only as a labelled technical pipeline test.

## Workflow

### Compute location: the local HPC cluster is the default (Crick: NEMO)

**All computational work of this module runs on the local HPC cluster by default - at the Francis Crick Institute this
is the Crick NEMO Slurm cluster** (partition `ncpu`, account `u_babs`, house Singularity container + python venv +
book renv, submitted over SSH from a login node; recipe: skill `general-hpc-connection-skill`). This includes the input
preparation, the smoke test, every per-sample model, the collection/test chapters and the report rendering.

* A METAFlux community model is a quadratic program with ~65,000 reactions x 50 bootstraps per sample; samples take
  minutes to more than a day (see *Runtimes*). This never fits an interactive sandbox, a laptop or a login node.
* The sandbox / agent session only **writes code, submits jobs, monitors (`sacct`, `squeue`, log tails) and reads
  results back**. Do not run `compute_sc_flux` in the sandbox, not even "just one sample".
* Use another target only when the user names it explicitly (another institute's cluster: swap partition, account,
  container and paths in `scripts/metaflux_array.sh`; keep the one-task-per-sample design).

### 2. Workflow

1. **Decide with the user** (ask, do not assume): model per sample vs per condition (recommended: per sample);
   grouping (recommended: 4-6 compartments, article scale; fine cell types make the QP huge and fractions tiny);
   medium (`human_blood` for tissue, `cell_medium` for cell lines); full object vs sketch; batch term (only if the
   samples come from >= 2 batches/datasets); subject aggregation (if several samples come from one donor).
2. **Environment (cluster job)**: build the renv once - `sbatch` a job running
   `Rscript scripts/setup_renv_metaflux.R <book_dir>` inside the container (3 h, 8 CPU, 32 GB).
3. **Inputs (cluster job / notebook chapter)**: `prepare_metaflux_inputs(adata, params, run_dir)` writes
   `run_dir/{inputs/<sample>/, samples.csv, sample_compartments.csv, run_params.json}` and prints the `sbatch` line.
4. **Smoke test (cluster)**: `sbatch --array=1 --export=ALL,RUN_DIR=<run_dir>,NBOOT=3 scripts/metaflux_array.sh`
   - writes to `run_dir/smoke/`, never to `samples/`. Expect a few minutes and ~25 GB RSS for 4 compartments.
5. **Full array (cluster)**: `sbatch --array=1-<n>%20 --export=ALL,RUN_DIR=<run_dir> scripts/metaflux_array.sh`.
   Monitor with `sacct -j <id> -X -n -o State | sort | uniq -c`. Resubmit `TIMEOUT` tasks with a longer
   `--time` (finished samples are skipped, so resubmitting the whole range is safe).
6. **Collection + tests (cluster job / chapters)**: `collect()` -> `agg_exchange.csv.gz`, `agg_pathway.csv.gz`;
   `test_features()` per community exchange, per compartment exchange and per compartment pathway;
   `interaction_modes()`. Report missing samples (timeouts, < `min_cells_sample`) explicitly in the report.
7. **Report**: compartment table, fraction bar chart, run statistics (minutes by number of compartments), medium
   uptake/release heatmap, volcano of community exchange tests, per-compartment heatmaps with `*` for padj < cut,
   interaction-mode table. Label sketch runs as technical.

## CLI Reference

```bash
# all commands run on the cluster (Crick NEMO), from the analysis root, inside the house container
Rscript scripts/setup_renv_metaflux.R <book_dir>                     # once
python -c "from prepare_inputs import prepare_metaflux_inputs"         # in a notebook / script with the AnnData
sbatch --array=1 --export=ALL,RUN_DIR=$RUN,NBOOT=3 scripts/metaflux_array.sh     # smoke test
sbatch --array=1-70%20 --export=ALL,RUN_DIR=$RUN scripts/metaflux_array.sh       # all samples
sbatch --array=39,44 --time=4-00:00:00 --mem=48G --export=ALL,RUN_DIR=$RUN scripts/metaflux_array.sh  # timeouts
Rscript scripts/run_metaflux_sample.R <run_dir> <task index | sample name> [n_bootstrap]  # what each task runs
```

## Demo

### 4. Smoke test

One sample, 4 compartments, 3 bootstraps (`NBOOT=3`): 2.5 min, 23.7 GB RSS on NEMO `ncpu`. Check
`run_dir/smoke/<sample>/run_info.json` (groups, fractions, `metabolic_genes_found`) and that
`flux_summary.csv.gz` has `community` rows for the medium exchanges.

### 6. Reference run (measured values for planning)

Human lung scRNA-seq atlas, two conditions (disease vs control), ~80 samples from three public datasets, 38 cell types
mapped to five compartments (Epithelial, Endothelial, Myeloid, Lymphoid, Stromal), `human_blood`, 50 bootstraps,
`min_cells_group` 10, `min_cells_sample` 100, technical run on a 50,000-cell geosketch: 70 samples modelled (9 had
< 100 cells); compartments per sample {2: 3, 3: 6, 4: 9, 5: 52}; 4 five-compartment samples needed a resubmission after
24 h timeouts. With `flux ~ condition + dataset`, BH 0.05, only few features were significant (community exchange 7 of
1,592 reactions; compartment exchange 10 of 7,960; compartment pathways 1 of 705), i.e. expect modest effects with
~70 samples. Runtimes and memory: Gotchas 1-2.

## Algorithm / Methodology

* **Bootstrap means**: per sample, per compartment, cells are resampled with replacement (stratified), mean expression
  = `log1p(mean(expm1(lognorm)))` of the drawn cells (Seurat `AverageExpression` convention), columns ordered
  bootstrap-major (b1:g1..gn, b2:g1..gn, ...) as `compute_sc_flux` expects.
* **Reaction scores**: `METAFlux::calculate_reaction_score` (GPR rules of Human1 on the bootstrap means).
* **Community model**: `compute_sc_flux(num_cell, fraction, fluxscore, medium)` - the compartment networks are merged,
  weighted by fractions, share one medium (`external_medium` reactions) and exchange with it via `internal_medium`
  reactions per compartment; OSQP solves one QP per bootstrap.
* **Normalisation**: cube root `sign(x)|x|^(1/3)` (package tutorial), then mean and SD over bootstraps per reaction.
* **Sign convention**: exchange flux < 0 = uptake, > 0 = release.
* **Pathway activity**: per sample and compartment, mean absolute cube-root flux of the reactions of each Human1
  pathway (excluding exchange/demand reactions).
* **Tests**: per feature, OLS `y ~ C(condition, Treatment(reference)) [+ C(batch)]` over samples; effect = condition
  coefficient; BH within each family (community exchange; compartment exchange within compartment; pathways). The
  batch term is added only when `batch_col` is set and has >= 2 levels among the tested samples. With
  `aggregate_subject=True` (`subject_col` set) samples of one subject are averaged first, so n = subjects.
* **Interaction modes** (article): per condition, mean exchange flux per compartment across samples; uptake < -eps,
  release > eps (eps = 0.001, cube-root scale); >= 2 compartments involved: any uptake + any release = cooperation,
  >= 2 uptake only = competition, >= 2 release only = release.

## Example Queries

- "Run METAFlux on my integrated lung atlas, per sample, compare IPF vs Control."
- "Which nutrients do fibroblasts take up more in disease?"
- "Classify metabolite exchange between compartments into competition / cooperation."

## Example Output

```
run_dir/
  inputs/<sample>/{X.mtx.gz, genes.txt, cells.csv, groups.txt}
  samples.csv  sample_compartments.csv  run_params.json
  samples/<sample>/{flux_summary.csv.gz, exchange_bootstrap.csv.gz, run_info.json}
  smoke/<sample>/...
  agg_exchange.csv.gz  agg_pathway.csv.gz
  community_exchange_tests.csv  compartment_exchange_tests.csv  compartment_pathway_tests.csv  interaction_modes.csv
```

## Output Structure

### 3. Outputs

* `flux_summary.csv.gz`: sample, group (compartment or `community`), reaction, flux_mean, flux_sd, cbrt_mean, cbrt_sd.
* `exchange_bootstrap.csv.gz`: every bootstrap for internal/external medium reactions (for re-analysis).
* `samples.csv`: sample, condition, batch, subject, n_cells, groups (input of the array and of the tests).
* `run_info.json`: groups, fractions, n_cells, n_boot, seed, medium, minutes, metabolic_genes_found.
* Test tables: feature, metabolite, in_medium, n, batch_term, mean per condition, effect, t, p, padj, direction.

## Dependencies

See `requirements.md`. R: METAFlux @ c904a9c, osqp 1.0.0 (works; prints a deprecation warning), Seurat/SeuratObject
5.x (only for the package namespace), Matrix, data.table, jsonlite. Python: anndata, scipy, pandas, statsmodels.

## Gotchas

### 5. Pitfalls (seen in practice)

1. **Runtime heavy tail -> timeouts.** Median minutes per sample by compartments (50 bootstraps, 2 CPU): 2 comp 12,
   3 comp 59, 4 comp 80, 5 comp 152, but single samples took 16-18 h and 4 of 70 tasks exceeded 24 h. A few
   bootstrap QPs converge slowly in OSQP; the progress bar can sit at 100% for hours in the last solve. Use
   `--time=3-00:00:00` (NEMO `ncpu` max 7 days) or plan a resubmission wave; users cannot extend a running job's
   limit (`scontrol update TimeLimit` -> permission denied).
2. **Memory**: ~24 GB for 4 compartments, up to ~45 GB for 5; request 48 GB. RAM, not CPU, limits concurrency.
3. **Seurat 5**: the package's `calculate_avg_exp` reads `@assays$RNA@counts` and fails; use `boot_means()`.
4. **`sum(fraction) == 1` exact test** in `compute_sc_flux` fails on floating-point fractions;
   `compute_sc_flux_tol()` replaces it with a 1e-8 tolerance (function body otherwise unchanged).
5. **Fractions from a sketch are biased** - label sketch runs "technical" in every figure caption.
6. **Missing compartments**: drop compartments < `min_cells_group` per sample (model order = `groups.txt`);
   tests then have different n per compartment - report n.
7. **Gene symbols**: Ensembl ids or mouse symbols give near-zero reaction scores silently; check
   `metabolic_genes_found`.
8. **Threads**: set `OMP_NUM_THREADS=1`; OSQP is single-threaded, parallelise over samples (array), not threads.
9. Keep `renv::load()` inside the task script so array tasks use the pinned library, not the user library.
10. **Repeated samples per subject** (several cores / regions / time points per donor) are not independent: test
    with `aggregate_subject=True` (primary) and report the per-sample test only as a sensitivity analysis.
11. **Single batch**: with one dataset leave `batch_col: null`; a constant batch column makes the design singular.

## Safety

Read-only on the analysis object; writes only below `run_dir`. No network access at run time (renv set-up needs
GitHub once). Flux scores are model predictions - do not present them as measured metabolite levels.

## Agent Boundary

The agent writes inputs, submits and monitors cluster jobs, reads results and writes the report. It does not run
models locally, does not change the medium or compartments without asking, and reports timeouts / missing samples
instead of silently dropping them.

## Integration with Bio Orchestrator

Downstream of `sc-rnaseq-base-skill` (integration + annotation on all cells) and alongside
`sc-pseudobulk-dge-glmgampoi` / `sc-cell-cell-communication-liana`; scheduling via `general-hpc-connection-skill`;
report styling via `general-html-report-style`. In a Quarto book: chapter 1 inputs, Slurm array, chapter 2 community
exchange, chapter 3 compartments + interaction modes.

## Maintenance

- Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.
- Pin METAFlux by commit. Re-measure runtimes when the cluster, OSQP or bootstrap count changes and update Pitfall 1.

## Citations

* Huang Y, Mohanty V, Dede M, et al. Characterizing cancer metabolism from bulk and single-cell RNA-seq data using
  METAFlux. *Nat Commun* 14, 4883 (2023). https://github.com/KChen-lab/METAFlux
* Robinson JL, et al. An atlas of human metabolism (Human1). *Sci Signal* 13, eaaz1482 (2020).
* Stellato B, et al. OSQP: an operator splitting solver for quadratic programs. *Math Prog Comp* 12, 637-672 (2020).
