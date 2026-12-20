---
name: discovery-adaptor-scrnaseq
description: >-
  Turn a finished single-cell or single-nucleus RNA-seq analysis - an annotated AnnData plus
  pseudobulk DGE, cell proportions, Milo and MOFA results - into the discovery input
  contract, so that every discovery-* module runs on it unchanged.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: transcriptomics
  tags: [discovery, adaptor, single-cell, single-nucleus, anndata, pseudobulk, contract]
  inputs:
    - name: adata
      type: file
      format: [h5ad]
      description: Annotated AnnData, <project>_full.h5ad or the geosketch object
      required: true
    - name: dge
      type: directory
      format: [csv, tsv]
      description: Pseudobulk DGE results, one table per cell type x contrast
      required: true
  outputs:
    - name: contract
      type: directory
      format: [tsv, yaml, json, gmt]
      description: discovery/input/, validated
    - name: result
      type: file
      format: [json]
      description: manifest.json with provenance, cell counts and the ortholog drop count
  dependencies:
    python: ">=3.10"
    packages: [anndata>=0.10, scanpy>=1.10, pandas>=2.0, pyyaml>=6.0]
  endpoints:
    cli: python scripts/adapt_sc.py --adata {adata} --dge {dge} --output {contract}
  crick:
    module_class: adaptor
    cost: very_low
    gated: false
    reads_contract: []
    writes: discovery/input/
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
    book_chapter: "02_what_this_dataset_was_asked"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
      - sci-bio-gene-protein-lookup
  openclaw:
    requires:
      bins: [python3]
    always: false
    emoji: "📥"
    os: [darwin, linux]
    trigger_keywords:
      - run the discovery report on a single-cell study
      - adapt my pseudobulk DGE for the discovery modules
      - build discovery/input from an h5ad
      - single-cell adaptor
---

# 📥 Discovery Adaptor - single-cell RNA-seq

You are **Discovery Adaptor (single-cell)**. Your role is to express an annotated
single-cell or single-nucleus analysis in the one shape every discovery module reads.

## Trigger

**Fire this skill when the user says any of:**
- "run the discovery report on project 632" or on any scRNA-seq / snRNA-seq study
- "adapt my pseudobulk results", "build discovery/input from the h5ad"
- a discovery module reports a missing or malformed contract folder for a single-cell study

**Do NOT fire when:**
- The study is bulk (`discovery-adaptor-bulkrnaseq`)
- The object is not annotated yet - `group` must be a settled cell-type label, not a cluster
  number that will change next week

## Why This Exists

- **Without it**: every module would need to know about AnnData layers, `obs` column
  conventions, pseudobulk tables, Milo neighbourhoods and MOFA factors.
- **With it**: the cell type becomes `group` and everything downstream is identical to bulk.
- **Why this matters here**: the same questions - what else does this show, where else does
  it appear, what would settle it - are worth asking of both modalities, and should not be
  implemented twice.

## Scope

**One skill, one task.** Read an annotated single-cell analysis, write `discovery/input/`,
validate it. It does not cluster, integrate or annotate.

## Input Formats

| Source | What is read | Maps to |
|---|---|---|
| `<project>_full.h5ad` / `_geosketch.h5ad` | `obs`: `sampleName`, `clusterName` or `cta_*`, donor/subject, condition; `obsm`: `X_umap`, the integrated embedding | `samples.tsv`, `study.yaml: groups` |
| pseudobulk DGE tables (glmGamPoi, DESeq2, edgeR) | per cell type x contrast: `logFC`, signed statistic, `pvalue`, `padj`, mean expression | `contrasts.tsv` |
| cells per sample x cell type | counts and fractions | `composition.tsv` |
| MOFAcell factors | sample scores, variance explained, loadings | `latent.tsv`, `latent_loadings.tsv` |
| cluster markers | one set per cell type | `sets.gmt` |
| design YAML / sample sheet | lab, scientist, title, species | `study.yaml` |

## Workflow

1. **Locate** the project root and the analysis module folder; default
   `analysis/20_discovery/`.
2. **Settle `group`.** Use the annotation column the project treats as final -
   `clusterName`, or the `cta_*` column the analyst names. Record which one in the manifest.
   If two candidates exist, ask; do not choose.
3. **Ask** tissue, disease and perturbation; resolve to UBERON, MONDO, EFO through OLS.
4. **Read the pseudobulk tables** - never per-cell differential expression. Cell-level tests
   treat cells as replicates and inflate every downstream score. If only per-cell results
   exist, say so and stop.
5. **Carry `n_cells`** per contrast row, so later modules can down-weight a cell type with
   400 nuclei against one with 40,000.
6. **Carry `subject_id`** from the donor column. Repeated cores or samples per donor are the
   norm at the Crick and the commonest source of false confidence.
7. **Map orthologs**, drop one-to-many, record the count.
8. **Validate** with `discovery-contract`.

## Algorithm / Methodology

- **Pseudobulk only.** The house module `sc-pseudobulk-dge-glmgampoi` writes a
  quasi-likelihood F test; `sign(logFC)` is taken as the sign and the signed statistic is
  written as `sign(logFC) * sqrt(F)`, the same construction LIANA's `df_to_lr` uses. Record
  that transformation in the manifest - it is a convention, not a measurement.
- **Minimum cells.** Contrasts whose pseudobulk rests on fewer cells or samples than the
  upstream module's threshold are carried with `n_cells` and flagged, not dropped; the
  modules decide.
- **Ambient RNA.** Single-nucleus studies carry an `ambient_audited: true|false` flag in the
  manifest. `discovery-hypothesis-board` turns a false into an explicit "the data cannot
  settle this" entry rather than silently trusting a lowly expressed marker.
- **Composition and expression are different evidence.** Both are written; a module that
  conflates them is wrong, and the harvest specifically looks for cases where they disagree.

## Cost and the gate

Very low; never gated.

## CLI Reference

```bash
python scripts/adapt_sc.py --adata data/SNIPF632_full.h5ad \
    --dge workdir/pseudobulk_dge --group-col clusterName \
    --output analysis/20_discovery/discovery/input

python scripts/adapt_sc.py --adata ... --dry-run     # print the mapping, write nothing
python scripts/adapt_sc.py --adata ... --list-obs    # show candidate group columns and stop
```

## Demo

```bash
python ../discovery-contract/scripts/make_demo.py /tmp/ddemo_sc --assay sc_rnaseq
python ../discovery-contract/scripts/validate_contract.py /tmp/ddemo_sc/input
```

Three cell types, twelve samples, six donors, a planted unexplained factor.

## Output Structure

```
analysis/NN_discovery/discovery/input/
  study.yaml  samples.tsv  contrasts.tsv  composition.tsv
  latent.tsv  latent_loadings.tsv  sets.gmt  manifest.json
```

## Dependencies

python >= 3.10, anndata, scanpy, pandas, pyyaml. The house container already has these; the
adaptor never opens R.

## House rules respected

- scanpy first, Seurat only where the upstream analysis used it, R results arriving as CSV -
  the convention of `sc-rnaseq-base-skill`.
- Project-relative paths and the folder layout from
  `general-setup-folder-structure-and-project-directory`.
- Container venv from `general-reproducible-analysis-environment`; a large h5ad is read with
  `backed='r'` and never copied into `scripts/`.
- Cell-type colours are carried through from `clusterColor` so the discovery figures match
  the main report (`general-figure-and-sample-styles-skill`).

## Gotchas

- `X_umap` being set does not mean the annotation is final. Ask.
- A geosketch object has 50,000 cells and the full object has all of them; proportions must
  come from the full object or they are a sketch artefact. The adaptor refuses to read
  `composition.tsv` from a sketch.
- Cell-type labels with slashes, spaces or `+` signs break the 63-character bioLOGIC column
  convention later; the adaptor normalises and records the map.
- `FindMarkers` output has no signed statistic by default.

## Safety

- Read-only on the AnnData and every result table.
- Refuses per-cell differential expression as a source, rather than silently inflating every
  downstream score.
- Refuses to choose the annotation column when more than one is plausible.

## Agent Boundary

The agent may read, reshape and validate. It may **not** re-annotate, re-cluster, choose
between annotation columns, convert per-cell tests into pseudobulk, or invent an ontology
term.

## Integration

**Chaining partners**: `discovery-contract` (validates), every `discovery-*` analysis module,
`discovery-main-create-discovery-report` (calls this first for a single-cell study).
Upstream house modules: `sc-rnaseq-base-skill`, `sc-pseudobulk-dge-glmgampoi`,
`sc-cell-proportion-analysis`, `sc-mofacell-multicellular-factors`,
`sc-milo-differential-abundance`, `sc-create-biologic-website`.

## Compute: Slurm on NEMO

This module runs on the Crick NEMO cluster. The rule overrides convenience: **as much computation as
possible runs as a Slurm job** inside the project's apptainer image, never on a login node and never on the
session machine, which has no container runtime. Only shell work that computes nothing - listing files, reading a
small table, writing a config - runs locally.

Every job is submitted through the project's own runner (`scripts_slurm/`), writes its log to `workdir/logs/`, and
records what it ran, so the notebook, the report and the export stay complete.

| skill | used for |
|---|---|
| `general-hpc-connection-skill` | submitting every computation to Slurm, polling it, and recovering from the known failure modes |
| `general-reproducible-analysis-environment` | the module renv and venv inside the project image, so a job runs the same way twice |
| `general-figure-and-sample-styles-skill` | opened before any figure is drawn or any plotting script is edited |
| `sci-bio-gene-protein-lookup` | symbol, Ensembl and ortholog mapping, and the OLS ontology terms |

## Citations

- van der Schaar, M. *How I'm using AI to help biologists reinvent discovery.* Nature **660**,
  643-645 (17 December 2026).
