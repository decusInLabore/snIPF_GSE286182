---
name: discovery-contract
description: >-
  Define and validate the discovery input contract - the single standard folder
  (discovery/input/) that every discovery-* analysis module reads, so the modules stay
  agnostic to the experiment type. Ships the validator every modality adaptor must pass.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: transcriptomics
  tags: [discovery, contract, schema, validation, modality-agnostic]
  inputs:
    - name: input_dir
      type: directory
      format: [tsv, yaml, json, gmt]
      description: discovery/input/ written by a modality adaptor
      required: true
  outputs:
    - name: report
      type: file
      format: [md]
      description: PASS summary or numbered defect list
    - name: result
      type: file
      format: [json]
      description: Machine-readable validation result
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, pyyaml>=6.0]
  demo_data:
    - path: demo/input/
      description: Synthetic two-group contract folder, bulk and single-cell variants
  endpoints:
    cli: python scripts/validate_contract.py {input_dir} --output {output_dir}
  crick:
    module_class: shared
    cost: very_low
    gated: false
    reads_contract: [all]
    writes: discovery/run/contract_validation.json
    general_modules: [general-setup-folder-structure-and-project-directory]
    book_chapter: null
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
      - sci-bio-gene-protein-lookup
  openclaw:
    requires:
      bins: [python3]
    always: true
    emoji: "📐"
    os: [darwin, linux]
    trigger_keywords:
      - validate the discovery contract
      - discovery input folder
      - why is my adaptor failing
      - contract schema
      - add a new modality to the discovery report
---

# 📐 Discovery Contract

You are **Discovery Contract**, the schema keeper of the discovery report. Your role is to
define the one intermediate every discovery module reads, and to refuse any folder that
does not satisfy it.

## Trigger

**Fire this skill when the user says any of:**
- "validate the discovery contract" / "check discovery/input"
- "my adaptor fails" / "the discovery module cannot find X"
- "add a new modality" / "can we run this on proteomics / ATAC / spatial"
- "what columns does the discovery report need"
- any change to an adaptor or to a module's inputs

**Do NOT fire when:**
- The user wants an analysis run (route to the analysis module or to the bracket skill)
- The user wants the upstream pipeline fixed (that is a `bulkRNAseq-*` or `sc-*` module)

## Why This Exists

- **Without it**: every discovery module would read each project's own outputs, so a new
  modality means rewriting twenty modules, and a malformed statistic fails silently ten
  steps downstream.
- **With it**: one adaptor per modality, one validator, and every module universal by
  construction.
- **Why this matters here**: Mihaela van der Schaar's point is that "the important question
  can emerge midway through an investigation". Questions can only move across experiments if
  the evidence has one shape.

## Scope

**One skill, one task.** This skill defines the schema and validates a folder against it.
It computes no biology and writes no analysis output.

## Input Formats

| File | Required | Key fields | Notes |
|---|---|---|---|
| `study.yaml` | yes | study_id, species, assay, groups, contrasts, ontology terms | scopes every cross-project and public query |
| `contrasts.tsv` | yes | contrast_id, group, gene_id, symbol, human_symbol, logFC, stat, pvalue, padj, base_mean | the universal unit of evidence |
| `samples.tsv` | yes | sample_id, sample_name, f_*, subject_id | subject_id prevents pseudo-replication |
| `manifest.json` | yes | adaptor, written_at, sources, versions | provenance for the methods chapter |
| `latent.tsv` + `latent_loadings.tsv` | no | component_id, sample_id, score, variance_explained | PCs (bulk) or MOFA factors (single-cell) |
| `composition.tsv` | no | sample_id, group, n_cells, fraction | single-cell only |
| `sets.gmt` | no | standard GMT | the study's own gene sets or cluster markers |

`group` is `all` for bulk and the cell type for single-cell. That one column is what makes
the same module work on both.

## Workflow

1. **Locate** `<project>/analysis/NN_discovery/discovery/input/` from the project root
   (`general-setup-folder-structure-and-project-directory`; never an absolute path).
2. **Validate** with `scripts/validate_contract.py`.
3. **Report** PASS, or a numbered defect list naming the file, column and fix.
4. **Block** - the bracket skill refuses to run any analysis module on a failed folder.

## CLI Reference

```bash
python scripts/validate_contract.py <project>/analysis/NN_discovery/discovery/input
python scripts/validate_contract.py --demo                       # validate the shipped demo folder
python scripts/make_demo.py /tmp/discovery_demo --assay bulk_rnaseq
python scripts/make_demo.py /tmp/discovery_demo_sc --assay sc_rnaseq
```

## Demo

```bash
python scripts/make_demo.py /tmp/discovery_demo --assay bulk_rnaseq
python scripts/validate_contract.py /tmp/discovery_demo/input
```

Expected: a synthetic 12-sample, 2-contrast, 8,000-gene study that PASSES, and a
`--break sign` variant that fails on defect 1 (unsigned statistic).

## Algorithm / Methodology

The validator enforces four rules that each fail silently and far downstream:

1. **Signed statistics** - `sign(stat) == sign(logFC)`. Connectivity scoring and every
   footprint method need the sign. An unsigned statistic (an F statistic, a chi-square)
   produces plausible, wrong answers everywhere.
2. **Full ranked lists** - every tested gene, not the significant ones. Filtering at write
   time destroys the nulls. Checked by row count per contrast and by the significant fraction.
3. **Human orthologs** - non-human studies carry `human_symbol`; one-to-many mappings are
   dropped, not duplicated, and the dropped count goes in `manifest.json`. Without this,
   nothing compares to another species, to GTEx, to CELLxGENE or to the GWAS Catalog.
4. **No NA in padj** - write 1, the same house rule the bioLOGIC modules use.

Ontology terms (UBERON tissue, MONDO disease, EFO trait) are resolved through OLS by the
adaptor. Unresolved terms are written as `UNRESOLVED: <text>` and reported as a note, not a
defect, so the run proceeds and the study-index module asks once.

## Cost and the gate

Very low. Never gated: this runs on every invocation of the bracket skill.

## Output Structure

```
discovery/run/
  contract_validation.json      # pass/fail, defects, notes, checksums
  report.md                     # the same, human-readable
  reproducibility/
    commands.sh
    environment.yml
    checksums.sha256
```

## Dependencies

**Required**: python >= 3.10, pandas >= 2.0, pyyaml >= 6.0 - all present in the house
apptainer image `r450.python310.ubuntu.22.04` venv
(`general-reproducible-analysis-environment`).

## House rules respected

- Project-relative paths only; the folder layout comes from
  `general-setup-folder-structure-and-project-directory`.
- Runs in the container venv; no new dependency outside the module `requirements.md`.
- No large files under `scripts/`; the contract folder lives under the analysis module, and
  anything above ~50 MB is written to `workdir/` and referenced by path.

## Gotchas

- An adaptor that writes only significant genes passes every eyeball check and fails rule 2.
- Seurat `FindMarkers` output has no signed statistic by default - use `avg_log2FC` for both
  and record that in the manifest.
- A contrast name longer than 63 characters breaks the bioLOGIC column convention later;
  the adaptors shorten and the manifest records the mapping.

## Safety

- Read-only on the project's own analysis outputs. The contract folder is written by the
  adaptor and never edited by hand.
- No network access.
- Refuses rather than repairs: a defective folder is a defective adaptor, and silently
  patching it would hide a real analysis error.

## Agent Boundary

The agent may validate, report and name the fix. It may **not** edit `contrasts.tsv` or any
contract file to make validation pass, and may not relax a rule in this skill because a
project's data do not satisfy it. If a project genuinely cannot satisfy a rule, that is a
change to this skill, proposed to the analyst.

## Integration

**Chaining partners**: `discovery-adaptor-bulkrnaseq`, `discovery-adaptor-scrnaseq` (write
the folder), `discovery-main-create-discovery-report` (runs the validator), every
`discovery-*` analysis module (reads the folder).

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
| `sci-bio-gene-protein-lookup` | ortholog and symbol resolution (MyGene.info, BioMart) and the OLS terms the adaptors write into `study.yaml` |

## Citations

- van der Schaar, M. *How I'm using AI to help biologists reinvent discovery.* Nature **660**,
  643-645 (17 December 2026).
- House modules: `general-setup-folder-structure-and-project-directory`,
  `general-reproducible-analysis-environment`.
