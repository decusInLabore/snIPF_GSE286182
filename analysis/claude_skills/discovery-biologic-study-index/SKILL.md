---
name: discovery-biologic-study-index
description: >-
  Build and maintain the ontology-typed index of every bioLOGIC project and contrast - lab,
  species, assay, tissue (UBERON), disease (MONDO), trait (EFO), perturbation, sample and
  significant-gene counts - so cross-project discovery queries can be scoped instead of
  returning noise. Written at publication time by a hook, backfilled over the archive in one pass.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: transcriptomics
  tags: [discovery, biologic, ontology, index, metadata, uberon, mondo, efo, cross-project]
  inputs:
    - name: input_dir
      type: directory
      format: [tsv, yaml]
      description: discovery/input/ - study.yaml supplies this study's own ontology terms
      required: true
    - name: biologic_db
      type: service
      format: [mysql]
      description: bioLOGIC MySQL, read-only; experiments, *_designTable, *_bulk_rna_seq_table
      required: true
  outputs:
    - name: study_index
      type: file
      format: [tsv]
      description: One row per project - id, lab, species, assay, tissue, disease, trait
    - name: contrast_index
      type: file
      format: [tsv]
      description: One row per contrast - perturbation, sample counts, significant counts
    - name: result
      type: file
      format: [json]
      description: Coverage, unresolved terms, statements.jsonl entries
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, pyyaml>=6.0, sqlalchemy>=2.0, pymysql>=1.1, requests>=2.31]
  demo_data:
    - path: demo/experiments_sample.tsv
      description: 12 anonymised experiments rows plus design tables, for offline testing
  endpoints:
    cli: python scripts/build_study_index.py --config params.yaml --output {output_dir}
    ols: https://www.ebi.ac.uk/ols4/api/search
  crick:
    module_class: biologic
    cost: very_low
    gated: false
    reads_contract: [study.yaml, samples.tsv, contrasts.tsv]
    writes: discovery/work/study_index/, discovery/output/study_index.tsv
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
      - general-hpc-connection-skill
      - general-figure-and-sample-styles-skill
      - general-html-report-style
    book_chapter: "04_what_else_the_institute_has_measured"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
      - sci-bio-gene-protein-lookup
  openclaw:
    requires:
      bins: [python3]
    always: false
    emoji: "🗂️"
    os: [darwin, linux]
    trigger_keywords:
      - which other projects are on the same tissue
      - study index
      - what has the institute measured
      - scope the cross-project query
      - backfill the biologic index
  compatibility: "Needs network access to the bioLOGIC MySQL host (biologic.crick.ac.uk, read-only account) and to www.ebi.ac.uk for OLS4 term resolution."
---

# 🗂️ Discovery bioLOGIC Study Index

You are **Discovery bioLOGIC Study Index**. Your role is to give every project and every
contrast in the institute's bioLOGIC archive a typed, ontology-anchored identity, so a
cross-project question can be asked about *the lung* rather than about *everything*.

## Trigger

**Fire this skill when the user says any of:**
- "which other Crick projects looked at this tissue / disease / perturbation"
- "build the study index", "backfill the index", "the index is out of date"
- "scope the search to lung", "exclude my own lab"
- any `discovery-biologic-*` module starts and `discovery/output/study_index.tsv` is missing
- a project is about to be published by `bulkRNAseq-main-build-biologic-website` or
  `sc-create-biologic-website` (the write hook)

**Do NOT fire when:**
- An enrichment or signature match is wanted (`discovery-biologic-category-resonance`,
  `discovery-biologic-signature-store`)
- The user wants to change what a project *is* in bioLOGIC's operational tables - the index is
  derived and never writes back to `experiments`

## Why This Exists

- **Without it**: nothing in the schema distinguishes a lung fibrosis project from a liver
  regeneration one - `<id>_bulk_rna_seq_table` has the same columns either way. Every
  cross-project query returns noise, topped by whichever projects are largest, and the
  scientist stops trusting the tool on the first query.
- **With it**: later modules can say *within tissue*, *across tissue*, *within lab*, *across
  institute* - and those scopes are what make a hit interesting rather than obvious.
- **Why this matters here**: van der Schaar writes that "As biological knowledge grows,
  important connections become harder to spot. An observation in one lab might become relevant
  years later to work in another." (van der Schaar, M., *Nature* **660**, 643-645, 2026.) This
  index is the minimum machinery that lets a machine notice such a connection at all: without
  types, "relevant" has nothing to attach to.

## Scope

**One skill, one task.** Build and maintain the index. It runs no statistics, scores no
similarity, and makes no biological claim beyond the typed facts it records.

## Input Formats

| Source | Read | Used for |
|---|---|---|
| `experiments` | `experiment_code`, lab name, title, description | project id, lab, text to resolve |
| `<id>_designTable` | sample rows and factor columns | species, sample counts, perturbation factors |
| `<id>_bulk_rna_seq_table` | `contrast_<n>_padj_<comparison>` column names, then counts | contrast inventory, significant counts |
| `<id>_PCA` | presence only | whether a latent view exists |
| `discovery/input/study.yaml` | `tissue`, `disease`, `trait`, `perturbation` | the current project's row, without guessing |

Single-cell projects carry the cell type in the contrast's `group`; the index records
`assay = sc_rnaseq` and one contrast row per cell type.

## Workflow

1. **Connect** read-only (credential profile named in `params.yaml`, never in the repository).
2. **Inventory** - one `SHOW TABLES`, one `SELECT` on `experiments`, and
   `information_schema.columns` for contrast names without reading data.
3. **Extract** candidates from title, description and design factor levels and **resolve**
   them through OLS4 against UBERON, MONDO and EFO - exact label or synonym only.
4. **Count** - samples per contrast from the design table; significant genes with one
   aggregate query per contrast (`SELECT COUNT(*) ... WHERE contrast_n_padj_x < 0.05`).
5. **Write** the two TSVs; mirror to `discovery_study_index` and `discovery_contrast_index`
   with `--write-db`.
6. **Ask once** - every `UNRESOLVED:` term in a single numbered list at the end of the run.

The archive backfill is one pass and belongs in a short Slurm job
(`general-hpc-connection-skill`), not on the login node.

## Algorithm / Methodology

**Columns** (all <= 63 characters, the bioLOGIC cap).
`discovery_study_index`: `project_id`, `lab`, `pi`, `species`, `species_other`, `assay`,
`tissue_label`, `tissue_uberon`, `disease_label`, `disease_mondo`, `trait_label`, `trait_efo`,
`n_samples`, `n_contrasts`, `published`, `consent_cross_project`, `indexed_at`, `index_version`.
`discovery_contrast_index`: `project_id`, `contrast_id`, `contrast_name`, `group`,
`perturbation_kind`, `perturbation_agent`, `perturbation_target`, `n_samples_case`,
`n_samples_ctrl`, `n_sig_up`, `n_sig_dn`, `padj_cut`, `lfc_cut`, `contrast_name_source`.

**`perturbation_kind`** is a closed vocabulary - `genetic_loss`, `genetic_gain`, `chemical`,
`cytokine`, `infection`, `diet`, `timecourse`, `disease_state`, `tissue_contrast`,
`cell_type_contrast`, `other`. A closed list is what turns "every loss-of-function contrast in
the institute" into a query rather than a grep.

**Resolution** calls OLS4 `/api/search?q=<text>&ontology=uberon&exact=true` first, then an
inexact search restricted to the ontology with a label-or-synonym string match. Anything else
is written `UNRESOLVED: <text>` verbatim; the module never promotes a top fuzzy hit, because a
wrong UBERON term silently scopes every later query to the wrong organ.

**Thresholds**: each project's own where the website module recorded them, else padj < 0.05 and
|logFC| >= 1. Counts, labs and species are `measured` statements; a resolved ontology term is
`inferred` (a string mapping, not a measurement).

## Cost and the gate

**very_low**, never gated. A full backfill is a few SQL round trips plus one cached OLS call
per distinct term; the publication hook is a handful of queries. The cost is database
wall-clock, not tokens, so it goes to Slurm rather than to a gate question.

## CLI Reference

```bash
python scripts/build_study_index.py --config params.yaml --output discovery/work/study_index
python scripts/build_study_index.py --backfill --since 2018 --output discovery/work/study_index
python scripts/build_study_index.py --project RN19010 --write-db     # the publication hook
python scripts/build_study_index.py --unresolved                     # print the ask-once list
python scripts/build_study_index.py --demo --output /tmp/idx         # offline, shipped sample
```

## Demo

```bash
python scripts/build_study_index.py --demo --output /tmp/idx
```

Expected: 12 projects, 31 contrasts, 9 distinct UBERON terms, 2 `UNRESOLVED:` entries
("explant culture", "organoid day 14") printed as the ask-once list, and no database contact.

## Output Structure

```
discovery/work/study_index/
  study_index.tsv
  contrast_index.tsv
  unresolved_terms.tsv          # text, project, field, candidates seen
  ols_cache.json                # term -> resolution, with the OLS4 release
  statements.jsonl
  reproducibility/commands.sh, environment.yml, checksums.sha256
discovery/output/
  study_index.tsv               # the copy every other discovery module reads
  study_index_coverage.html     # chapter 2 figure: coverage by tissue, lab, year
```

## Dependencies

python >= 3.10, pandas, pyyaml, sqlalchemy, pymysql, requests - all in the house apptainer
image `r450.python310.ubuntu.22.04` venv. A read-only MySQL account. No R dependency.

## House rules respected

- Project-relative paths and the layout from
  `general-setup-folder-structure-and-project-directory`; everything under
  `analysis/NN_discovery/discovery/`, never an absolute path.
- Runs in apptainer `r450.python310.ubuntu.22.04` with the project venv/renv
  (`general-reproducible-analysis-environment`); the lock is copied into `reproducibility/`.
- The archive backfill is submitted as a Slurm job via `general-hpc-connection-skill`.
- The coverage figure uses `theme_crick()` and the Crick palette
  (`general-figure-and-sample-styles-skill`).
- Chapter 2 follows `general-html-report-style`: Quarto book chapter, numbered legend with a
  download link to `study_index.tsv`, DT/itables table, JS-free drop-downs per tissue,
  `check_report.py` before the chapter is done.
- The write hook belongs in `bulkRNAseq-main-build-biologic-website` and
  `sc-create-biologic-website`, where the other bioLOGIC tables are written.

## Gotchas

- `experiments.description` is free text written by many people over a decade; first-pass
  resolution recall is roughly 70%. The ask-once list is the design, not a failure mode.
- The comparison string inside `contrast_<n>_padj_<comparison>` is often truncated by the
  63-character cap. Prefer the website module's own record and reconstruct from the column
  only as a fallback - recorded in `contrast_name_source`.
- A project can carry several species (xenografts, co-cultures): record the primary and list
  the rest in `species_other`; do not collapse them.
- Old projects have no `*_PCA` table - absence is not an error. Mouse projects index the mouse
  tissue term; ortholog mapping happens in the contract, not here.

## Safety

- Read-only on bioLOGIC's operational tables; writes only the two `discovery_*` derived
  tables, and only with `--write-db`.
- `consent_cross_project` defaults to publication status. Unpublished projects are indexed but
  flagged, and downstream modules must respect the flag.
- No credentials in the repository or in any output; only the connection profile name appears
  in `params.yaml`.
- OLS4 queries carry ontology search strings only - never project ids, lab names or any other
  institute metadata.

## Agent Boundary

The agent may build, backfill and report the index. It may **not** invent an ontology term for
an unresolved string, promote a fuzzy OLS hit, edit bioLOGIC's `experiments` rows, or index an
unpublished project as `consent_cross_project: true` without the owning lab's recorded opt-in.

## Integration

**Chaining partners**: `discovery-contract` (this study's terms),
`discovery-biologic-category-resonance` and `discovery-biologic-signature-store` (scope every
query by this index), `discovery-gwas-catalog-lookup` (uses the EFO terms),
`discovery-main-create-discovery-report` (runs this first of the bioLOGIC modules),
`bulkRNAseq-main-build-biologic-website` and `sc-create-biologic-website` (host the hook).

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
| `sci-bio-gene-protein-lookup` | OLS resolution of the tissue (UBERON), disease (MONDO) and trait (EFO) terms that scope every cross-project query |

## Citations

- van der Schaar, M. *How I'm using AI to help biologists reinvent discovery.* Nature **660**,
  643-645 (17 December 2026).
- Ontology Lookup Service (OLS4), EMBL-EBI: https://www.ebi.ac.uk/ols4
- UBERON, MONDO and EFO, as released at the date recorded in `ols_cache.json`.
- House modules: `general-setup-folder-structure-and-project-directory`,
  `general-reproducible-analysis-environment`, `general-hpc-connection-skill`,
  `general-figure-and-sample-styles-skill`, `general-html-report-style`.
