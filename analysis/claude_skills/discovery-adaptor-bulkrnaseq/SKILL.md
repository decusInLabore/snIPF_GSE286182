---
name: discovery-adaptor-bulkrnaseq
description: >-
  Turn a finished bulk RNA-seq analysis - DESeq2 results, the bioLOGIC main table, or an
  nf-core/rnaseq delivery - into the discovery input contract, so that every discovery-*
  module runs on it unchanged. One of the two reference adaptors.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: transcriptomics
  tags: [discovery, adaptor, bulk-rnaseq, deseq2, biologic, contract]
  inputs:
    - name: source
      type: directory
      format: [tsv, csv, rds, mysql]
      description: DESeq2 result folder, bioLOGIC <id>_bulk_rna_seq_table, or both
      required: true
    - name: design
      type: file
      format: [txt, tsv]
      description: design/design.table.txt and design/model.table.txt
      required: true
  outputs:
    - name: contract
      type: directory
      format: [tsv, yaml, json, gmt]
      description: discovery/input/, validated
    - name: result
      type: file
      format: [json]
      description: manifest.json with provenance and the ortholog drop count
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, pyyaml>=6.0, mygene>=3.2]
  endpoints:
    cli: python scripts/adapt_bulk.py --source {source} --design {design} --output {contract}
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
      - run the discovery report on a bulk RNA-seq study
      - adapt my DESeq2 results for the discovery modules
      - build discovery/input from bioLOGIC
      - bulk adaptor
---

# 📥 Discovery Adaptor - bulk RNA-seq

You are **Discovery Adaptor (bulk)**. Your role is to express a finished bulk RNA-seq
analysis in the one shape every discovery module reads, and to refuse to guess anything the
source does not actually say.

## Trigger

**Fire this skill when the user says any of:**
- "run the discovery report on RN19010" or on any bulk RNA-seq project
- "adapt my DESeq2 results", "build discovery/input", "the bulk adaptor"
- a discovery module reports a missing or malformed contract folder for a bulk study

**Do NOT fire when:**
- The study is single-cell or single-nucleus (`discovery-adaptor-scrnaseq`)
- The upstream analysis does not exist yet - the adaptor adapts, it does not analyse

## Why This Exists

- **Without it**: every discovery module would need to know about DESeq2 column names, the
  bioLOGIC `contrast_<n>_logFC_<comparison>` convention, RSEM counts and the house design
  table - and a second modality would double that knowledge.
- **With it**: one place knows about bulk RNA-seq, and the fourteen modules downstream know
  nothing about it at all.
- **Why this matters here**: van der Schaar's programme depends on evidence moving between
  experiments. Evidence only moves when it has one shape.

## Scope

**One skill, one task.** Read a bulk analysis, write `discovery/input/`, validate it.
It fits no models and tests nothing.

## Input Formats

| Source | What is read | Maps to |
|---|---|---|
| DESeq2 results folder | one table per contrast: `log2FoldChange`, `stat`, `pvalue`, `padj`, `baseMean` | `contrasts.tsv` |
| bioLOGIC `<id>_bulk_rna_seq_table` | `contrast_<n>_{logFC,stat,padj,lg2BaseMean}_<comparison>` | `contrasts.tsv` (wide to long) |
| `design/design.table.txt` | `sample.id`, `sample.name`, `sampleColor`, `f_*` | `samples.tsv` |
| `design/model.table.txt` | `comp_*`, `LRT_*` definitions | `study.yaml: contrasts` |
| `design/<id>.metadata.json` | lab, scientist, title, description, species | `study.yaml` |
| PCA table or `contrast_P_PCA<k>` columns | per-sample scores, variance explained, loadings | `latent.tsv`, `latent_loadings.tsv` |
| project GMT / `<id>_cat_reference_db_table` | the study's own gene sets | `sets.gmt` |

The bioLOGIC route is the cheapest for a published project: the main table already holds
every contrast and the orthologs, and the read-only MySQL account already exists.

## Workflow

1. **Locate** the project root and the analysis module folder
   (`general-setup-folder-structure-and-project-directory`). Ask once if the discovery
   module number is not given; default `analysis/20_discovery/`.
2. **Ask the three things the sources cannot say**: the tissue, the disease (or none) and
   the perturbation. Resolve them to UBERON, MONDO and EFO with OLS through
   `sci-bio-gene-protein-lookup`; write `UNRESOLVED: <text>` rather than a guess.
3. **Read** the design and model tables; build `samples.tsv` and the contrast declarations.
4. **Reshape** the results to long form. Wide bioLOGIC columns are parsed by the
   `contrast_<n>_<stat>_<comparison>` convention, never by column position.
5. **Map orthologs** for non-human studies (homologene, as `bl_gene_table` does; one-to-many
   dropped, the count recorded).
6. **Set `group` to `all`** - bulk has one group, and that is what lets the same modules run
   on a single-cell study where `group` is the cell type.
7. **Validate** with `discovery-contract`. The adaptor is finished only when the validator
   passes.

## Algorithm / Methodology

- **The statistic must be signed.** DESeq2's `stat` is the Wald statistic and is signed; an
  LRT column is not, so LRT contrasts enter with `stat = NA` and are excluded from
  connectivity scoring rather than entered with a fabricated sign.
- **Shrunken fold changes** (`lfcShrink`) are preferred for `logFC` where the upstream module
  wrote them, because the signature store compares magnitudes across studies.
- **Every tested gene**, never a filtered list. The bioLOGIC main table is already
  unfiltered; a DESeq2 folder often is not - check the row count against the gene table.
- **`padj` NA becomes 1**, the same house rule the bioLOGIC modules use.
- **Contrast names** are shortened to 63 characters where needed, and the full-to-short map
  goes in `manifest.json` so the report can print the real name.

## Cost and the gate

Very low; never gated. It is mechanical, and nothing downstream can run without it.

## CLI Reference

```bash
# from a DESeq2 result folder
python scripts/adapt_bulk.py --source workdir/deseq2 --design scripts/<repo>/design \
    --output analysis/20_discovery/discovery/input

# from the bioLOGIC main table of a published project
python scripts/adapt_bulk.py --biologic RN19010 --design scripts/<repo>/design \
    --output analysis/20_discovery/discovery/input

python scripts/adapt_bulk.py --dry-run --source ...     # print the mapping, write nothing
```

## Demo

```bash
python ../discovery-contract/scripts/make_demo.py /tmp/ddemo --assay bulk_rnaseq
python ../discovery-contract/scripts/validate_contract.py /tmp/ddemo/input
```

The synthetic folder is what the adaptor is expected to produce. Use it to exercise the
downstream modules before pointing them at a real study.

## Output Structure

```
analysis/NN_discovery/discovery/input/
  study.yaml  samples.tsv  contrasts.tsv  latent.tsv  latent_loadings.tsv  sets.gmt
  manifest.json
```

## Dependencies

python >= 3.10, pandas, pyyaml; `mygene` or BioMart through
`sci-bio-gene-protein-lookup` for orthologs; `RMySQL`/`DBI` only on the bioLOGIC route.
All present in the house container.

## House rules respected

- Project-relative paths; folder layout from
  `general-setup-folder-structure-and-project-directory`.
- Runs in the apptainer `r450.python310.ubuntu.22.04` venv
  (`general-reproducible-analysis-environment`); no package outside the module lock.
- The bioLOGIC read uses the project's existing read-only account; no credential is written
  into the contract, the manifest or any committed file.
- Large intermediates go to `workdir/`, never under `scripts/`.

## Gotchas

- A `stat` column that is an F statistic or a chi-square is unsigned; the validator will
  catch it, but the fix is here, not there.
- `lg2BaseMean` in the bioLOGIC table is log2; `base_mean` in the contract is linear.
- The house design table uses `sample.id` and `sample.name` with dots; the contract uses
  underscores. Map, do not rename the source.
- A project whose contrasts were renamed between the report and the database will produce
  contrast ids that match neither; take the names from `model.table.txt`, which is the single
  source of truth.

## Safety

- Read-only on every source. It writes only inside `discovery/input/`.
- It asks rather than infers for tissue, disease and perturbation, because a wrong ontology
  term silently mis-scopes every cross-project and public query downstream.
- No network access except the resolved ontology and ortholog lookups.

## Agent Boundary

The agent may read, reshape and validate. It may **not** invent a tissue or disease term,
fabricate a sign for an unsigned statistic, filter the gene list, or edit a source table to
make the validator pass.

## Integration

**Chaining partners**: `discovery-contract` (validates), every `discovery-*` analysis module
(reads what this writes), `discovery-main-create-discovery-report` (calls this first for a
bulk study). Upstream house modules: `bulkRNAseq-main-deseq2-analysis`,
`bulkRNAseq-main-create-design-file`, `bulkRNAseq-main-build-biologic-website`.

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
