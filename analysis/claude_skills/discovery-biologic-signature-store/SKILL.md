---
name: discovery-biologic-signature-store
description: >-
  Build and query the institute-wide signature store - one row per contrast across all bioLOGIC
  projects, holding the shrunken logFC vector over a fixed human-ortholog gene universe plus the
  top up and down genes - and score a new contrast against it with bidirectional CMap-style
  connectivity, empirical nulls, generic-axis removal and study-index scoping.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: transcriptomics
  tags: [discovery, biologic, connectivity, cmap, signature, cross-project, null-model]
  inputs:
    - name: input_dir
      type: directory
      format: [tsv, yaml]
      description: discovery/input/ - contrasts.tsv is the query signature
      required: true
    - name: biologic_db
      type: service
      format: [mysql]
      description: bioLOGIC MySQL, read-only; <id>_bulk_rna_seq_table across projects
      required: true
    - name: study_index
      type: file
      format: [tsv]
      description: discovery/output/study_index.tsv, for scoping and for the null strata
      required: true
  outputs:
    - name: connectivity
      type: file
      format: [tsv]
      description: One row per reference contrast - tau, residual tau, empirical p, scope
    - name: generic_axes
      type: file
      format: [tsv]
      description: The institute's recurring signature axes (PCs) and this query's loading on them
    - name: result
      type: file
      format: [json]
      description: Store version, universe size, nulls used, statements.jsonl entries
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, numpy>=1.24, scipy>=1.11, scikit-learn>=1.3, pyarrow>=14, sqlalchemy>=2.0, pymysql>=1.1, pyyaml>=6.0]
  demo_data:
    - path: demo/signature_store_sample.parquet
      description: 40 synthetic contrasts over 3000 genes, with a planted anti-correlated pair
  endpoints:
    cli: python scripts/query_signature_store.py --input {input_dir} --output {output_dir}
    build: python scripts/build_signature_store.py --backfill --output {output_dir}
  crick:
    module_class: biologic
    cost: low
    gated: false
    reads_contract: [contrasts.tsv, study.yaml]
    writes: discovery/work/signature_store/, discovery/output/connectivity.tsv
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
      - general-hpc-connection-skill
      - general-figure-and-sample-styles-skill
      - general-html-report-style
    book_chapter: "06_contrasts_elsewhere_that_move_like_yours"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
  openclaw:
    requires:
      bins: [python3]
    always: false
    emoji: "🧲"
    os: [darwin, linux]
    trigger_keywords:
      - which other contrast looks like mine
      - connectivity score
      - signature store
      - has anything at the crick reversed this signature
      - build the signature store
  compatibility: "Needs network access to the bioLOGIC MySQL host (biologic.crick.ac.uk, read-only account). No other external service."
---

# 🧲 Discovery bioLOGIC Signature Store

You are **Discovery bioLOGIC Signature Store**. Your role is to answer one question well:
somewhere in the institute's archive, has another contrast moved the transcriptome the way
yours does - or exactly the opposite way?

## Trigger

**Fire this skill when the user says any of:**
- "which other experiment looks like mine", "connectivity", "signature match"
- "has anything here reversed this signature"
- "build the signature store", "refresh the store"
- the bracket skill runs the bioLOGIC block and a study index exists

**Do NOT fire when:**
- Only set-level overlap is wanted (`discovery-biologic-category-resonance`, much cheaper)
- A public compound connectivity map is wanted - this store holds Crick contrasts only
- No study index exists - the nulls and the scoping both depend on it

## Why This Exists

- **Without it**: whole-transcriptome similarity across the institute is simply unavailable. A
  knockout in one lab and a disease state in another can produce the same shift for years
  without anyone noticing, because the two were never put on the same axis.
- **With it**: a ranked, null-calibrated list of the archive's contrasts that move like yours
  or against yours, with the generic axes stripped out and the scope stated.
- **Why this matters here**: van der Schaar writes that "An observation in one lab might become
  relevant years later to work in another", and that "AI could bring those records into
  subsequent investigations, allowing scientists to revisit ideas in light of evidence from
  other fields." (van der Schaar, M., *Nature* **660**, 643-645, 2026.) The store is that
  record, in the one form - a signed, comparable vector - in which a machine can actually
  re-read it.

## Scope

**One skill, one task.** Build the store and score a query against it. It proposes no
mechanism; a connectivity hit is a lead, not an explanation.

## Input Formats

| Source | Read |
|---|---|
| `<id>_bulk_rna_seq_table` | `contrast_<n>_logFC_<cmp>`, `contrast_<n>_stat_<cmp>`, `contrast_<n>_padj_<cmp>`, Ensembl id, symbol, homologene ortholog columns |
| `<id>_designTable` | sample counts per contrast arm |
| `study_index.tsv` | tissue, lab, species, assay, platform, `consent_cross_project` |
| `discovery/input/contrasts.tsv` | the query: `contrast_id`, `group`, `human_symbol`, `logFC`, `stat`, `padj` |

**Store schema** (`discovery_signature_store`, one row per contrast; names <= 63 characters):
`signature_id`, `project_id`, `contrast_id`, `contrast_name`, `group`, `assay`, `species`,
`platform`, `tissue_uberon`, `lab`, `n_samples_case`, `n_samples_ctrl`, `n_genes_in_universe`,
`vec_path` (parquet row key for the shrunken logFC vector), `top_up` and `top_dn` (the top
`n_top` symbols, default 250, comma-joined), `store_version`, `built_at`.
Single-cell contrasts enter with `group` holding the cell type, so one project contributes one
row per cell type and the same scoring code serves both assays.

## Workflow

1. **Build** (one sweep, Slurm): fix the gene universe, shrink each contrast's logFC, write the
   parquet matrix and the store rows.
2. **Fit the generic axes**: PCA over all stored signatures; keep the first `n_pc` components.
3. **Query**: score the current contrast against every stored signature, raw and residual.
4. **Calibrate**: two empirical nulls (below), then BH over all reference contrasts.
5. **Scope and report**: within tissue, across tissue, within lab, across institute.

A write hook in `bulkRNAseq-main-build-biologic-website` and `sc-create-biologic-website` adds
the new project's rows at publication time, so the store never needs a second full sweep.

## Algorithm / Methodology

**(a) Universe and shrinkage.** One fixed universe: human genes with a one-to-one homologene
ortholog present in at least 60% of stored contrasts (roughly 12-14k genes). Each contrast's
logFC is shrunk toward zero with an empirical-Bayes adaptive shrinkage on `logFC` and its
standard error derived from `logFC`/`stat`; without shrinkage, low-count genes in small
contrasts dominate every correlation.

**(b) Bidirectional connectivity.** Scoring is CMap-style, not correlation: the reference
contrast's shrunken vector is ranked, and the query's up and down sets (top `n_top` each) are
scored by weighted Kolmogorov-Smirnov enrichment in that ranking, giving `ES_up` and `ES_dn`.
`tau_raw = (ES_up - ES_dn) / 2`, normalised against the null. Both directions are kept and
reported: an **anti-correlated** contrast (a knockout that reverses your disease signature)
scores as strongly as a correlated one and is often the more interesting of the two. The score
is computed in both directions (query-in-reference, reference-in-query) and the smaller
absolute value reported, which suppresses hits driven by one very long gene list.

**(c) Empirical nulls, two of them.** Contrasts that share tissue, protocol or platform
correlate for reasons that are not biological.
- *Permuted contrast labels*: within each reference contrast, permute the sample-to-arm
  assignment where counts are available, recompute, 200 permutations - this is the honest null
  for the reference's own structure.
- *Size-matched random sets*: 1000 random query sets matched on list size and on average
  expression decile, scored against the same reference.
The empirical p is the fraction of null scores at least as extreme, stratified by
`(tissue, platform, assay)` so the null is drawn from comparable contrasts. Where arm
assignments are not recoverable for an old project, only the size-matched null is used, and the
row is flagged `null_mode = size_matched_only`.

**(d) Strip the recurring axes.** PCA over all stored shrunken signatures. The first few
components are the institute's generic axes - typically proliferation, interferon/inflammation,
stress and dissociation response, and a platform/batch axis - and they are **reported
separately**, with this query's loading on each, because "your signature is 40% the institute's
proliferation axis" is itself a useful result. Scoring then uses the residual signature with
those components projected out: `tau_resid`. Ranking is on `tau_resid`; `tau_raw` is shown
alongside so a large gap between them is visible.

**Scoping.** Every hit carries `scope_tissue`, `scope_lab`, `scope_disease`. The interesting
cell is a strong **residual** hit **across** tissue and **across** lab: same transcriptional
move, different organ, different group, nothing generic left in it. The chapter sorts on that
cell and says so.

All connectivity output is `inferred`, never `measured` - tau is a model output over another
project's summary statistics.

## Cost and the gate

**Query: low.** A query is one parquet read and a vectorised scoring pass; the token cost is
the chapter's summary of the top rows.
**Build: high**, but in compute, not tokens - a full-archive sweep is hours of Slurm time plus
the nulls, run once and refreshed by the publication hook. Not gated: the expensive half is
never triggered by an ordinary analysis run, and the cheap half is cheap. If the store is
missing, this skill reports that and asks the analyst to schedule the build rather than
starting one.

## CLI Reference

```bash
python scripts/build_signature_store.py --backfill --output discovery/work/signature_store
python scripts/build_signature_store.py --project RN19010 --write-db      # publication hook
python scripts/build_signature_store.py --fit-axes --n-pc 5
python scripts/query_signature_store.py --input discovery/input --output discovery/work/signature_store
python scripts/query_signature_store.py --input discovery/input --scope cross_tissue --top 40
python scripts/query_signature_store.py --demo --output /tmp/sig          # offline, 40 contrasts
```

## Demo

```bash
python scripts/query_signature_store.py --demo --output /tmp/sig
```

Expected: 40 synthetic contrasts, 5 generic axes fitted, the planted anti-correlated pair
recovered at `tau_resid = -0.81`, empirical p < 0.005, and three raw hits that disappear once
PC1 (the planted proliferation axis) is projected out.

## Output Structure

```
discovery/work/signature_store/
  connectivity.tsv       # signature_id, project_id, contrast_name, group, tau_raw, tau_resid,
                         # es_up, es_dn, p_emp, q, null_mode, n_samples, scope_*, url
  generic_axes.tsv       # pc, variance_explained, top loading genes, query loading
  store_manifest.json    # store_version, universe size, n contrasts, build date, consent set
  signatures.parquet     # the shrunken vectors (workdir/ if above ~50 MB)
  statements.jsonl
  reproducibility/commands.sh, environment.yml, checksums.sha256
discovery/output/
  connectivity.tsv
  fig_connectivity_ma.pdf, fig_connectivity_volcano.pdf   # MA before volcano, house order
```

## Dependencies

python >= 3.10, pandas, numpy, scipy, scikit-learn, pyarrow, sqlalchemy, pymysql, pyyaml - all
in the house apptainer image `r450.python310.ubuntu.22.04` venv. A read-only MySQL account.

## House rules respected

- Project-relative paths and the layout from
  `general-setup-folder-structure-and-project-directory`; the parquet matrix goes to
  `workdir/` when it exceeds the size rule, never under `scripts/`.
- Apptainer `r450.python310.ubuntu.22.04` with the project venv/renv
  (`general-reproducible-analysis-environment`); lock copied into `reproducibility/`.
- The build sweep, the PCA fit and the permutation nulls are Slurm jobs submitted through
  `general-hpc-connection-skill` - never run interactively.
- Figures use `theme_crick()` and the Crick palette, MA plot before volcano
  (`general-figure-and-sample-styles-skill`).
- Chapter 4 follows `general-html-report-style`: Quarto book chapter, numbered legends with
  download links, DT/itables table of the top hits, JS-free drop-downs per scope,
  `check_report.py` before the chapter is done.
- The publication write hook belongs in `bulkRNAseq-main-build-biologic-website` and
  `sc-create-biologic-website`.

## Gotchas

- Correlation without a null is the classic failure: contrasts from the same lab, protocol and
  platform correlate at tau ~ 0.3 with no shared biology. The stratified null is not optional.
- Single-cell contrasts with fewer than ~20 cells per arm give unstable vectors; the build
  drops them and records the count in `store_manifest.json`.
- Mouse contrasts enter through the one-to-one homologene ortholog mapping only; one-to-many
  mappings are dropped, not duplicated, exactly as the contract requires.
- A contrast run with a different reference level enters with the opposite sign. The build
  takes the sign from the contrast name as recorded by the website module and flags any
  contrast whose direction could not be determined rather than guessing.
- Refusing to refresh the store is a real failure mode: a stale `store_version` means new
  projects are invisible. The manifest's build date is rendered in the chapter.
- `tau_resid` near zero with large `tau_raw` is not a null result - it is the finding that your
  signature is a generic axis, and should be reported as such.

## Safety

- Read-only on bioLOGIC's project tables; writes only `discovery_signature_store` and its
  parquet matrix.
- **Governance**: published projects enter the store first. An unpublished project enters only
  with the owning lab's recorded opt-in (`consent_cross_project` in the study index), and the
  consent set is recorded in `store_manifest.json` for every build.
- Hits into unpublished projects are reported to the querying analyst as "contact <lab>",
  without the gene-level detail, unless the owning lab shared it.
- No data leaves the Crick network.

## Agent Boundary

The agent may build, query, rank and summarise. It may **not** add an unpublished project
without recorded consent, report a hit without its empirical p, rank on `tau_raw` when the
residual score is available, present a connectivity hit as a shared mechanism, or lower a
threshold to produce a hit.

## Integration

**Chaining partners**: `discovery-biologic-study-index` (scope and null strata, required),
`discovery-contract` (the query), `discovery-biologic-category-resonance` (the set-level
counterpart - agreement across both is the strong case), `discovery-hypothesis-board` and
`discovery-transformative-potential` (consume the hits), `discovery-evidence-tier`,
`bulkRNAseq-main-build-biologic-website` and `sc-create-biologic-website` (the write hook).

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

## Citations

- van der Schaar, M. *How I'm using AI to help biologists reinvent discovery.* Nature **660**,
  643-645 (17 December 2026).
- Lamb, J. et al. *The Connectivity Map.* Science **313**, 1929-1935 (2006); Subramanian, A. et
  al. *Cell* **171**, 1437-1452 (2017) - the bidirectional, null-calibrated scoring this module
  follows.
- Stephens, M. *False discovery rates: a new deal.* Biostatistics **18**, 275-294 (2017) -
  adaptive shrinkage.
- House modules: `general-setup-folder-structure-and-project-directory`,
  `general-reproducible-analysis-environment`, `general-hpc-connection-skill`,
  `general-figure-and-sample-styles-skill`, `general-html-report-style`.
