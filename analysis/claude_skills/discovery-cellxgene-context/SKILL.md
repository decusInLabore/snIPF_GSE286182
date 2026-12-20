---
name: discovery-cellxgene-context
description: >-
  Place a Crick cell state or gene programme in the public single-cell landscape without ever
  downloading a matrix - three questions only, answered against a version-pinned CZ CELLxGENE
  Census through obs/var-filtered TileDB-SOMA slices and a cached per-cell-type mean-expression
  cube: does this state already exist elsewhere under another name, where else is the programme
  expressed, and what is this cell type's normal abundance.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: single-cell transcriptomics
  tags: [discovery, cellxgene, census, external-resource, cell-type, abundance, marker-sets]
  inputs:
    - name: input_dir
      type: directory
      format: [tsv, yaml]
      description: discovery/input/ - study.yaml, contrasts.tsv, composition.tsv, sets.gmt
      required: true
    - name: census_cube
      type: directory
      format: [parquet]
      description: Cached per-cell-type mean-expression cube for the Crick tissue list
      required: false
  outputs:
    - name: state_matches
      type: file
      format: [tsv]
      description: Candidate public cell types for each query state, scored on marker overlap
    - name: programme_expression
      type: file
      format: [tsv]
      description: Where else the gene programme is expressed, per cell type and tissue
    - name: abundance_reference
      type: file
      format: [tsv]
      description: Donor-level normal abundance of each queried cell type, median and IQR
    - name: result
      type: file
      format: [json]
      description: Census version, cube build date, slices read, statements.jsonl entries
  dependencies:
    python: ">=3.10"
    packages: [cellxgene-census>=1.15, tiledbsoma>=1.11, pandas>=2.0, numpy>=1.24, scipy>=1.11, pyarrow>=14, requests>=2.31, pyyaml>=6.0]
  demo_data:
    - path: demo/cube_lung_small.parquet
      description: 12 cell types x 2000 genes mean-expression cube plus cached CellGuide sets
  endpoints:
    cli: python scripts/cellxgene_context.py --input {input_dir} --output {output_dir}
    census: cellxgene_census.open_soma(census_version="2025-01-30")
    cellguide: https://cellguide.cellxgene.cziscience.com/api/v1/{cl_id}/marker_genes
  crick:
    module_class: external
    cost: low_medium
    gated: true
    reads_contract: [study.yaml, contrasts.tsv, composition.tsv, sets.gmt]
    writes: discovery/work/cellxgene/, discovery/output/cellxgene_context.tsv
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
      - general-hpc-connection-skill
      - general-figure-and-sample-styles-skill
      - general-html-report-style
    book_chapter: "07_the_same_state_elsewhere"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
      - sci-bio-single-cell
  openclaw:
    requires:
      bins: [python3]
    always: false
    emoji: "🗺️"
    os: [darwin, linux]
    trigger_keywords:
      - has this cell state been described before
      - what is this cluster called elsewhere
      - where else is this gene programme expressed
      - is this proportion change large
      - cellxgene census
  compatibility: "Needs network access to CZ CELLxGENE Census (S3-backed TileDB-SOMA) and to cellguide.cellxgene.cziscience.com. Runs offline once the cube and the CellGuide cache are built. Census slices are read on a Slurm node, not on a laptop."
---

# 🗺️ Discovery CELLxGENE Context

You are **Discovery CELLxGENE Context**. Your role is to tell a Crick single-cell project what
the public atlases already know about its cell state, its gene programme and its proportions -
in three questions, from slices, never from a downloaded matrix.

## Trigger

**Fire this skill when the user says any of:**
- "has anyone described this cell state before", "what is this cluster called in the atlases"
- "where else is this gene programme expressed"
- "is a change from 4% to 9% of this cell type a lot"
- "check CELLxGENE", "is this population real"

**Do NOT fire when:**
- The user wants bulk tissue specificity (`discovery-gtex-null-and-specificity`, cheaper)
- The user wants a Crick-internal match (`discovery-biologic-signature-store`)
- The user wants label transfer or integration onto a reference - that is an analysis
  decision for the main single-cell module, not a discovery lookup

## Why This Exists

- **Without it**: a cluster is named from its top markers and from the analyst's memory, and
  a state that has been published three times under three names is reported as new - or a
  genuinely new state is dismissed because it resembles something half-remembered.
- **With it**: a named, ontology-typed, version-pinned answer in minutes, with the public
  cell counts behind it.
- **Why this matters here**: van der Schaar describes the goal as a partner "one that learns
  not only how to answer scientific questions, but also which questions are worth asking"
  (van der Schaar, M., *Nature* **660**, 643-645, 2026). Knowing that a state is already
  catalogued, or that a programme is pan-tissue, changes which question is worth asking next.

## Scope

**One skill, three questions.** It does not integrate, transfer labels, run differential
expression against public data, or download a count matrix. Single-cell studies mainly; for
bulk it degrades to question (b) only, scored on the contrast's top genes.

## Input Formats

| File | Used for |
|---|---|
| `study.yaml` | `species`, `tissue_uberon`, `disease_mondo`, `assay` - the slice scope |
| `contrasts.tsv` | `human_symbol`, `logFC`, `padj` per `group` - the programme (question b) |
| `sets.gmt` | the study's own cluster-marker sets - the query states (question a) |
| `composition.tsv` | `group`, `fraction` per `sample_id` - the observed proportions (question c) |

A query state is a `group` with a marker set; a programme is the top `n_programme` (default 200)
signed genes of a contrast. Either way the slice is a few hundred genes in one tissue.

## Workflow

1. **Pin.** Read `census_version` from `params.yaml`. It is an **LTS** release tag
   (`2025-01-30`), never `"latest"`, never `"stable"`.
2. **Question (a) - is this state already known?** CellGuide curated and computational marker
   sets for every Cell Ontology term under the study's tissue. **No matrix is read at all.**
3. **Question (b) - where else is this programme expressed?** Score the programme against the
   cached per-cell-type mean-expression cube; slice the Census only for genes the cube misses.
4. **Question (c) - what is normal abundance?** Census `obs` only: cell counts by
   `cell_type_ontology_term_id` x `donor_id` x `dataset_id` in the tissue, `disease == 'normal'`,
   `is_primary_data == True`.
5. **Write** statements with tier `inferred`, the Census version in every row, and the
   chapter.

## Algorithm / Methodology

**The cube.** For each tissue in the Crick tissue list (`params.yaml: tissues`), the Census
`homo_sapiens` experiment is read once in chunks over the `normalized` X layer and reduced to
`mean_expr`, `pct_expressing` and `n_cells` per `(cell_type_ontology_term_id, tissue_general,
feature_id)`. Stored as partitioned parquet under the shared reference folder, ~200 MB per
tissue, built as a Slurm job and **refreshed per Census release**. Everything after this is
local.

**(a) State identity, matrix-free.** The query marker set (top 50 by `logFC` with `padj < 0.05`)
is compared with each CellGuide marker set by one-sided Fisher exact test over the genes
measured in both, plus a rank-weighted overlap that rewards agreement among the top 10. Reported
with the CL term, its label, its synonyms and the CellGuide description. Three or more
near-equal matches is itself the answer - the state is a common one under several names.

**(b) Programme location.** Within the cube, each gene is z-scored across cell types, and the
programme score for a cell type is the mean z over the programme's up genes minus the mean z
over its down genes. Significance comes from 1000 random gene sets matched on mean-expression
decile in the cube, not from a parametric test. The output ranks cell types by score and flags
`pan_tissue = TRUE` when more than 25% of cell types score above the 95th null percentile -
a pan-tissue programme is usually proliferation, interferon or stress, and the chapter says so.

**(c) Abundance calibration.** Proportions are computed **per donor**, never pooled across
donors, because pooling turns one large dataset into the population. For each cell type the
output gives median, IQR, the 10th-90th percentile across donors, `n_donors` and `n_datasets`.
The project's own `composition.tsv` fraction is placed on that distribution as a percentile. A
shift that sits inside the normal donor IQR is reported as such - this question exists mainly
to stop a 2-fold change between 6 and 8 mice being written up as remarkable.

**Slice discipline.** Every Census read passes `obs_value_filter` and `var_value_filter`
together, with `column_names` restricted, so a slice is a few hundred genes in one tissue:

```python
adata = cellxgene_census.get_anndata(
    census, organism="Homo sapiens", measurement_name="RNA",
    obs_value_filter="tissue_general == 'lung' and disease == 'normal' and is_primary_data == True",
    var_value_filter="feature_name in ['SFTPC','SCGB1A1', ...]",
    column_names={"obs": ["cell_type_ontology_term_id", "donor_id", "dataset_id"]})
```

A read without a `var_value_filter` is a bug, and the script refuses it.

## Cost and the gate

`low_medium`, ~9,000 tokens, **gated**. The compute is small; the token cost is reading the
candidate matches and writing the chapter. The `gate:` block in `params.yaml` is evaluated by
`discovery-cost-gate`, which asks once with this dataset's numbers - how many groups have an
unmatched marker set, whether `composition.tsv` shows a proportion change, whether the tissue
is covered by the cube. Skipped for a bulk study with no disease or tissue term.

## CLI Reference

```bash
python scripts/build_cube.py --census-version 2025-01-30 --tissues lung,liver,skin --output <ref_dir>
python scripts/build_cube.py --check-release          # prints the pinned vs latest LTS tag
python scripts/cellxgene_context.py --input discovery/input --output discovery/work/cellxgene
python scripts/cellxgene_context.py --input discovery/input --questions a,c
python scripts/cellxgene_context.py --demo --output /tmp/cxg      # offline, shipped cube
```

## Demo

```bash
python scripts/cellxgene_context.py --demo --output /tmp/cxg
```

Expected: the planted "activated fibroblast" marker set matches CL:0000057 fibroblast and
CL:4028004 alveolar fibroblast with Fisher q < 1e-6; the planted interferon programme is
flagged `pan_tissue = TRUE`; and the demo's 9% monocyte fraction lands at the 71st donor
percentile, i.e. inside normal.

## Output Structure

```
discovery/work/cellxgene/
  state_matches.tsv          # group, cl_id, cl_label, n_overlap, odds_ratio, q, rank_score, synonyms
  programme_expression.tsv   # group, cl_id, tissue_general, score, null_p, n_cells, pan_tissue
  abundance_reference.tsv    # cl_id, tissue_general, median_frac, iqr_lo, iqr_hi, p10, p90,
                             # n_donors, n_datasets, project_frac, project_percentile
  census_manifest.json       # census_version, cube_build_date, slices_read, bytes_read
  statements.jsonl
  reproducibility/commands.sh, environment.yml, checksums.sha256
discovery/output/
  cellxgene_context.tsv
  fig_programme_across_celltypes.pdf, fig_abundance_calibration.pdf
```

## Dependencies

python >= 3.10, `cellxgene-census`, `tiledbsoma`, pandas, numpy, scipy, pyarrow, requests,
pyyaml - installed into the project venv inside the apptainer image
`r450.python310.ubuntu.22.04`. TileDB needs the node's outbound HTTPS; the cube build is a
Slurm job.

## House rules respected

- Project-relative paths and the layout from
  `general-setup-folder-structure-and-project-directory`; the cube lives in the shared
  reference folder and is referenced by path, never copied under `scripts/`.
- Apptainer `r450.python310.ubuntu.22.04` with the project venv/renv
  (`general-reproducible-analysis-environment`); the lock is copied into `reproducibility/`.
- The cube build and any Census sweep are Slurm jobs via `general-hpc-connection-skill`.
- Figures use `theme_crick()` and the Crick palette, MA before volcano, never inline hex
  (`general-figure-and-sample-styles-skill`).
- Chapter 7 follows `general-html-report-style`: Quarto book chapter, numbered legends with
  download links, DT/itables tables, JS-free drop-downs per question, `check_report.py`.

## Gotchas

- **The pin is the whole reproducibility story.** `census_version="latest"` makes two renders
  of the same report disagree with no diff in the code. The version goes in the manifest, in
  the chapter text and in every statement's source.
- A cube built against one Census release and queried after another is worse than no cube; the
  build date and the pinned tag are compared at every run and mismatch is a hard error.
- `is_primary_data == False` cells are duplicates across datasets; counting them inflates
  abundance by several-fold in well-studied tissues.
- CellGuide computational markers are derived from the Census itself, so (a) and (b) are not
  independent evidence. The chapter must not present agreement between them as replication.
- Mouse studies: the Census has `mus_musculus`, but the cube is keyed on human symbols, so the
  contract's `human_symbol` column is used and the one-to-one ortholog loss is reported.
- `tissue_general` is coarse. A match in "lung" may be a different compartment; the CL term,
  not the tissue, carries the meaning.

## Safety

- Read-only on public data. **Only gene symbols and ontology terms leave the Crick** - never
  sample names, project identifiers, lab names, donor metadata or counts.
- No user-identifying string goes into the HTTP User-Agent; the generic client name in
  `params.yaml` is used.
- All output is tier `inferred`. A public atlas match is not a measurement of your cells.

## Agent Boundary

The agent may slice, score, rank and summarise. It may **not** run a Census read without both
filters, use an unpinned Census version, rename the project's cluster to the matched CL label
in any analysis file, present a marker overlap as a validated identity, or claim a proportion
change is abnormal without the donor-level distribution beside it.

## Integration

**Chaining partners**: `discovery-contract` (the query), `discovery-cost-gate` (the gate),
`discovery-observation-harvest` (an unmatched state is an observation), `discovery-mechanism-model`
(public expression supports or contradicts a proposed edge), `discovery-hypothesis-board`,
`discovery-evidence-tier`, `discovery-report-book` (chapter 7).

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
| `sci-bio-single-cell` | CZ CELLxGENE CellGuide for what a cell type is and its curated markers, and the Census and GTEx Portal lookups; opened before any Census call |

## Citations

- van der Schaar, M. *How I'm using AI to help biologists reinvent discovery.* Nature **660**,
  643-645 (17 December 2026).
- CZI Single-Cell Biology Program et al. *CZ CELLxGENE Discover.* Nucleic Acids Research
  **53**, D886-D900 (2025) - Census and CellGuide.
- Diehl, A. D. et al. *The Cell Ontology 2016.* J. Biomed. Semantics **7**, 44 (2016).
- House modules: `general-setup-folder-structure-and-project-directory`,
  `general-reproducible-analysis-environment`, `general-hpc-connection-skill`,
  `general-figure-and-sample-styles-skill`, `general-html-report-style`.
