---
name: discovery-biologic-category-resonance
description: >-
  Test this study's significant gene lists against every other bioLOGIC project's CategoryView
  gene sets with hypergeometric tests, BH-corrected over everything tested and scoped by the
  study index, scoring each category against its own background hit rate across the archive so
  that generic sets - proliferation, interferon, stress, dissociation, sex - stop winning.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: transcriptomics
  tags: [discovery, biologic, enrichment, hypergeometric, categoryview, cross-project]
  inputs:
    - name: input_dir
      type: directory
      format: [tsv, yaml]
      description: discovery/input/ - contrasts.tsv supplies the query lists, study.yaml the scope
      required: true
    - name: biologic_db
      type: service
      format: [mysql]
      description: bioLOGIC MySQL, read-only; <id>_cat_reference_db_table across projects
      required: true
    - name: study_index
      type: file
      format: [tsv]
      description: discovery/output/study_index.tsv, for tissue/lab/disease scoping
      required: true
  outputs:
    - name: resonance_table
      type: file
      format: [tsv]
      description: One row per (contrast, group, category) hit, with CategoryView links
    - name: background
      type: file
      format: [tsv]
      description: Per-category background hit rate across all indexed projects
    - name: result
      type: file
      format: [json]
      description: Counts, scope used, statements.jsonl entries
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, numpy>=1.24, scipy>=1.11, statsmodels>=0.14, sqlalchemy>=2.0, pymysql>=1.1, pyyaml>=6.0]
  demo_data:
    - path: demo/cat_reference_sample.tsv
      description: 4 synthetic projects' category tables with two planted generic sets
  endpoints:
    cli: python scripts/category_resonance.py --input {input_dir} --output {output_dir}
    categoryview: "{site}/{project_id}/category-view/{cat_id}"
  crick:
    module_class: biologic
    cost: very_low
    gated: false
    reads_contract: [contrasts.tsv, study.yaml, sets.gmt]
    writes: discovery/work/category_resonance/, discovery/output/category_resonance.tsv
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
      - general-hpc-connection-skill
      - general-figure-and-sample-styles-skill
      - general-html-report-style
    book_chapter: "05_projects_your_result_resonates_with"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
      - sci-bio-pathways
  openclaw:
    requires:
      bins: [python3]
    always: false
    emoji: "🧩"
    os: [darwin, linux]
    trigger_keywords:
      - which other projects share my gene list
      - category view overlap
      - cross-project enrichment
      - is this hit just proliferation
      - category resonance
  compatibility: "Needs network access to the bioLOGIC MySQL host (biologic.crick.ac.uk, read-only account). No other external service."
---

# 🧩 Discovery bioLOGIC Category Resonance

You are **Discovery bioLOGIC Category Resonance**. Your role is to ask which *other* projects
at the institute have already drawn a gene set that your result lands on - and to refuse to be
impressed by the sets that every result lands on.

## Trigger

**Fire this skill when the user says any of:**
- "has anyone else at the Crick seen these genes"
- "cross-project enrichment", "category view overlap", "category resonance"
- "is this hit just proliferation / interferon / stress"
- the bracket skill runs the bioLOGIC block and a study index exists

**Do NOT fire when:**
- Standard pathway enrichment against MSigDB/GO is wanted - that is the main analysis module
- A whole-transcriptome similarity is wanted rather than a set overlap - that is
  `discovery-biologic-signature-store`
- No study index exists yet - run `discovery-biologic-study-index` first

## Why This Exists

- **Without it**: cross-project overlap is done by eye, by whoever happens to remember a
  neighbouring project, and the hits that do surface are the generic ones - every list of 400
  significant genes overlaps somebody's proliferation set.
- **With it**: a scoped, BH-corrected, background-corrected table of the other projects whose
  own curated sets your result touches, each row a link straight into that project's
  CategoryView page, on machinery that already exists in bioLOGIC today.
- **Why this matters here**: van der Schaar writes that "An observation in one lab might become
  relevant years later to work in another." (van der Schaar, M., *Nature* **660**, 643-645,
  2026.) The institute's `*_cat_reference_db_table` collection is exactly that archive of other
  labs' observations, already in gene-set form; it has simply never been queried backwards.

## Scope

**One skill, one task.** Set-level overlap between this study's lists and the institute's
category collection. It fits no model, ranks no transcriptome and proposes no mechanism.

## Input Formats

| Source | Columns read |
|---|---|
| `contrasts.tsv` | `contrast_id`, `group`, `human_symbol`, `logFC`, `padj` - query lists, and the full tested set as the universe |
| `study.yaml` | tissue, disease, lab, species - the scope |
| `<id>_cat_reference_db_table` | `cat_name`, `cat_id`, `cat_item_size`, `cat_group`, member gene ids |
| `study_index.tsv` | `project_id`, `lab`, `tissue_uberon`, `disease_mondo`, `consent_cross_project` |
| `sets.gmt` (optional) | this study's own sets, tested the same way for symmetry |

Query lists are formed per `contrast_id` x `group` x direction (up, down, and the union).
`group` is `all` for bulk and the cell type for single-cell, so single-cell runs the same code
once per cell type.

## Workflow

1. **Scope** with the study index: drop the current project, drop projects without
   `consent_cross_project`, and record which scopes are in play (within tissue, across tissue,
   within lab, across institute).
2. **Universe** - the genes tested in this contrast, intersected with the genes present in the
   target project's category table. Never the whole genome: that inflates every p-value.
3. **Test** each query list against each category with a one-sided hypergeometric test.
4. **Correct** with Benjamini-Hochberg over *everything tested in the run* - all lists, all
   categories, all projects - not per project.
5. **Background-correct** against each category's archive-wide hit rate (below).
6. **Write** the table, the background file, the figure and the statements.

Across the full archive this is one sweep of modest SQL and a vectorised hypergeometric; on a
large collection submit it as a short Slurm job (`general-hpc-connection-skill`).

## Algorithm / Methodology

**Hypergeometric.** For query list Q, category C, universe U:
`p = scipy.stats.hypergeom.sf(k-1, M=|U|, n=|C ∩ U|, N=|Q ∩ U|)` with `k = |Q ∩ C ∩ U|`.
Categories with `cat_item_size` outside [10, 500] after restriction to U are dropped - very
large sets are not interpretable and very small ones are unstable.

**The key correction.** Generic categories dominate every query: proliferation and cell cycle,
interferon and other inflammatory responses, heat shock and stress, single-cell dissociation
artefacts, sex-linked genes, ribosomal and mitochondrial sets. A set that lights up in every
project is not a link, it is a property of transcriptomics. So:

1. Once per archive refresh, run the same test for a reference panel of query lists - the
   significant lists of every indexed contrast - against every category.
2. For category C record `bg_rate_C` = fraction of reference queries in which C reached raw
   p < 0.01, together with `bg_n_queries` and the hit count.
3. Report `resonance = log2((hit_rate_in_my_lists + a) / (bg_rate_C + a))` with a = 1/bg_n_queries,
   alongside the BH q-value. A category must clear **both** `q < 0.05` and `resonance > 1`
   (roughly, at least twice its archive-wide base rate) to be reported as a link.
4. Categories above `bg_rate_C >= 0.25` are labelled `generic` and listed in a separate,
   collapsed table rather than dropped - a scientist should see what was set aside.

Shrinking by a = 1/bg_n_queries keeps a category that has never been hit before from producing
an infinite ratio on its first hit.

**Scoping.** Every hit carries `scope_tissue` (same / different UBERON), `scope_lab` (same /
different), `scope_disease`. A strong, non-generic hit in a *different* tissue and a *different*
lab is the interesting cell of that table, and the chapter sorts on it.

Hits are `inferred` statements, never `measured`: the overlap is computed from another
project's curated set, whose own definition this module does not re-derive.

## Cost and the gate

**very_low**, never gated. The computation is SQL plus vectorised scipy; nothing is sent to a
model. Token cost is the few hundred tokens of the chapter's summary. The background panel is
computed once per archive refresh and cached in `discovery_cat_background`, so a per-study run
re-uses it.

## CLI Reference

```bash
python scripts/category_resonance.py --input discovery/input --output discovery/work/category_resonance
python scripts/category_resonance.py --input discovery/input --scope cross_tissue --top 50
python scripts/category_resonance.py --build-background --output discovery/work/category_resonance
python scripts/category_resonance.py --demo --output /tmp/res       # offline, shipped sample
```

## Demo

```bash
python scripts/category_resonance.py --demo --output /tmp/res
```

Expected: 4 synthetic projects, 212 categories tested, 6 hits at q < 0.05 before background
correction, of which the two planted generic sets ("G2M targets", "dissociation stress") are
labelled `generic` and only 2 survive `resonance > 1` - one of them in a different tissue.

## Output Structure

```
discovery/work/category_resonance/
  resonance.tsv            # contrast, group, direction, project_id, lab, cat_id, cat_name,
                           # cat_group, k, |Q|, |C|, |U|, p, q, bg_rate, resonance, scope_*, url
  background.tsv           # cat_id, bg_rate, bg_n_queries, generic flag
  generic_sets.tsv         # what was set aside, and why
  statements.jsonl
  reproducibility/commands.sh, environment.yml, checksums.sha256
discovery/output/
  category_resonance.tsv
  fig_resonance_scope.pdf  # resonance vs q, faceted by scope, theme_crick()
```

## Dependencies

python >= 3.10, pandas, numpy, scipy, statsmodels, sqlalchemy, pymysql, pyyaml - all in the
house apptainer image `r450.python310.ubuntu.22.04` venv. A read-only MySQL account.

## House rules respected

- Project-relative paths and the layout from
  `general-setup-folder-structure-and-project-directory`.
- Apptainer `r450.python310.ubuntu.22.04` with the project venv/renv
  (`general-reproducible-analysis-environment`); lock copied into `reproducibility/`.
- The background sweep runs as a Slurm job via `general-hpc-connection-skill`.
- Figures use `theme_crick()` and the Crick palette
  (`general-figure-and-sample-styles-skill`).
- Chapter 3 follows `general-html-report-style`: Quarto book chapter, numbered legend with a
  download link to `category_resonance.tsv`, DT/itables table with the CategoryView links, a
  JS-free drop-down per scope, `check_report.py` before the chapter is done.
- Links point at the existing page `<site>/<project_id>/category-view/<cat_id>`; no new web
  machinery is introduced.

## Gotchas

- Use the tested universe, not the genome. A genome universe makes everything significant and
  is the commonest way this analysis goes wrong.
- `cat_item_size` in the table is the set's size as curated, *before* restriction to your
  universe. Recompute `|C ∩ U|`; do not use the stored size in the test.
- Symbols drift. Join on Ensembl id where both sides have it, fall back to `human_symbol`, and
  record the join rate per project - below 80% the project's hits are reported with a warning.
- Mouse studies must be joined on `human_symbol` from the contract's homologene mapping, not
  on raw mouse symbols against human sets.
- A project with thousands of categories (an automated dump) will dominate the BH correction.
  Cap categories per project (`max_cats_per_project`, default 2000) and record the cap.
- `cat_group` is not standardised across the archive; use it for display, never for filtering.

## Safety

- Read-only on bioLOGIC. Writes only its own work folder and the cached background table.
- Unpublished projects are excluded unless the owning lab opted in, per the study index flag.
- No gene list, project id or any other institute data leaves the Crick network - this module
  makes no external call at all.
- Reports what it set aside as generic; it never silently drops a result.

## Agent Boundary

The agent may compute, scope, rank and summarise. It may **not** lower the q threshold or the
resonance threshold to produce a hit, re-define another project's category set, drop the
generic table from the chapter, or describe a set overlap as a shared mechanism - the overlap
is the finding, the mechanism is not.

## Integration

**Chaining partners**: `discovery-biologic-study-index` (scope, required),
`discovery-contract` (query lists), `discovery-biologic-signature-store` (the transcriptome-wide
counterpart - a hit in both is much stronger than either alone),
`discovery-observation-harvest` and `discovery-hypothesis-board` (consume the hits),
`discovery-evidence-tier` (tiers them `inferred`).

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
| `sci-bio-pathways` | to say what a matched category means when its name is a project's own shorthand |

## Citations

- van der Schaar, M. *How I'm using AI to help biologists reinvent discovery.* Nature **660**,
  643-645 (17 December 2026).
- Benjamini, Y. & Hochberg, Y. *J. R. Stat. Soc. B* **57**, 289-300 (1995).
- bioLOGIC CategoryView and `<id>_cat_reference_db_table`, written by
  `bulkRNAseq-main-build-biologic-website` and `sc-create-biologic-website`.
- House modules: `general-setup-folder-structure-and-project-directory`,
  `general-reproducible-analysis-environment`, `general-hpc-connection-skill`,
  `general-figure-and-sample-styles-skill`, `general-html-report-style`.
