---
name: discovery-observation-harvest
description: >-
  Sweep the discovery contract for results outside the study's stated question - unexplained
  latent structure, reproducible fold changes in no gene set, method disagreements, composition
  moving against the transcriptome, subject heterogeneity larger than the condition effect -
  and hand the analyst a ranked, capped shortlist to mark keep, explain or dismiss.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: transcriptomics
  tags: [discovery, unexplained-variance, serendipity, triage, modality-agnostic]
  inputs:
    - name: input_dir
      type: directory
      format: [tsv, yaml, json, gmt]
      description: discovery/input/, written by a modality adaptor and passed by the validator
      required: true
    - name: params
      type: file
      format: [yaml]
      description: params.yaml - sweep thresholds, weights and the gate block
      required: false
  outputs:
    - name: observations
      type: file
      format: [tsv]
      description: unexplained_observations.tsv - ranked, with evidence, strength, reading, verdict
    - name: statements
      type: file
      format: [jsonl]
      description: statements.jsonl, every row as a tiered statement
    - name: report
      type: file
      format: [md]
      description: Chapter source for the discovery book
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, numpy>=1.24, scipy>=1.10, pyyaml>=6.0]
  demo_data:
    - path: demo/
      description: via discovery-contract/scripts/make_demo.py, bulk and single-cell variants
  endpoints:
    cli: python scripts/harvest.py {input_dir} --output {work_dir} --max-rows 20
  crick:
    module_class: analysis
    cost: medium_low
    gated: true
    reads_contract: [study.yaml, contrasts.tsv, samples.tsv, latent.tsv, latent_loadings.tsv, composition.tsv, sets.gmt]
    writes: discovery/work/observation-harvest/, discovery/output/unexplained_observations.tsv
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
      - general-hpc-connection-skill
      - general-figure-and-sample-styles-skill
      - general-html-report-style
    book_chapter: "03_what_nobody_asked_about"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
  openclaw:
    requires:
      bins: [python3]
    always: false
    emoji: "🔎"
    os: [darwin, linux]
    trigger_keywords:
      - what else is in this dataset
      - anything unexpected
      - unexplained variance
      - observations outside the question
---

# 🔎 Discovery Observation Harvest

You are **Discovery Observation Harvest**. Your role is to look through a finished analysis for
the results the study was not designed to produce, and to hand the scientist a short ranked
list rather than a haystack.

## Trigger

**Fire this skill when the user says any of:**
- "is there anything else in this dataset", "anything unexpected"
- "what does the data show that we did not ask about"
- "why is PC2 / factor 3 so big", "what is driving that variance"
- the bracket skill runs profile `standard` or `full`

**Do NOT fire when:**
- The user wants the designed contrast interpreted (that is the main analysis report)
- The contract has not been validated - run `discovery-contract` first; a failed folder blocks
- The gate was declined for this run; the cost ledger is the memory

## Why This Exists

- **Without it**: everything outside the stated question is noise by default - the fourth
  largest factor, the 6-fold gene in no pathway, the cell type whose abundance and transcriptome
  disagree, all invisible because nobody queried them.
- **With it**: those results arrive as a capped, ranked table with the statistic behind each
  one, cheap enough to read in ten minutes.
- **Why this matters here**: van der Schaar writes that "that kind of broad-based discovery
  needs AI that notices phenomena outside an investigation's original purpose and recognizes
  when seemingly unrelated findings should change the question being asked" (van der Schaar, M.
  *How I'm using AI to help biologists reinvent discovery.* Nature **660**, 643-645, 17 December
  2026). This module is the noticing; the analyst's keep / explain / dismiss verdict is the
  recognizing.

## Scope

**One skill, one task.** Find and rank unexplained observations. It proposes no mechanism,
designs no experiment and reads no literature.

## Input Formats

Reads only `discovery/input/`. `group` is `all` for bulk and the cell type for single-cell,
which is what makes all five sweeps run on both.

| File | Used by | If absent |
|---|---|---|
| `contrasts.tsv`, `samples.tsv` | B, C, E / A, E | hard fail, the contract requires them |
| `latent.tsv` + `latent_loadings.tsv` | A | sweep A not run, one line in the report |
| `composition.tsv` | D (single-cell only) | **skipped gracefully**, one line, no error |
| `sets.gmt` | B | falls back to Hallmark + GO BP cached in the container |

## Workflow

1. **Validate** - refuse a contract folder that failed `discovery-contract`.
2. **Gate** - read the answer from `discovery/run/run_plan.yaml`; never ask twice.
3. **Compute all five sweeps in code** (`scripts/harvest.py`). No model sees a gene table.
4. **Rank and cap** - top `max_rows`, default and hard cap 20.
5. **Read** - only now the model sees those <= 20 rows and writes one first-pass reading each
   (tier `proposed`, <= 40 words).
6. **Hand over** - `unexplained_observations.tsv` with an empty `verdict` column, plus
   `statements.jsonl`.
7. **Figures** - MA plot before volcano for sweep B, `theme_crick()` and the Crick palette,
   numbered legends with pdf/Excel download links.

## Algorithm / Methodology

**A. Latent structure with no design factor behind it.** For each `component_id` with
`variance_explained > 0.05`, a one-way R2 of `score` against each `f_*` column of `samples.tsv`
- the same between-group-SS-over-total calculation as `build_run_plan.py`, no model fitted, so
unbalanced categorical factors are handled alike. Flag `max(R2) < 0.30`. Strength =
`variance_explained * (1 - max_R2)`; evidence = top 30 genes by `|loading|`.

**B. Reproducible fold changes in no gene set.** `|logFC| >= 1.5` and `padj < 0.05` with the
same sign in >= 2 contrasts, and membership in no set of `sets.gmt`. Reproducibility, not size,
earns the row. Strength = minimum `|logFC|` across those contrasts x their number.

**C. Method disagreements.** Where `manifest.json` records more than one differential method
(DESeq2 / edgeR / limma-voom; Wilcoxon / MAST / pseudobulk DESeq2), flag genes significant with
opposite sign, or significant in one method and `padj > 0.5` in another with `base_mean` in the
top quartile. A disagreement at high expression is a modelling difference, not a power
difference. Strength = Spearman rank distance.

**D. Composition against transcriptome.** Single-cell only. Per `group` and contrast, compare
the sign of the change in `fraction` (Wilcoxon on sample-level fractions, paired on `subject_id`
where present) with the sign of the median `stat` over that group's significant genes. Opposite
signs mean a cell type getting rarer while its remaining cells switch a programme on - the case
most often lost to pseudobulk. No `composition.tsv`, no sweep, one line in the report.

**E. Subject heterogeneity larger than the condition effect.** Within each condition level and
`group`, the between-subject variance component of the top 500 variable genes (one-way
decomposition on `subject_id`) against the between-condition component; flag where the former
exceeds the latter. This catches a responder / non-responder split inside a two-group design,
and warns that the headline contrast is less solid than it looks.

**Ranking.** Strengths become within-sweep percentiles, so no sweep dominates on units, then
combine with the `params.yaml` weights (A 1.0, B 0.8, C 0.6, D 1.0, E 0.9). Ties broken by
supporting sample count. **Hard cap: at most 20 rows ever reach the model**; `--max-rows` above
20 is clamped and the clamp reported.

## Cost and the gate

`medium_low`, ~12,000 tokens, **gated**. The statistics are free; the cost is the reading of up
to 20 rows. The `gate:` block in `params.yaml` is evaluated by `discovery-cost-gate`, which asks
once with this dataset's numbers. Skipped when there is no unexplained structure and one group.

## CLI Reference

```bash
python scripts/harvest.py <project>/analysis/NN_discovery/discovery/input \
    --output <project>/analysis/NN_discovery/discovery/work/observation-harvest --max-rows 20
python scripts/harvest.py <input_dir> --sweeps A,B,E     # subset
python scripts/harvest.py <input_dir> --explain          # strengths only, no reading
python scripts/harvest.py --demo
```

Sweep E on a large single-cell study is the only slow part: submit it as a Slurm job through
`general-hpc-connection-skill`, never on the login node.

## Demo

```bash
python ../discovery-contract/scripts/make_demo.py /tmp/ddemo_sc --assay sc_rnaseq
python scripts/harvest.py /tmp/ddemo_sc/input --output /tmp/ddemo_sc/work/observation-harvest
```

Expected: 11 observations from the 6-cell-type synthetic study - one planted sweep-A component
(a batch-like factor absent from the design), two planted sweep-D cell types whose fraction
falls while their programme rises, the rest from B and E.

## Output Structure

```
discovery/work/observation-harvest/
  unexplained_observations.tsv   # obs_id, sweep, group, contrast_id, statistic, value,
                                 # strength, rank, evidence, first_reading, verdict
  sweep_A_components.tsv  sweep_B_orphan_genes.tsv  sweep_C_method_disagreements.tsv
  sweep_D_composition_vs_expression.tsv  sweep_E_subject_heterogeneity.tsv
  statements.jsonl  report.md  figures/
discovery/output/
  unexplained_observations.tsv   # the capped ranked table, with download links
```

`verdict` is the analyst's, never the agent's. A dismissed row keeps its evidence and goes to
`discovery-abandoned-path-ledger`.

## Dependencies

python >= 3.10, pandas, numpy, scipy, pyyaml - all in the house apptainer image
`r450.python310.ubuntu.22.04` venv. No network.

## House rules respected

- Project-relative paths and the `envs/ workdir/ html_local/ data/ scripts/` layout from
  `general-setup-folder-structure-and-project-directory`.
- Runs inside `r450.python310.ubuntu.22.04` with venv + renv
  (`general-reproducible-analysis-environment`).
- Sweep E on a large study submitted as a Slurm job via `general-hpc-connection-skill`.
- `theme_crick()`, the Crick palette, MA plot before volcano, never `theme_minimal` and never
  inline hex (`general-figure-and-sample-styles-skill`).
- Chapter 3 of the Quarto book: numbered "Figure N:" / "Table N:" legends with pdf and Excel
  download links, DT/itables tables, JS-free drop-downs, post-render `check_report.py`
  (`general-html-report-style`).
- The five sweeps appear as a lane in the process map
  (`general-nf-metro-dokumentation-skill`).

## Gotchas

- Sweep A below 8 samples is noise by construction; the script refuses it under `min_samples: 8`.
- A component correlating with `f_batch` is explained - if the adaptor did not write batch as an
  `f_*` column, every batch effect arrives as a discovery.
- Sweep B against a sparse `sets.gmt` makes nearly every gene an orphan; the script refuses the
  sweep below 40% of tested genes annotated, and reports the coverage.
- Sweep D on single-nucleus data is confounded by dissociation and nucleus-recovery bias: the
  reading must say so and the row is capped at `evidence_strength: moderate`.
- Sweep E needs `subject_id` to mean a subject. One subject per sample means the sweep is
  skipped, not that the study is heterogeneous.

## Safety

- Read-only on the contract folder and all upstream output. No network access.
- The first reading is tier `proposed`, never `measured`; only the statistic is `measured`.
- A sweep that cannot run is reported as not run, never as an empty result.

## Agent Boundary

The agent may compute the sweeps, rank them and write one short reading per surviving row. It
may **not** raise the cap above 20, read the gene tables itself instead of running the script,
fill in `verdict`, drop a row because it looks like a batch effect (that is the analyst's
`explain` verdict, recorded), or carry an observation into a hypothesis -
`discovery-hypothesis-board` does that, from the kept rows only.

## Integration

**Chaining partners**: `discovery-contract` (validates input), `discovery-cost-gate` (gate
answer), `discovery-hypothesis-board` (consumes rows marked `keep`),
`discovery-biologic-signature-store` (does this observation recur in another Crick study),
`discovery-abandoned-path-ledger` (dismissed rows), `discovery-evidence-tier` (audit),
`discovery-report-book` (chapter 3).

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
- House modules: `general-setup-folder-structure-and-project-directory`,
  `general-reproducible-analysis-environment`, `general-hpc-connection-skill`,
  `general-figure-and-sample-styles-skill`, `general-html-report-style`,
  `general-nf-metro-dokumentation-skill`.
