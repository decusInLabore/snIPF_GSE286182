---
name: discovery-gtex-null-and-specificity
description: >-
  Use GTEx as three null models, never as a discovery set - is this signature simply the
  tissue's own identity programme, does a proposed mechanism edge actually co-vary across
  hundreds of independent donors, and does the signature track sex or age. Median TPM comes
  from the GTEx Portal API; the donor-level read-count matrices are cached once in the shared
  reference folder.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: bulk transcriptomics
  tags: [discovery, gtex, null-model, tissue-specificity, covariation, sex, age, external-resource]
  inputs:
    - name: input_dir
      type: directory
      format: [tsv, yaml]
      description: discovery/input/ - study.yaml, contrasts.tsv, sets.gmt
      required: true
    - name: edges
      type: file
      format: [tsv]
      description: Optional edges.tsv from discovery-mechanism-model, for use (b)
      required: false
    - name: gtex_reference
      type: directory
      format: [gct, txt, parquet]
      description: Cached GTEx v10 gene reads, sample attributes and subject phenotypes
      required: false
  outputs:
    - name: specificity
      type: file
      format: [tsv]
      description: Per-gene tau and top tissue, plus the signature-level specificity verdict
    - name: edge_covariation
      type: file
      format: [tsv]
      description: Per-edge Spearman rho across GTEx donors with a matched-pair null
    - name: sex_age
      type: file
      format: [tsv]
      description: Signature score modelled on sex, age bracket and the technical covariates
    - name: result
      type: file
      format: [json]
      description: GTEx release, tissues used, donor counts, statements.jsonl entries
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, numpy>=1.24, scipy>=1.11, statsmodels>=0.14, pyarrow>=14, requests>=2.31, pyyaml>=6.0]
  demo_data:
    - path: demo/gtex_small/
      description: 54 tissues x 3000 genes median TPM, plus 120 synthetic donors for one tissue
  endpoints:
    cli: python scripts/gtex_null.py --input {input_dir} --output {output_dir}
    rest: https://gtexportal.org/api/v2
    median_expression: https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId={id}
    bulk_counts: GTEx_Analysis_v10_RNASeQCv2.4.2_gene_reads.gct.gz (cached once, shared folder)
  crick:
    module_class: external
    cost: low
    gated: false
    reads_contract: [study.yaml, contrasts.tsv, sets.gmt]
    writes: discovery/work/gtex/, discovery/output/gtex_specificity.tsv
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
      - general-hpc-connection-skill
      - general-figure-and-sample-styles-skill
      - general-html-report-style
    book_chapter: "08_is_this_generic"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
      - sci-bio-single-cell
  openclaw:
    requires:
      bins: [python3]
    always: false
    emoji: "📊"
    os: [darwin, linux]
    trigger_keywords:
      - is my signature tissue specific
      - is this just the tissue identity programme
      - do these genes co-vary in healthy people
      - is this a sex effect
      - gtex
  compatibility: "Needs network access to gtexportal.org for median TPM. The donor-level count matrices and the open-access annotation files are fetched once into the shared reference folder; after that the module runs offline."
---

# 📊 Discovery GTEx Null and Specificity

You are **Discovery GTEx Null and Specificity**. Your role is to try to explain the project's
result away with public human data before anyone builds on it. GTEx is used here only as a
null.

## Trigger

**Fire this skill when the user says any of:**
- "is my signature specific to this tissue", "is this just liver being liver"
- "do these genes actually co-vary", "is this module real"
- "could this be a sex effect", "could this be age"
- the bracket skill runs the external block, or `discovery-mechanism-model` has proposed edges

**Do NOT fire when:**
- Disease specificity is the question - GTEx donors do not have the disease, and this module
  cannot answer it (say so and stop)
- Single-cell abundance or cell-state identity is the question (`discovery-cellxgene-context`)
- eQTL or variant work is wanted - out of scope here

## Why This Exists

- **Without it**: a tissue identity programme is written up as a disease signature, a
  co-expression module inferred from twelve samples is taken as a mechanism, and a sex effect
  in a small unbalanced cohort is attributed to the treatment.
- **With it**: three cheap, pre-registered null tests, each with an answer the project's own
  samples cannot give.
- **Why this matters here**: van der Schaar argues that "When predictions fail, scientists
  should be able to identify which mechanism or relationship needs revising."
  (van der Schaar, M., *Nature* **660**, 643-645, 2026.) GTEx is where a proposed relationship
  can fail cheaply and specifically, edge by edge, before anyone commits an experiment to it.

## Scope

**One skill, three null models.** No differential expression against GTEx, no disease
inference, no eQTL, no deconvolution.

## Input Formats

| File | Used for |
|---|---|
| `study.yaml` | `species`, `tissue_uberon` -> GTEx `tissueSiteDetailId` via the mapping table |
| `contrasts.tsv` | `human_symbol`, `logFC`, `padj` per `group` - the signature |
| `sets.gmt` | optional named modules to test instead of the contrast signature |
| `edges.tsv` | `source`, `target`, `sign` from the mechanism model - use (b) |

`group` is `all` for bulk and the cell type for single-cell; for single-cell the signature of
each cell type is tested separately against the whole-tissue GTEx null, which is the honest
comparison a bulk reference can give.

## Workflow

1. **Map** the study tissue to GTEx tissue identifiers; record unmapped terms as a note.
2. **(a) Specificity**: median TPM across all 54 tissues, tau per gene, signature verdict.
3. **(b) Co-variation**: donor-level counts for the matched tissue, covariate-adjusted,
   one Spearman per proposed edge against a matched-pair null.
4. **(c) Sex and age**: signature score per donor, modelled with the technical covariates.
5. **Write** the limits into the chapter body (below), the statements as `inferred`, the
   figures, and - for every edge that fails (b) - a row the mechanism model reads back.

## Algorithm / Methodology

**(a) Is this the tissue's own identity programme?** From the median-TPM matrix (genes x 54
tissues), tau per gene: `tau = sum_i (1 - x_i / x_max) / (n - 1)` on log2(TPM+1), where tau = 1
is perfectly tissue-restricted and 0 is uniform. For each gene the top tissue is recorded. The
signature-level statistic is the fraction of up genes whose top tissue is the study's own
tissue, compared with 1000 random gene sets matched on mean expression decile and gene length
decile. A fraction far above the null means the contrast is moving the tissue's identity
programme - often a purity, dissection or composition effect rather than a regulatory one, and
the chapter says which. One pass over one cached matrix; this is the cheapest useful test in
the whole toolkit.

**(b) Does the module actually co-vary?** GTEx gives hundreds of independent donors per tissue,
so every edge the mechanism model proposes gets a free test that does not reuse the project's
own samples. Counts are filtered to genes with >= 6 reads in >= 20% of donors, TMM-normalised,
log2-CPM transformed, inverse-normal transformed per gene, and the first 15 principal
components are regressed out (the GTEx eQTL convention) so that batch, ischaemic time and
broad cell-composition axes do not manufacture correlation. Then one Spearman rho per edge,
with a null built from 1000 gene pairs matched on expression decile and on mean pairwise
correlation, and BH over all edges. Each edge returns `rho`, bootstrap 95% CI, `p_emp`, `q`,
`n_donors`, and `covaries` in {supported, not_supported, underpowered}. An edge that does not
co-vary across 300 healthy donors is not thereby wrong - it may be condition-specific - and
the verdict wording in `params.yaml` says exactly that.

**(c) Sex and age.** The signature score per donor is the mean z-score over the signature's up
genes minus the mean over its down genes, on the adjusted matrix before PC removal. Model:
`score ~ SEX + AGE + DTHHRDY + SMTSISCH + SMRIN`, OLS, with `AGE` as the ordinal 10-year
bracket GTEx publishes. Reported as standardised effect sizes with CIs, not just p-values,
because the useful output is "sex moves this score by 0.1 SD, your condition moves it by 1.4
SD" - a comparison a project with eight donors cannot make for itself.

**The limits, stated in the chapter body and never in a footnote**: GTEx is human only; it is
bulk, so a cell-type-restricted effect is diluted; and the donors are post-mortem and do not
have the disease under study. This module answers "is this generic" well and "is this
disease-specific" not at all. Any statement implying the latter is a defect, and
`check_report.py` greps the chapter for the forbidden phrasings listed in `params.yaml`.

## Cost and the gate

`low`, ~4,000 tokens, **not gated**. The matrices are cached, the statistics are vectorised,
and the token cost is a short verdict per test. It runs on every bracket invocation that has a
human-mappable tissue - a null model nobody chose to run is a null model nobody ran.

## CLI Reference

```bash
python scripts/fetch_gtex_reference.py --release v10 --output <shared_reference_folder>/gtex
python scripts/gtex_null.py --input discovery/input --output discovery/work/gtex
python scripts/gtex_null.py --input discovery/input --tests a,c
python scripts/gtex_null.py --input discovery/input --edges discovery/work/mechanism/edges.tsv
python scripts/gtex_null.py --demo --output /tmp/gtex        # offline, shipped subset
```

## Demo

```bash
python scripts/gtex_null.py --demo --output /tmp/gtex
```

Expected: the planted hepatocyte identity set returns specificity fraction 0.78 against a null
median of 0.06; two of the five planted edges co-vary (rho 0.52 and 0.41, q < 0.01) and three
do not; and the planted sex-linked set shows a 1.9 SD sex effect while the control set shows
0.04 SD.

## Output Structure

```
discovery/work/gtex/
  specificity.tsv        # human_symbol, tau, top_tissue, median_tpm_study_tissue, in_signature
  specificity_summary.tsv# contrast_id, group, frac_top_tissue, null_mean, null_p, verdict
  edge_covariation.tsv   # source, target, expected_sign, rho, ci_lo, ci_hi, p_emp, q,
                         # n_donors, covaries
  sex_age.tsv            # contrast_id, group, term, beta_sd, ci_lo, ci_hi, p, n_donors
  gtex_manifest.json     # release, tissues, donor counts, covariates, cache checksums
  statements.jsonl
  reproducibility/commands.sh, environment.yml, checksums.sha256
discovery/output/
  gtex_specificity.tsv
  fig_tau_ma.pdf, fig_tau_volcano.pdf, fig_sex_age_effects.pdf
```

## Dependencies

python >= 3.10, pandas, numpy, scipy, statsmodels, pyarrow, requests, pyyaml - all in the house
apptainer image `r450.python310.ubuntu.22.04` venv. The reference fetch (~4 GB) and the
covariate-adjustment pass are Slurm jobs.

## House rules respected

- Project-relative paths and the layout from
  `general-setup-folder-structure-and-project-directory`; the GTEx matrices live in the shared
  reference folder, never under `scripts/` and never copied per project.
- Apptainer `r450.python310.ubuntu.22.04` with the project venv/renv
  (`general-reproducible-analysis-environment`); lock copied into `reproducibility/`.
- The reference fetch and the adjustment pass run as Slurm jobs through
  `general-hpc-connection-skill`.
- Figures use `theme_crick()` and the Crick palette, MA plot before volcano, never inline hex
  (`general-figure-and-sample-styles-skill`).
- Chapter 6 follows `general-html-report-style`: Quarto book chapter, numbered legends with
  download links, DT/itables tables, JS-free drop-downs per test, `check_report.py`.

## Gotchas

- GTEx tissue names are not UBERON; the mapping table is hand-curated and incomplete. An
  unmapped tissue is reported as a note, and tests (b) and (c) are skipped rather than run
  against a guessed tissue.
- Skipping the PC adjustment in (b) makes almost every pair of expressed genes correlate; the
  unadjusted rho is kept in the table precisely so the difference is visible.
- Tau on TPM is sensitive to gene length and to lowly expressed genes; genes below the median
  TPM threshold in every tissue are excluded, not given tau = 1.
- Age is a 10-year bracket, not years. Treating it as continuous years overstates precision.
- Mouse studies enter through `human_symbol`; the ortholog loss is reported with the verdict,
  because a specificity statement over 60% of a signature is a weaker statement.
- A signature that is both highly specific and strongly condition-driven is common and not a
  contradiction - the verdict text must not force a single explanation.

## Safety

- Read-only on public data. **Only gene symbols and tissue identifiers leave the Crick** -
  never sample names, project identifiers or any project metadata; the generic client name in
  `params.yaml` is used as the User-Agent.
- Only open-access GTEx annotations are used. No protected-access individual-level genotype
  data is fetched, and none is needed for these three tests.
- All output is tier `inferred`: a GTEx result is a model output over other people's tissue,
  not a measurement of this study's samples.

## Agent Boundary

The agent may fetch, cache, test and summarise. It may **not** state or imply that a GTEx
result establishes disease specificity, drop the limits paragraph from the chapter, delete an
edge from the mechanism graph because it failed (b) (it marks it, the mechanism model decides),
re-run with a different tissue until the specificity verdict changes, or use protected-access
GTEx data.

## Integration

**Chaining partners**: `discovery-contract` (the signature), `discovery-mechanism-model`
(supplies edges, consumes the co-variation verdicts), `discovery-biologic-signature-store`
(a generic-axis hit there and a low-tau signature here are the same warning from two sides),
`discovery-hypothesis-board` (sex and age become named rival explanations),
`discovery-evidence-tier`, `discovery-report-book` (chapter 6).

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
| `sci-bio-single-cell` | the GTEx Portal lookups (median TPM per tissue, eQTL membership) run through this skill |

## Citations

- van der Schaar, M. *How I'm using AI to help biologists reinvent discovery.* Nature **660**,
  643-645 (17 December 2026).
- GTEx Consortium. *The GTEx Consortium atlas of genetic regulatory effects across human
  tissues.* Science **369**, 1318-1330 (2020).
- Yanai, I. et al. *Genome-wide midrange transcription profiles reveal expression level
  relationships in human tissue specification.* Bioinformatics **21**, 650-659 (2005) - tau.
- House modules: `general-setup-folder-structure-and-project-directory`,
  `general-reproducible-analysis-environment`, `general-hpc-connection-skill`,
  `general-figure-and-sample-styles-skill`, `general-html-report-style`.
