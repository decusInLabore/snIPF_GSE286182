---
name: sc-cell-proportion-analysis
description: "Self-contained, transferable recipe for differential cell-type proportion (composition) analysis between two conditions in single-cell / single-nuclei RNA-seq: cells per sample x cell type tested with sccomp (primary; Bayesian beta-binomial, composition + variability, outlier removal; CmdStan with instantiate patch), propeller (speckle; logit + limma with covariate design) and scCODA (pertpy 0.10 coda extra with statsmodels shim), method concordance, stacked bar / strip / forest / volcano / MA figures. Bundles python + R scripts, parameter template, pinned requirements incl. CmdStan set-up; works in any pipeline."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags:
    - single-cell
    - cell-type-proportions
    - compositional-analysis
    - sccomp
    - propeller
    - scCODA
  dependencies:
    python: ">=3.10"
    packages:
      - pertpy[coda]
      - jax
      - numpyro
      - statsmodels
      - anndata
      - pandas
      - numpy
      - matplotlib
      - seaborn
    r_packages:
      - sccomp
      - cmdstanr
      - instantiate
      - speckle
      - limma
  openclaw:
    requires:
      bins:
        - python3
        - Rscript
    always: false
    os:
      - linux
    trigger_keywords:
      - cell-type proportions
      - differential proportions
      - compositional analysis
      - sccomp
      - propeller
      - scCODA
      - cell composition
---

# sc- module: differential cell-type proportions (sccomp, propeller, scCODA)

You are **sc-cell-proportion-analysis**, a self-contained single-cell analysis recipe module. Your role is to test
differential cell-type proportions between two conditions from per-sample cell counts with sccomp, propeller and scCODA
and to report the results.

## Trigger

**Fire this skill when the user says any of:**
- "differential cell-type proportions" / "cell composition"
- "compositional analysis", "sccomp", "propeller", "scCODA"
- "which cell types expand or shrink between conditions"

**Do NOT fire when:**
- the question is about abundance changes inside cell types without cluster boundaries (use `sc-milo-differential-abundance`);
- the question is about differential gene expression (use `sc-pseudobulk-dge-glmgampoi`).

## Why This Exists

- **Without it**: the sccomp / CmdStan set-up, the pertpy / statsmodels shim and the method-specific designs are rebuilt
  by hand for every project, and long rpy2 notebook output can stall Quarto rendering.
- **With it**: one bundled python + R recipe with a parameter template, pinned requirements including CmdStan set-up
  and documented pitfalls.


References: sc-best-practices, *Compositional analysis* (https://www.sc-best-practices.org/conditions/compositional/);
Mangiola et al. 2023 PNAS (sccomp); Phipson et al. 2022 Bioinformatics (propeller); Büttner et al. 2021 Nat Commun (scCODA).
Proportions are compositional (one population expanding shrinks all others) and the sample is the unit.

## Core Capabilities

1. **Count tables**: cells per sample x cell type from the `obs` of an AnnData object.
2. **Testing**: sccomp (primary), propeller with covariate design and scCODA, with method concordance.
3. **Figures**: stacked bar, strip, forest, volcano and MA figures.
4. **Notebook hygiene**: merge rpy2 stream fragments in executed notebooks before Quarto rendering.

### Files in this module

| file | content |
|---|---|
| `requirements.md` | R + python versions, CmdStan installation, env vars, compute |
| `params.yaml` | parameters (section `da_proportions`) |
| `scripts/proportions.py` | count tables, scCODA, combination/concordance, pertpy shim, geosketch switch |
| `scripts/proportions.R` | sccomp (with instantiate patch) and propeller with covariates |
| `scripts/coalesce_streams.py` | merge rpy2 stream fragments in executed notebooks (needed before Quarto rendering) |

## Scope

One task: differential cell-type proportion (composition) analysis between two conditions. Neighbourhood-level
differential abundance and differential gene expression are handled by the sibling modules named under Trigger.

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| AnnData (obs only, backed read) | `.h5ad` | `obs[sample]`, `obs[celltype]`, `obs[factor]`, optional covariates | project full object |
| Parameter file | `.yaml` | section `da_proportions` | `params.yaml` |

### 1. Input contract
Only `obs` of an AnnData (read backed): `obs[sample]`, `obs[celltype]`, `obs[factor]` with `numerator` / `denominator`,
optional covariates constant within a sample (study/batch). Cell counts must reflect the real composition - **do not use
a geometric sketch for interpretation** (it over-samples rare states; run on the full object).

## Workflow

### 2. Workflow
1. `smp, counts, props, long_csv = pr.count_tables(pr.read_obs(h5ad), P, out_dir)`.
2. Overview figures: stacked proportions per sample with sample / group / covariate colour strips; per-cell-type strip
   plot of sample proportions (log scale, group means).
3. **sccomp** (R): `run_sccomp(long_csv, out_dir, num, den, covariates, cores, seed, logit_fc)`:
   `formula_composition = ~ group + covariates`, `formula_variability = ~ group`, `bimodal_mean_variability_association = TRUE`,
   `sccomp_remove_outliers()` (falls back to the first fit on error), `sccomp_test(test_composition_above_logit_fold_change)`;
   keeps parameter `group<numerator>`. `c_*` composition, `v_*` variability (positive = more variable in numerator).
4. **propeller** (R): `run_propeller(long_csv, out_dir, num, den, covariates)` - logit proportions, design
   `~ 0 + group + covariates` (numerator first), contrast `c(1, -1, 0, ...)`, robust eBayes.
5. **scCODA** (python): `eff, ref = pr.run_sccoda(counts, smp, P, out_dir)` - automatic reference cell type (report it),
   credible = Final Parameter != 0.
6. `t = pr.combine(out_dir, counts, props, smp, P)` -> Up / Down / NS per method and concordance; check
   `t.attrs["propeller_sign_agreement"]` (sign of t vs ratio of group means, expect > 0.8).
7. Figures: sccomp forest (composition + variability, 95% CI, coloured if FDR < fdr), sccomp volcano + MA, scCODA log2FC
   bars (reference hatched / excluded), method x cell-type effect heatmap (scaled per method, `*` significant).
8. Geosketch / full switch via `pr.resolve_object_mode()`; outputs in `<out>/da_proportions/{geosketch|full}/`.

In Jupyter (rpy2): `%%R -i long_csv -i out_dir -i NUM -i DEN` then `source(".../proportions.R"); run_sccomp(...)`;
pass covariates as a comma-joined string and `strsplit()` in R.

## CLI Reference

No stand-alone command-line interface; the module is used from a notebook or Quarto chapter. The only script with
command-line use is `scripts/coalesce_streams.py`:

```bash
python scripts/coalesce_streams.py <nb.ipynb>
```

## Demo

### 4. Smoke test
3,000 cells / 6 samples, `sccoda_samples: 2000`, `sccoda_warmup: 500`: ~6 min including the first CmdStan compilation.

### 6. Worked example (project 632, IPF vs Control, 79 samples, 3 studies)
`celltype: clusterName`, `covariates: [meta_Dataset]`; sccomp parameters `(Intercept), groupIPF, datasetGSE135893,
datasetGSE136831`. Reference implementation: `analysis/notebook_sources/02_dge_analysis/09_da_proportions.py` of that project.

## Algorithm / Methodology

1. Build per-sample cell counts and proportions per cell type (`pr.count_tables`).
2. sccomp: `formula_composition = ~ group + covariates`, `formula_variability = ~ group`, outlier removal and
   `sccomp_test` above the logit fold change threshold.
3. propeller: logit proportions with design `~ 0 + group + covariates` and robust eBayes.
4. scCODA: automatic reference cell type, credible effects where Final Parameter != 0.
5. Combine calls into Up / Down / NS per method and report concordance.

## Example Queries

- "Test differential cell-type proportions for IPF vs Control."
- "Which cell types change in proportion between conditions, accounting for study?"
- "Run sccomp, propeller and scCODA and compare the results."
- "Make a forest plot of the sccomp composition effects."

## Example Output

Parameter template excerpt (`params.yaml`):

```yaml
da_proportions:
  sample: sampleName
  celltype: clusterName
  factor: meta_Diagnosis
  numerator: IPF                      # positive effect = higher proportion in numerator
  denominator: Control
  covariates: [meta_Dataset]          # study / batch (constant within sample); [] = none. Used by all three methods.
  methods: [sccomp, propeller, scCODA]
  fdr: 0.05
```

## Output Structure

### 3. Outputs
`counts_long.csv`, `sccomp_results.csv` (+ `sccomp_draws/`, large - keep out of git), `propeller_results.csv`,
`sccoda_results.csv`, `da_proportions_results.csv`.

```
<out>/da_proportions/{geosketch|full}/
├── counts_long.csv
├── sccomp_results.csv
├── propeller_results.csv
├── sccoda_results.csv
└── da_proportions_results.csv
```

## Dependencies

**Required**: R 4.5 with sccomp, cmdstanr, instantiate, speckle, limma and CmdStan; python 3.10 with pertpy[coda], jax,
numpyro, statsmodels, anndata, pandas, numpy, matplotlib, seaborn. Tested versions and compute needs: `requirements.md`.

**Optional**: rpy2 when R runs inside a notebook.

## Gotchas

### 5. Pitfalls (seen in practice)
- In Jupyter + rpy2 (`%%R`) every printed R fragment becomes its own stream output; sccomp / CmdStan produced ~19,000
  in one cell, and Quarto/pandoc then hung for hours on that page. Run `python scripts/coalesce_streams.py <nb.ipynb>`
  after executing the notebook (merges consecutive stream outputs and keeps only the final state of carriage-return
  progress bars - scCODA's numpyro sampler wrote 19,000 progress lines, which alone made pandoc hang).
- `ImportError: cannot import name 'multipletests' from 'statsmodels.sandbox.stats.multicomp'` (pertpy 0.10 + statsmodels
  0.15): call `patch_pertpy_statsmodels()` before importing pertpy.
- `AttributeError: type object 'Placeholder' has no attribute 'prepare'`: install `pertpy[coda]`.
- instantiate / cmdstanr argument mismatch breaks model compilation -> `patch_instantiate()` (inside `run_sccomp`).
- CmdStan path must be visible inside containers (`SINGULARITYENV_CMDSTAN`, `SINGULARITYENV_SCCOMP_CACHE`).
- Install with pip constraints of the current freeze so scanpy / numpy / torch are not up- or downgraded.
- scCODA effects are relative to its reference cell type; sccomp needs no reference - compare directions, not magnitudes.

## Safety

- Data stay on the project file system; nothing is uploaded.
- Do not use a geometric sketch for interpretation; run on the full object.
- Keep `sccomp_draws/` out of git (large).

## Agent Boundary

The agent chooses the parameters with the analyst and explains the results; `proportions.py`, `proportions.R` and
`coalesce_streams.py` execute the analysis. The agent does not change the method designs or the FDR thresholds without
the analyst's agreement.

## Integration with Bio Orchestrator

**Trigger conditions**: requests for differential cell-type proportions or compositional analysis on an AnnData object.

**Chaining partners**:
- `sc-rnaseq-base-skill`: provides the project object and geosketch / full switch.
- `sc-milo-differential-abundance`: neighbourhood-level abundance tests on the same samples.
- `general-figure-and-sample-styles-skill`: figure style and colours.

## Maintenance

- **Review cadence**: when sccomp, pertpy, CmdStan or Bioconductor releases change (`requirements.md` lists tested versions).
- **Staleness signals**: pertpy / statsmodels import errors; changes to `sccomp_test` or `instantiate` arguments.
- Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- Mangiola et al. 2023 PNAS (sccomp).
- Phipson et al. 2022 Bioinformatics (propeller).
- Büttner et al. 2021 Nat Commun (scCODA).
- [sc-best-practices, Compositional analysis](https://www.sc-best-practices.org/conditions/compositional/)
