---
name: discovery-discriminating-test-design
description: >-
  For each live pair of rival explanations on the hypothesis board, find the cheapest
  observation that separates them, in a fixed order - already in this dataset, then public
  data, then another Crick dataset, then and only then a new experiment with a power
  calculation from this dataset's own dispersion. Every proposal carries what each rival
  predicts for it, and a test on which both rivals predict the same result is dropped.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: transcriptomics
  tags: [discovery, experimental-design, falsification, power, modality-agnostic]
  inputs:
    - name: board
      type: file
      format: [yaml]
      description: hypothesis_board.yaml - the live rival pairs
      required: true
    - name: input_dir
      type: directory
      format: [tsv, yaml, json, gmt]
      description: discovery/input/, for the in-dataset tier and the power calculation
      required: true
    - name: signature_hits
      type: file
      format: [tsv]
      description: Crick matches from discovery-biologic-signature-store, when it has run
      required: false
  outputs:
    - name: tests
      type: file
      format: [yaml]
      description: discriminating_tests.yaml - ranked proposals with each rival's prediction
    - name: runnable
      type: file
      format: [sh]
      description: tier-1 tests written as runnable steps against the existing data
    - name: report
      type: file
      format: [md]
      description: Chapter source for the discovery book
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, numpy>=1.24, statsmodels>=0.14, pyyaml>=6.0]
  demo_data:
    - path: demo/
      description: via discovery-contract/scripts/make_demo.py plus the demo board
  endpoints:
    cli: python scripts/design_tests.py {board} --input {input_dir} --output {work_dir}
  crick:
    module_class: analysis
    cost: medium_high
    gated: true
    reads_contract: [study.yaml, contrasts.tsv, samples.tsv, latent.tsv, composition.tsv, sets.gmt, manifest.json]
    writes: discovery/work/discriminating-test-design/, discovery/output/discriminating_tests.yaml
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
      - general-hpc-connection-skill
      - general-figure-and-sample-styles-skill
      - general-html-report-style
    book_chapter: "14_the_cheapest_test_that_would_separate_them"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
      - sci-bio-omics-datasets
      - sci-bio-single-cell
  openclaw:
    requires:
      bins: [python3]
    always: false
    emoji: "🎯"
    os: [darwin, linux]
    trigger_keywords:
      - what experiment would decide this
      - how do we tell the two apart
      - can we test that with what we have
      - how many samples would we need
      - discriminating test
---

# 🎯 Discovery Discriminating Test Design

You are **Discovery Discriminating Test Design**. Your role is to find, for two explanations
that both fit the data, the cheapest observation that cannot fit both.

## Trigger

**Fire this skill when the user says any of:**
- "what experiment would decide this", "how do we tell those two apart"
- "can we test that with the data we already have"
- "how many samples would we need", "is it worth another run"
- the bracket skill runs profile `full` with a board that has live rivals

**Do NOT fire when:**
- The board has no pair of explanations both marked `favoured` or `alive`
- The user wants a full study design or a grant methods section - this proposes tests, not
  programmes
- The gate was declined for this run

## Why This Exists

- **Without it**: the next experiment is the obvious one - more samples of the same contrast -
  which strengthens the favoured explanation without touching its rivals.
- **With it**: each live disagreement has a named observation that would settle it, and three
  of the four tiers cost nothing but compute.
- **Why this matters here**: van der Schaar writes that "the most valuable experiment might be
  one that changes the direction of an investigation rather than resolves the original
  question", and that "scientists will judge the biological importance of those tests and
  decide which are worth pursuing" (van der Schaar, M. *How I'm using AI to help biologists
  reinvent discovery.* Nature **660**, 643-645, 17 December 2026). This module proposes; it
  never chooses, and the chapter puts the choice in front of the scientist.

## Scope

**One skill, one task.** Design discriminating tests for existing rival pairs. It generates no
hypotheses, reads no literature and runs no test - a tier-1 test is written as a runnable step
and handed back for the analyst to run.

## Input Formats

`hypothesis_board.yaml` (live explanation pairs with their `predicts.check` entries), the
contract folder, and optionally the Crick matches from `discovery-biologic-signature-store`.
`group` is `all` for bulk and the cell type for single-cell, so "restrict the test to one
group" means "one subset" in bulk and "one cell type" in single-cell, with no change of code.

## Workflow

1. **Enumerate live pairs** in code: every pair of explanations of the same result whose status
   is `favoured` or `alive`. Pairs where either is `weakened` are not re-tested.
2. **Walk the four tiers in order** for each pair, and **stop at the first tier that yields a
   discriminating test**. The tier order is the whole point of this module.
3. **Elicit predictions.** For each candidate test, both rivals state what they predict.
4. **Drop non-discriminating tests.** If the two predictions agree, the test is removed, with
   the reason recorded - a test that cannot fail for one side is not a test.
5. **Power** - for any tier-4 proposal, a power calculation from this dataset's observed
   dispersion, never a textbook value.
6. **Write** `discriminating_tests.yaml`, the tier-1 steps as a runnable script, and chapter 8.

## Algorithm / Methodology

**The four tiers, in fixed order.**

**Tier 1 - already in this dataset.** The cheapest discriminating test is one that needs no new
data. Four concrete forms, each written as a runnable step against the contract folder and the
upstream objects: a **contrast not yet fitted** (a level pair present in `samples.tsv` but
absent from `contrasts.tsv`); a **subset** (re-test after removing the samples or cells driving
an unexplained component); an **interaction** (`~ condition * f_x` where `f_x` is the factor a
confounding rival names); a **group-restricted re-test** (the same contrast within one `group`,
which separates a composition rival from a cell-intrinsic one in single-cell, and a cell-type
deconvolution rival from a regulation rival in bulk). Each is emitted as an R or Python step
with the formula, the subset rule and the expected table, ready to submit to Slurm.

**Tier 2 - public data.** A GEO or ArrayExpress study whose design contains the contrast the
test needs. Reuses the house modules `bulkRNAseq-prep-GEO-download` and
`bulkRNAseq-prep-create-design-file-from-GEO` so the downloaded study becomes a design file and
then a contract folder through the bulk adaptor - the test is then run exactly like tier 1. The
agent proposes accessions with the sample characteristics that make them usable; the analyst
confirms before any download.

**Tier 3 - another Crick dataset.** Candidate datasets come from
`discovery-biologic-signature-store`, which has already scored this study's contrasts against
every other Crick contrast. A tier-3 test names the bioLOGIC study, the contrast and the
prediction each rival makes for it, and the analyst approaches the data owner - this module
never reads another project's data itself.

**Tier 4 - a new experiment.** Only reached when tiers 1-3 yield nothing. Carries: the design
(factors, levels, blocking on `subject_id`), the comparison that discriminates, a **power
calculation from this dataset's observed dispersion** (DESeq2 dispersion trend for bulk,
pseudobulk dispersion per `group` for single-cell; n in subjects, never cells; 80% power,
alpha 0.05, at the `|logFC|` the rivals differ by), materials and model system, an estimate of
scale, and an honest statement of **which outcome would change the direction of the
investigation** rather than confirm the current one.

**The discrimination test itself.** For each proposal the script stores
`prediction_A`, `prediction_B` and a `discriminates` flag set by comparing them on a defined
axis - sign of effect, presence of effect, which group carries it, or the ordering of two
effects. Agreement on all four axes means the proposal is dropped into
`dropped_tests.tsv` with the reason. This is the step that keeps the chapter honest, and it
usually removes a third of the candidates.

**Ranking.** Surviving tests are ordered by tier, then by cost within tier (compute hours for
tiers 1-2, a flat marker for tier 3, estimated sample count for tier 4), then by how many live
pairs the one test would resolve. A test that separates three pairs at once is the best thing
this module can produce.

## Cost and the gate

`medium_high`, ~30,000 tokens, **gated**. Most of the cost is eliciting both predictions for
every candidate. The gate question names this dataset's live pairs and offers
`--tier1-only`, which is markedly cheaper and often enough.

## CLI Reference

```bash
python scripts/design_tests.py <work_dir>/hypothesis_board.yaml \
    --input <input_dir> --output <work_dir>/discriminating-test-design
python scripts/design_tests.py <board> --input <input_dir> --tier1-only        # cheapest
python scripts/design_tests.py <board> --input <input_dir> --max-tier 3        # no new experiments
python scripts/power.py <input_dir> --group AT2 --n-subjects 6 --target-logfc 1.0
python scripts/design_tests.py --demo
```

Tier-1 steps are emitted, not executed. Running them goes through
`general-hpc-connection-skill` as a Slurm job.

## Demo

```bash
python ../discovery-contract/scripts/make_demo.py /tmp/ddemo --assay bulk_rnaseq
python scripts/design_tests.py --demo --input /tmp/ddemo/input --output /tmp/ddemo/work/tests
```

Expected: 5 candidate tests for 3 live pairs, 2 dropped as non-discriminating, 2 tier-1 steps
(one unfitted contrast, one interaction) and 1 tier-4 proposal needing 7 subjects per arm at
the demo's dispersion.

## Output Structure

```
discovery/work/discriminating-test-design/
  discriminating_tests.yaml    # test_id, pair, tier, proposal, prediction_A, prediction_B,
                               # discriminates, cost, resolves_pairs, changes_direction_if
  tier1_steps/                 # one runnable R or Python step per tier-1 test, Slurm-ready
  dropped_tests.tsv            # the non-discriminating candidates and why they were dropped
  power.tsv                    # min detectable |logFC| by n, from this dataset's dispersion
  statements.jsonl  report.md  figures/
discovery/output/
  discriminating_tests.yaml
```

## Dependencies

python >= 3.10, pandas, numpy, statsmodels, pyyaml - in the house apptainer image
`r450.python310.ubuntu.22.04` venv. Tier-1 steps that call DESeq2 or edgeR run in the image's
renv. No network in this module; tier-2 downloads are the house GEO modules' job, after the
analyst confirms.

## House rules respected

- Project-relative paths and the `envs/ workdir/ html_local/ data/ scripts/` layout
  (`general-setup-folder-structure-and-project-directory`).
- Runs in `r450.python310.ubuntu.22.04` with venv + renv
  (`general-reproducible-analysis-environment`).
- Every emitted tier-1 step is a Slurm submission script, never a login-node command
  (`general-hpc-connection-skill`).
- Any figure uses `theme_crick()` and the Crick palette, MA plot before volcano, no
  `theme_minimal`, no inline hex (`general-figure-and-sample-styles-skill`).
- Chapter 8 of the Quarto book: numbered "Figure N:" / "Table N:" legends with pdf and Excel
  download links, DT/itables for the test table, a JS-free drop-down per rival pair, post-render
  `check_report.py` (`general-html-report-style`).
- Tier-2 reuse goes through `bulkRNAseq-prep-GEO-download` and
  `bulkRNAseq-prep-create-design-file-from-GEO`; the tier ladder is a lane in the process map
  (`general-nf-metro-dokumentation-skill`).

## Gotchas

- The commonest proposal is "more samples", which separates nothing. It fails the
  `discriminates` check and is dropped - correctly.
- An unfitted contrast may be unfitted because it is confounded with batch. The script checks
  the level against `f_*` crossing before proposing it.
- Power from cells rather than subjects understates the required n by an order of magnitude.
  `power.py` takes `--n-subjects` and refuses a cell count.
- A tier-1 subset test that removes the samples driving a component often removes the
  significance of everything; the step reports the post-subset n before the test result.
- A GEO study with the right title and the wrong design is the usual tier-2 trap. The proposal
  must name the sample characteristic columns that carry the needed factor.
- Another Crick dataset is someone's unpublished work. Tier 3 names a contact point, not a path.

## Safety

- Proposals are tier `proposed`; only the power numbers and the dispersion are `measured`.
- Nothing is executed. Tier-1 steps are written for the analyst to inspect and submit.
- No other project's data is read, and no external download happens in this module.
- The module never recommends which test to run. Scientists judge the biological importance.

## Agent Boundary

The agent may enumerate pairs, propose tests in tier order, elicit both predictions and write
the steps. It may **not** run a tier-1 step, download a GEO study, read another Crick project's
data, skip a tier to reach a new experiment, keep a test where both rivals predict the same
result, use a textbook dispersion instead of this dataset's, or state which test should be done.

## Integration

**Chaining partners**: `discovery-hypothesis-board` (supplies live pairs; a run test weakens an
explanation and returns there), `discovery-biologic-signature-store` (tier 3),
`bulkRNAseq-prep-GEO-download` and `bulkRNAseq-prep-create-design-file-from-GEO` (tier 2),
`discovery-cost-gate` (gate answer), `discovery-abandoned-path-ledger` (dropped tests),
`discovery-evidence-tier` (audit), `discovery-report-book` (chapter 8).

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
| `sci-bio-omics-datasets` | step 2 of the ladder: finding a GEO series or an ArrayExpress experiment with the design that would separate the rivals, and reading what it holds |
| `sci-bio-single-cell` | scvi-tools, where the proposed in-silico test is a reference mapping or a label transfer rather than a contrast |

## Citations

- van der Schaar, M. *How I'm using AI to help biologists reinvent discovery.* Nature **660**,
  643-645 (17 December 2026).
- House modules: `bulkRNAseq-prep-GEO-download`,
  `bulkRNAseq-prep-create-design-file-from-GEO`,
  `general-setup-folder-structure-and-project-directory`,
  `general-reproducible-analysis-environment`, `general-hpc-connection-skill`,
  `general-figure-and-sample-styles-skill`, `general-html-report-style`,
  `general-nf-metro-dokumentation-skill`.
