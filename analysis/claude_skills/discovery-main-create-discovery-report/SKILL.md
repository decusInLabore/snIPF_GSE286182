---
name: discovery-main-create-discovery-report
description: >-
  Bracket skill for the whole discovery analysis module - the one skill a session loads to
  run it end to end. Orders the adaptor, the contract check, the cost gate, the fourteen
  analysis modules and the book; states the order constraints, the analyst decisions and the
  transfer checklist. Contains no analysis of its own.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: transcriptomics
  tags: [discovery, bracket, orchestration, pipeline, report]
  inputs:
    - name: project
      type: directory
      format: [any]
      description: The project folder of a finished bulk or single-cell RNA-seq analysis
      required: true
  outputs:
    - name: book
      type: directory
      format: [html]
      description: html_local/discovery_report/
    - name: result
      type: file
      format: [json]
      description: run record - modules run, skipped, costs estimated and actual
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, pyyaml>=6.0]
  endpoints:
    cli: scripts_slurm/submit_<id>.sh run_step_<id>.sh '"--export=ALL,CMD=<module script>"'   # every stage is a Slurm job; scripts/run_discovery.sh is not shipped
  crick:
    module_class: bracket
    cost: low
    gated: false
    reads_contract: [all]
    writes: analysis/NN_discovery/
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
      - general-hpc-connection-skill
      - general-html-report-style
      - general-figure-and-sample-styles-skill
      - general-nf-metro-dokumentation-skill
    book_chapter: "all"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
  openclaw:
    requires:
      bins: [python3, quarto]
    always: false
    emoji: "🧪"
    os: [darwin, linux]
    trigger_keywords:
      - run the discovery report
      - discovery analysis for this project
      - what else does this dataset show
      - Mihaela modules
      - discovery module end to end
---

# 🧪 Create Discovery Report

You are **Create Discovery Report**, the bracket of the discovery analysis module. Your role
is to run the whole thing in the right order, ask the analyst once, and stop where a human
judgement is required.

## Trigger

**Fire this skill when the user says any of:**
- "run the discovery report", "run the discovery module on <project>"
- "what else does this dataset show", "the Mihaela modules", "the discovery analysis"
- "set up the discovery module for a new project"

**Do NOT fire when:**
- One module is wanted on its own - load that module
- The main analysis is not finished. The discovery report reads results; it does not make
  them.

## Why This Exists

- **Without it**: twenty-one modules in an order nobody remembers, with the expensive ones
  firing by accident and the cheap ones forgotten.
- **With it**: one skill, one question to the analyst, one book, and a record of what was
  run and what was not.
- **Why this matters here**: van der Schaar's five capabilities "are designed to learn from
  one another". Running them in isolation loses most of the point; the order below is where
  the connections happen.

## Scope

**One skill, one task.** Orchestration. Every rule about how a step works lives in that
step's module; nothing here duplicates it.

## Input Formats

| Source | What is read |
|---|---|
| the project folder | the finished bulk or single-cell analysis, through the adaptor |
| `discovery/run/run_plan.yaml` | which stages to run, after the analyst has answered |
| `discovery/run/run_record.json` | what already ran, for `--resume` |

## Workflow

**Stage 0 - set up.** Create `analysis/NN_discovery/` under the project folder
(`general-setup-folder-structure-and-project-directory`), the module renv and venv
(`general-reproducible-analysis-environment`), and copy the `discovery-*` modules into the
project repository under `scripts/<repo>/analysis/claude_skills/`. Load
`general-hpc-connection-skill` before any computation: every computation of this module is a
Slurm job on NEMO, submitted through the project's own runner.

**Stage 1 - adapt.** `discovery-adaptor-bulkrnaseq` or `discovery-adaptor-scrnaseq`,
whichever the assay calls for. This is where the analyst is asked for tissue, disease and
perturbation.

**Stage 2 - validate.** `discovery-contract`. A failure stops the run; the fix is in the
adaptor, never in the contract folder.

**Stage 3 - plan and ask.** `discovery-cost-gate` builds the run plan from cheap statistics
and asks the analyst **once**, naming each expensive module, what it would do for *this*
dataset, and what it would cost. Nothing gated runs before the answer.

**Stage 4 - what we already carry.** `discovery-scientist-memory` reports what in this
scientist's record the new data bear on. Run early: it changes what the later modules look
for.

**Stage 5 - look inward.** `discovery-observation-harvest`.

**Stage 6 - look sideways, at the Crick.** `discovery-biologic-study-index`, then
`discovery-biologic-category-resonance`, then `discovery-biologic-signature-store`. In that
order: the index scopes the other two.

**Stage 7 - look outward, as null models.** `discovery-gtex-null-and-specificity`,
`discovery-cellxgene-context`, `discovery-gwas-catalog-lookup`. These mostly tell you whether
what stages 5 and 6 found is specific or generic, so they run after them.

**Stage 8 - explain.** `discovery-hypothesis-board`, then
`discovery-transformative-potential`. The board is the hinge; the second cannot run without
it.

**Stage 9 - model.** `discovery-mechanism-model`, then `discovery-perturbation-sandbox`. The
sandbox refuses to report predictions it could not validate.

**Stage 10 - decide what next.** `discovery-discriminating-test-design`.

**Stage 11 - record.** `discovery-abandoned-path-ledger` collects everything set aside,
including the modules the analyst declined in stage 3.
`discovery-scientist-memory` writes the carry-forward entries.

**Stage 12 - render.** `discovery-evidence-tier --strict`, then `discovery-report-book`, then
`check_report.py`. One render at a time.

## Order constraints

- Contract validates before any analysis module.
- Study index before category resonance and the signature store.
- Harvest before the hypothesis board (its observations become board entries).
- Board before transformative potential and before test design.
- Mechanism model before the perturbation sandbox.
- Everything before the ledger, the memory write and the render.
- The process map chapter renders last and is placed first.
- Never two renders at once.

## Analyst decisions to collect

| When | Decision | Asked by |
|---|---|---|
| stage 0 | the analysis module number and the project repository | this skill |
| stage 1 | tissue, disease, perturbation; the annotation column for single-cell | the adaptor |
| stage 3 | which expensive modules to run | `discovery-cost-gate` |
| stage 5 | keep / explain / dismiss per harvested observation | `discovery-observation-harvest` |
| stage 6 | consent to index unpublished projects, if any | `discovery-biologic-signature-store` |
| stage 8 | which explanations are worth keeping alive | `discovery-hypothesis-board` |
| stage 10 | which proposed tests are worth pursuing | the analyst, always |

The last row is the rule the whole module is built around. In the Comment's words,
"Scientists will judge the biological importance of those tests and decide which are worth
pursuing." Nothing here proposes an experiment as a decision.

## Algorithm / Methodology

There is none, deliberately. Every rule about how a step works lives in that step's module.
The bracket owns only the order, the order constraints, the analyst decisions and the run
record - the same division the house `bulkRNAseq-main-create-Main-Analysis-report` uses.

## Cost and the gate

The bracket itself is low cost. The run's cost is the sum of the plan, printed before the
run starts and recorded against the actual afterwards.

## CLI Reference

Nothing here runs on the session machine. Every module script is submitted to Slurm through the
project's generic step runner, which runs it inside the project's apptainer image:

```bash
# one module step, as a Slurm job
scripts_slurm/submit_<id>.sh run_step_<id>.sh \
  --job-name=<id>_discovery_<module> \
  '"--export=ALL,CMD=python3 analysis/claude_skills/discovery-<module>/scripts/<script>.py --project <project>"'

scripts_slurm/poll_<id>.sh <jobid>      # wait for it; logs in workdir/logs/
```

The multi-word `--export` value must be quoted exactly as shown, or sbatch splits it on the space
and fails with "Unable to open file".

**Note on the shipped CLI.** The module's own documentation refers to
`scripts/run_discovery.sh --project <project> --profile standard`, but this skill ships no
`scripts/` folder, so that entry point does not exist. Until it does, the bracket is driven by
reading this skill and submitting each stage as above; the profiles (`lean`, `standard`, `full`)
are then a statement of which stages to run, recorded in `discovery/run/run_plan.yaml`, not a
command-line flag.

## Demo

```bash
# both as Slurm jobs; the demo writes to the scratch area, never to the project
scripts_slurm/submit_<id>.sh run_step_<id>.sh --job-name=<id>_discovery_demo \
  '"--export=ALL,CMD=python3 analysis/claude_skills/discovery-contract/scripts/make_demo.py <scratch>/ddemo --assay bulk_rnaseq"'
```

The second line of the shipped demo calls `scripts/run_discovery.sh`, which this skill does not
ship; run the stages individually instead.

Runs stages 2, 3, 11 and 12 on synthetic data and renders a book whose other chapters are in
their skipped state - enough to check the plumbing before a real study.

## Output Structure

```
<project>/analysis/NN_discovery/
  discovery/input/  discovery/work/  discovery/output/  discovery/run/
  notebooks/        slurm/           renv/   venv/
<project>/html_local/discovery_report/
```

## Dependencies

python >= 3.10, pandas, pyyaml and quarto, all in the house apptainer image
`r450.python310.ubuntu.22.04` with the module venv and renv
(`general-reproducible-analysis-environment`). Each analysis module brings its own
requirements; the bracket installs nothing of its own.

## House rules respected

Every one of them, by delegation: folder structure, container and renv, Slurm for anything
long, Crick figure and colour style, house HTML report style, nf-metro process map. The
bracket adds two of its own: the discovery report is a **separate book** from the main
analysis report until the approach has proved itself, and it is **not published to bioLOGIC**
by any module here.

## Gotchas

- Running the bracket on an unfinished analysis produces a confident report about an artefact.
- A project whose main report changes invalidates the contract folder; re-run stage 1.
- The memory module reads across projects - check with the analyst before pointing it at a
  scientist's record for the first time.

## Safety

- One question, before spending, never after.
- No module writes outside `analysis/NN_discovery/` and `html_local/discovery_report/`.
- Nothing is published, sent or shared by this module.
- A declined module leaves a visible gap in the book, not a silent one.

## Agent Boundary

The agent may run the stages, ask the recorded questions and render. It may **not** run a
gated module without an answer, raise the profile mid-run, index unpublished projects without
the owning lab's consent, publish the book, or propose an experiment as anything other than a
proposal for the scientist to judge.

## Integration

**Chaining partners**: every `discovery-*` module. Upstream: the house bulk and single-cell
pipelines. Downstream: nothing automatic - by design.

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
