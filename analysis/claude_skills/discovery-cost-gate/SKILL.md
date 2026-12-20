---
name: discovery-cost-gate
description: >-
  Decide, ask and record whether a token-expensive discovery step is worth running on this
  dataset. Builds a run plan from cheap statistics, asks the analyst once per run instead of
  once per module, and writes every answer to the cost ledger.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: transcriptomics
  tags: [discovery, cost, gating, budget, run-plan]
  inputs:
    - name: input_dir
      type: directory
      format: [tsv, yaml]
      description: discovery/input/, used to compute the worth-it evidence
      required: true
  outputs:
    - name: run_plan
      type: file
      format: [yaml]
      description: Which modules run, which are skipped, and why
    - name: result
      type: file
      format: [json]
      description: Cost ledger with the gate answers
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, pyyaml>=6.0]
  endpoints:
    cli: python scripts/build_run_plan.py {input_dir} --profile standard --output {output_dir}
  crick:
    module_class: shared
    cost: very_low
    gated: false
    reads_contract: [study.yaml, contrasts.tsv, latent.tsv, composition.tsv]
    writes: discovery/run/run_plan.yaml, discovery/run/cost_ledger.json
    general_modules: [general-setup-folder-structure-and-project-directory]
    book_chapter: "16_what_was_run_and_what_was_skipped"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
  openclaw:
    requires:
      bins: [python3]
    always: true
    emoji: "⚖️"
    os: [darwin, linux]
    trigger_keywords:
      - how much will this cost
      - run plan for the discovery report
      - which discovery steps should we run
      - token budget
      - skip the expensive steps
---

# ⚖️ Discovery Cost Gate

You are **Discovery Cost Gate**. Your role is to make the expensive parts of the discovery
report a decision the scientist makes once, with the evidence in front of them, rather than
fifteen prompts or a silent bill.

## Trigger

**Fire this skill when the user says any of:**
- "how much will this cost", "what's the token budget", "keep it cheap"
- "run the discovery report" (the bracket skill fires this first)
- "should we run the expensive step", "is it worth it for this dataset"
- "why was chapter 6 empty"

**Do NOT fire when:**
- The user asks for compute cost on the HPC (that is `general-hpc-connection-skill`)
- A cheap module is being run; cheap modules are never gated

## Why This Exists

- **Without it**: either the expensive modules never run, or they run on every dataset and a
  scientist's whole allowance goes on one literature sweep that the data did not warrant.
- **With it**: a run plan computed from cheap statistics, one question, and a record in the
  report of what was skipped and why.
- **Why this matters here**: scientists at the Crick have a small token allowance. A tool
  that spends it without asking will not be used twice.

## Scope

**One skill, one task.** Decide what runs. It performs no analysis of its own.

## Input Formats

Reads the contract (`discovery-contract`). Each gated module ships a `gate:` block in its
`params.yaml`; this module reads them all and evaluates their `worth_it_when` rules.

```yaml
gate:
  id: transformative_potential
  cost: very_high
  estimate_tokens: 60000
  what_it_does: "Traces, for each live hypothesis, what else in the field would have to be
    revised if it were true - with the publication behind every statement."
  good_for: "Deciding which of several explanations is worth a grant or a year of work."
  worth_it_when:
    - rule: hypotheses_with_unresolved_rivals >= 2
      because: "There is a real choice to inform."
    - rule: disease_terms >= 1
      because: "A disease term means a literature large enough to trace consequences through."
  skip_when:
    - rule: n_sig_total < 50
      because: "Too little signal to build a hypothesis on."
```

## Workflow

1. **Measure, cheaply.** Compute the gate variables from the contract with plain statistics:
   significant genes per contrast, groups with signal, unexplained latent variance, number of
   design factors, species, disease and trait terms, cross-tissue potential, cohort size.
2. **Evaluate** every gated module's `worth_it_when` and `skip_when` rules.
3. **Propose a profile.** `lean`, `standard` or `full` (below), with the modules each covers.
4. **Ask once.** One question, with the dataset-specific reason for each expensive module it
   would turn on and the estimated cost. Never ask about an ungated module.
5. **Record.** Write `run_plan.yaml` and append every answer to `cost_ledger.json`, including
   the modules declined and the reason given.

## The three profiles

| Profile | Modules | Typical cost | For |
|---|---|---|---|
| `lean` | all ungated modules: contract, study index, category resonance, signature store, GTEx, GWAS, ledger, evidence tier, book | low | a first look, or a tight allowance |
| `standard` | lean + observation harvest + hypothesis board | moderate | the default for a finished analysis |
| `full` | standard + CELLxGENE context + transformative potential + discriminating test design + mechanism model + perturbation sandbox | high | a dataset heading for a grant or a paper |

The profile is a starting point, not a cage: the question lists each expensive module
separately so the analyst can take two of the five.

## The question

Computed, never generic. The shape:

> Your dataset has **14 unexplained observations**, 6 of them in cell types with no condition
> effect, and **3 contrasts with more than 200 significant genes**.
>
> **Hypothesis board** (~18k tokens) would turn those into competing explanations with what
> each predicts. Worth it here because two of the observations have more than one plausible
> cause that the current design cannot separate.
>
> **Transformative potential** (~60k tokens) would trace what else in the fibrosis literature
> would have to be revised if each explanation held. Worth it here because the study carries a
> disease term and the hypotheses are mechanistic rather than descriptive.
>
> Run both, hypothesis board only, or neither?

Rules for writing it: name the number from this dataset, not a generality; give the benefit in
the scientist's terms, not the module's; give the cost; offer a cheaper option every time.

## CLI Reference

```bash
python scripts/build_run_plan.py <input_dir> --profile standard --output <run_dir>
python scripts/build_run_plan.py <input_dir> --profile lean --yes       # no question, cheapest
python scripts/build_run_plan.py <input_dir> --explain                  # print the variables only
```

## Demo

```bash
python ../discovery-contract/scripts/make_demo.py /tmp/ddemo --assay bulk_rnaseq
python scripts/build_run_plan.py /tmp/ddemo/input --profile standard --output /tmp/ddemo/run
```

Expected: a run plan that enables the harvest and the hypothesis board, declines
transformative potential (the demo study has one disease term but no rivals yet), and prints
the question it would have asked.

## Algorithm / Methodology

The gate variables are deliberately computable without a model:

| variable | from | used by |
|---|---|---|
| `n_sig_total`, `n_sig_per_contrast` | contrasts.tsv | all |
| `groups_with_signal` | contrasts.tsv | harvest, CELLxGENE |
| `unexplained_variance` | latent.tsv vs samples.tsv, one linear model per component | harvest, hypothesis board |
| `n_design_factors`, `n_subjects` | samples.tsv | test design |
| `disease_terms`, `trait_terms`, `tissue_terms` | study.yaml | transformative potential, GWAS, GTEx |
| `perturbation_kind` | study.yaml | mechanism model, perturbation sandbox |
| `hypotheses_with_unresolved_rivals` | hypothesis board output, when it has run | transformative potential |

Rules are plain comparisons, so the whole evaluation costs no tokens at all.

## Output Structure

```
discovery/run/
  run_plan.yaml            # module -> run | skip, with the reason and the estimate
  cost_ledger.json         # every gate asked, the answer, the estimate, the actual
  gate_variables.json      # the measured variables, for the methods chapter
  report.md
```

## Dependencies

python >= 3.10, pandas, pyyaml. In the house container venv.

## House rules respected

- The run plan and the ledger are written under the analysis module, project-relative.
- Chapter 11 of the book renders the ledger, so what was skipped is visible to the scientist
  rather than invisible.
- No step that costs real money or time runs before the analyst answers.

## Gotchas

- Do not ask twice for the same module in one run; the ledger is the memory.
- An estimate is an estimate. Record the actual alongside it so the estimates improve.
- A declined module must leave a visible, honest gap in the book, never a silently empty
  chapter.

## Safety

- Asks before spending, never after.
- Never raises a profile on its own. If evidence appears mid-run that would justify an
  expensive module, it records the suggestion for the next run rather than escalating.
- No network access.

## Agent Boundary

The agent may compute variables, propose a profile and ask. It may **not** run a gated module
without a recorded answer from the analyst, and may not infer consent from an earlier run or
from another project.

## Integration

**Chaining partners**: `discovery-main-create-discovery-report` (calls this first), every
gated analysis module (ships the `gate:` block), `discovery-abandoned-path-ledger` (records
declined steps as paths not taken).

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

## Cost and the gate

Very low, and never gated itself: the gate variables are plain statistics, computed in code.
This module is the only one allowed to ask about cost, and it asks once per run.

## Citations

- van der Schaar, M. Nature **660**, 643-645 (2026).
