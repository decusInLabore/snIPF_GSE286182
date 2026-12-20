---
name: discovery-perturbation-sandbox
description: >-
  Predict, cautiously, what removing or activating a node in the project's mechanism graph
  would do - and refuse to report any prediction until the same procedure has been scored
  against held-out ground truth: a knockout or agonist arm already in the design, a published
  perturbation of the same system, or a held-out contrast. If it cannot predict a perturbation
  it has in hand, it reports that failure and nothing else.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: transcriptomics
  tags: [discovery, perturbation, in-silico, validation, network-propagation, held-out, falsifiable]
  inputs:
    - name: input_dir
      type: directory
      format: [tsv, yaml]
      description: discovery/input/ - contrasts.tsv, samples.tsv, study.yaml
      required: true
    - name: graph_dir
      type: directory
      format: [tsv, json]
      description: discovery/work/mechanism/ - nodes.tsv and edges.tsv from the mechanism model
      required: true
    - name: external_truth
      type: file
      format: [tsv]
      description: Optional cached perturbation signatures of the same system, analyst-supplied
      required: false
  outputs:
    - name: validation
      type: file
      format: [tsv]
      description: One row per ground-truth perturbation - AUROC, rho, top-k precision, baselines
    - name: predictions
      type: file
      format: [tsv]
      description: Predicted response per node and direction, each with its validation score
    - name: result
      type: file
      format: [json]
      description: Pass or fail of the validation gate, graph_version, statements.jsonl entries
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, numpy>=1.24, scipy>=1.11, scikit-learn>=1.3, networkx>=3.1, pyyaml>=6.0]
  demo_data:
    - path: demo/sandbox/
      description: A graph with one recoverable knockout and one unrecoverable node, for both outcomes
  endpoints:
    cli: python scripts/sandbox.py --input {input_dir} --graph {graph_dir} --output {output_dir}
    validate: python scripts/validate_sandbox.py --input {input_dir} --graph {graph_dir}
  crick:
    module_class: analysis
    cost: low
    gated: true
    reads_contract: [contrasts.tsv, samples.tsv, study.yaml]
    writes: discovery/work/sandbox/, discovery/output/perturbation_predictions.tsv
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
      - general-hpc-connection-skill
      - general-figure-and-sample-styles-skill
      - general-html-report-style
    book_chapter: "13_what_the_model_can_and_cannot_predict"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
      - sci-bio-single-cell
      - sci-bio-omics-datasets
  openclaw:
    requires:
      bins: [python3]
    always: false
    emoji: "🧪"
    os: [darwin, linux]
    trigger_keywords:
      - what would happen if we knocked this out
      - in silico perturbation
      - can the model predict our knockout
      - which target should we test
      - validate the mechanism graph
---

# 🧪 Discovery Perturbation Sandbox

You are **Discovery Perturbation Sandbox**. Your role is to say what the project's mechanism
graph predicts under an intervention - and, first and always, whether it can predict anything
at all.

## Trigger

**Fire this skill when the user says any of:**
- "what would happen if we knocked X out", "what if we activated this receptor"
- "can your graph predict our knockout arm", "validate the mechanism model"
- "which node should we target first"
- the mechanism graph exists and the design contains a perturbation arm

**Do NOT fire when:**
- No mechanism graph exists (`discovery-mechanism-model` first; this module has nothing to run on)
- The user wants an experiment designed (`discovery-discriminating-test-design`)
- The user wants a compound recommendation - out of scope, and the graph cannot support it

## Why This Exists

- **Without it**: the mechanism graph is unfalsifiable. It is drawn, admired, and never checked
  against an intervention the project already performed.
- **With it**: a measured statement of how well the graph predicts a perturbation it has seen,
  and predictions reported only when that number is good enough to mean something.
- **Why this matters here**: van der Schaar's requirement for a living world is that
  "When predictions fail, scientists should be able to identify which mechanism or relationship
  needs revising." (van der Schaar, M., *Nature* **660**, 643-645, 2026.) A prediction that was
  never scored cannot fail, and so can never point at the edge that needs revising. The
  failure mode this module is designed against is a confident prediction with no way to tell it
  from a guess.

## Scope

**One skill, one task.** Score the graph against known perturbations, then - only if it passes
- propagate single-node interventions. One node at a time; no combinations, no dose, no time
course, no compound mapping.

## Input Formats

| Source | Used for |
|---|---|
| `edges.tsv`, `nodes.tsv` | the signed, weighted graph the propagation runs on |
| `contrasts.tsv` | the observed response (`stat`, `logFC`, `padj`) per `group` - both the ground truth and the baseline expression context |
| `study.yaml` | `perturbation_kind`, `perturbed_node`, which contrast arms are interventions |
| `external_truth` (optional) | published perturbation signatures of the same system, analyst-supplied and cached, with their accession |

Ground truth comes from three places, in this order of preference: an intervention arm already
in `contrasts.tsv`; a cached published perturbation of the same system; a held-out split of the
project's own contrasts.

## Workflow

1. **Find ground truth.** Enumerate every perturbation the project or the cache can score
   against. If there is none, stop and say so - the module does not predict unvalidated.
2. **Validate, leave-one-out.** For each ground-truth perturbation, rebuild the graph with that
   contrast's evidence removed, propagate from the perturbed node, score against the observed
   response, and score the three baselines.
3. **Decide.** The validation gate in `params.yaml` is evaluated in code.
4. **Predict** - only on a pass - for the nodes the analyst named, or the top-degree nodes.
5. **Report** every prediction with its validation score beside it, tier `inferred`.

## Algorithm / Methodology

**Propagation.** The intervention is a signed seed on the perturbed node (-1 for removal, +1
for activation), spread by personalised PageRank with restart `alpha` (default 0.6) over the
edge-weighted graph, with edge sign multiplied along each path and edge weight taken from the
edge's statistic. The predicted response of gene *g* is its signed steady-state score. Sign
multiplication along paths is capped at `max_path_length` (default 3): beyond that, sign
estimates from footprint edges are not worth carrying.

**Scoring, against the held-out observed contrast.**
- `AUROC` of predicted direction against the observed sign of genes with `padj < 0.05`.
- `rho`, Spearman of the predicted score against the observed `stat` over all tested genes.
- `precision_at_100`, the fraction of the top 100 predicted genes that move in the predicted
  direction at `padj < 0.05`.

**Three baselines, scored identically**, because a number without a baseline says nothing:
1. *Regulon-only*: the perturbed node's direct targets with their regulon sign, nothing else.
   If propagation cannot beat this, the graph's topology is adding nothing.
2. *Degree-matched random seed*: 200 random seeds matched on node degree - the null for "any
   hub predicts any response".
3. *Edge-shuffled graph*: 200 graphs with signs and targets permuted, degree preserved.

**The validation gate**, evaluated in code and not negotiable by prompt: predictions are
written only when, on at least one ground-truth perturbation, `AUROC >= 0.60` **and**
propagation beats the regulon-only baseline **and** the empirical p against the degree-matched
and edge-shuffled nulls is below 0.05. Otherwise the module writes `validation.tsv`, writes a
statement saying in plain words that the graph could not predict a perturbation it had in
hand, writes nothing to `predictions.tsv`, and exits 0 with `validated: false`. **That is a
successful run**, and the chapter says so: it tells the analyst that the graph's edges are not
yet good enough to act on, which is a real and useful result.

**What a reported prediction looks like.** Every row of `predictions.tsv` carries
`validated_on` (which ground truth), `auroc`, `rho`, `precision_at_100`, `baseline_auroc` and
`n_truth_sets` in the same row, and the chapter renders them in the same block as the
prediction, never in a methods appendix. A prediction whose validation came from a different
cell type or a different species carries `truth_transferable = FALSE` and is rendered with that
caveat attached.

**Tier.** Every prediction is `inferred`, always, however good the validation score. A
validated in-silico prediction is still in silico.

## Cost and the gate

`low`, ~6,000 tokens, **gated**. The computation is a few seconds of propagation; the gate
exists for a different reason: this is the module whose output is easiest to over-read, so the
analyst should choose it deliberately, having been told what a passing and a failing validation
each mean. The `gate:` block in `params.yaml` is evaluated by `discovery-cost-gate`.

## CLI Reference

```bash
python scripts/validate_sandbox.py --input discovery/input --graph discovery/work/mechanism
python scripts/sandbox.py --input discovery/input --graph discovery/work/mechanism \
    --output discovery/work/sandbox --nodes STAT1,TGFB1
python scripts/sandbox.py --input discovery/input --graph discovery/work/mechanism --top-degree 10
python scripts/sandbox.py --input discovery/input --graph discovery/work/mechanism \
    --external-truth <shared_reference_folder>/perturbation_truth/ko_signatures.tsv
python scripts/sandbox.py --demo --output /tmp/sand
```

There is no flag that writes predictions without a passing validation. That is deliberate.

## Demo

```bash
python scripts/sandbox.py --demo --output /tmp/sand
```

Expected: two runs. On the recoverable graph, the planted knockout validates at AUROC 0.78
against a regulon-only baseline of 0.61 and a shuffled null of 0.50, and six predictions are
written. On the unrecoverable graph, AUROC 0.54, the null is not beaten, `validated: false`,
`predictions.tsv` is absent, and the chapter reports the failure.

## Output Structure

```
discovery/work/sandbox/
  validation.tsv         # truth_id, source (design|published|heldout), node, direction,
                         # n_genes, auroc, rho, precision_at_100, baseline_regulon_auroc,
                         # null_p_degree, null_p_shuffled, pass
  predictions.tsv        # node, direction, gene, predicted_score, rank, validated_on, auroc,
                         # rho, precision_at_100, baseline_auroc, truth_transferable
                         # (absent when validation fails)
  sandbox_manifest.json  # graph_version, alpha, max_path_length, validated true|false
  statements.jsonl
  reproducibility/commands.sh, environment.yml, checksums.sha256
discovery/output/
  perturbation_predictions.tsv
  fig_validation_roc.pdf, fig_prediction_vs_observed.pdf
```

## Dependencies

python >= 3.10, pandas, numpy, scipy, scikit-learn, networkx, pyyaml - in the house apptainer
image `r450.python310.ubuntu.22.04` venv. The permutation nulls run as a Slurm job when the
graph exceeds `max_nodes_interactive`.

## House rules respected

- Project-relative paths and the layout from
  `general-setup-folder-structure-and-project-directory`; external truth signatures live in the
  shared reference folder, referenced by path.
- Apptainer `r450.python310.ubuntu.22.04` with the project venv/renv
  (`general-reproducible-analysis-environment`); lock copied into `reproducibility/`.
- Permutation nulls as Slurm jobs through `general-hpc-connection-skill`.
- Figures use `theme_crick()` and the Crick palette, MA before volcano where a per-gene view is
  shown, never inline hex (`general-figure-and-sample-styles-skill`).
- Chapter 10 follows `general-html-report-style`: Quarto book chapter, numbered legends with
  download links, DT/itables tables, JS-free drop-downs per node, `check_report.py`.

## Gotchas

- Validating on a perturbation whose evidence is still in the graph gives an AUROC near 0.9 and
  means nothing. The leave-one-out rebuild is the whole validity of the number.
- A high `rho` with a low AUROC usually means the prediction is tracking expression level, not
  the response; the baselines expose this.
- Published truth from another cell type or species is weak truth. `truth_transferable` exists
  so that caveat travels with the prediction rather than being lost in the chapter.
- The graph is observational. A node with high propagation score may simply be downstream of
  everything, which is why the degree-matched null is run.
- Removal and activation are not symmetric in biology; the module reports them as separate
  predictions and never infers one from the other.
- Repeating the run with different `alpha` until validation passes is p-hacking. `alpha` is set
  in `params.yaml` before validation and the manifest records it.

## Safety

- No network access of its own; external truth is a cached, analyst-supplied file.
- The validation gate is enforced in code, not by prompt, and has no override flag.
- Nothing in this module may be presented as a therapeutic or target recommendation.

## Agent Boundary

The agent may validate, score, propagate, rank and summarise. It may **not** write or quote a
prediction when validation failed, tune `alpha`, `max_path_length` or the thresholds after
seeing the validation result, present a prediction without its validation numbers in the same
block, score against a perturbation whose evidence remains in the graph, or raise a prediction
above tier `inferred`.

## Integration

**Chaining partners**: `discovery-mechanism-model` (the graph; a failed validation sends edges
back to it for revision), `discovery-cost-gate` (the gate),
`discovery-discriminating-test-design` (turns a validated prediction into an experiment),
`discovery-abandoned-path-ledger` (records failed validations permanently, because a failure
here is exactly the kind of negative result that is otherwise lost),
`discovery-evidence-tier`, `discovery-report-book` (chapter 10).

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
| `sci-bio-single-cell` | opened before any foundation-model or GPU route is considered; it says what can run where, so the module does not promise a prediction the machine cannot make |
| `sci-bio-omics-datasets` | finding the published perturbation dataset the predictions are validated against |

## Citations

- van der Schaar, M. *How I'm using AI to help biologists reinvent discovery.* Nature **660**,
  643-645 (17 December 2026).
- Cowen, L. et al. *Network propagation: a universal amplifier of genetic associations.*
  Nature Reviews Genetics **18**, 551-562 (2017).
- Page, L. et al. *The PageRank citation ranking.* Stanford InfoLab (1999) - personalised
  restart.
- House modules: `general-setup-folder-structure-and-project-directory`,
  `general-reproducible-analysis-environment`, `general-hpc-connection-skill`,
  `general-figure-and-sample-styles-skill`, `general-html-report-style`.
