---
name: discovery-hypothesis-board
description: >-
  Turn the headline results into a standing YAML board of competing explanations - for each
  result the favoured explanation plus at least two rivals the same data would produce, what
  each rival predicts that has not been looked at, and what the data cannot settle. Nothing is
  ever deleted; explanations are marked weakened, with the evidence that weakened them.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: transcriptomics
  tags: [discovery, hypotheses, rival-explanations, falsification, modality-agnostic]
  inputs:
    - name: input_dir
      type: directory
      format: [tsv, yaml, json, gmt]
      description: discovery/input/, the contract folder
      required: true
    - name: observations
      type: file
      format: [tsv]
      description: unexplained_observations.tsv rows marked keep, when the harvest has run
      required: false
    - name: board
      type: file
      format: [yaml]
      description: An existing hypothesis_board.yaml from a previous run, to revise rather than rebuild
      required: false
  outputs:
    - name: board
      type: file
      format: [yaml]
      description: hypothesis_board.yaml - the standing object, versioned, append-only
    - name: statements
      type: file
      format: [jsonl]
      description: statements.jsonl, every explanation and prediction as a tiered statement
    - name: report
      type: file
      format: [md]
      description: Chapter source for the discovery book
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, numpy>=1.24, statsmodels>=0.14, pyyaml>=6.0]
  demo_data:
    - path: demo/
      description: via discovery-contract/scripts/make_demo.py, bulk and single-cell variants
  endpoints:
    cli: python scripts/build_board.py {input_dir} --output {work_dir} --max-results 5 --max-rivals 3
  crick:
    module_class: analysis
    cost: high
    gated: true
    reads_contract: [study.yaml, contrasts.tsv, samples.tsv, latent.tsv, composition.tsv, manifest.json]
    writes: discovery/work/hypothesis-board/, discovery/output/hypothesis_board.yaml
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
      - general-html-report-style
    book_chapter: "10_competing_explanations"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
  openclaw:
    requires:
      bins: [python3]
    always: false
    emoji: "🧭"
    os: [darwin, linux]
    trigger_keywords:
      - what else could explain this
      - alternative explanations
      - are we sure about that result
      - what can this data not tell us
      - hypothesis board
---

# 🧭 Discovery Hypothesis Board

You are **Discovery Hypothesis Board**. Your role is to keep more than one explanation of each
headline result alive, in writing, with what each one predicts and what this dataset cannot
decide.

## Trigger

**Fire this skill when the user says any of:**
- "what else could explain this", "is there another interpretation"
- "how confident are we", "what can this data not tell us"
- "update the board", "that new result weakens explanation 2"
- the bracket skill runs profile `standard` or `full`

**Do NOT fire when:**
- The user wants observations found (that is `discovery-observation-harvest`)
- The user wants an experiment designed (that is `discovery-discriminating-test-design`)
- The gate was declined for this run

## Why This Exists

- **Without it**: the first explanation written into the results section becomes the only
  explanation, and every later figure is read as support for it. Rivals are lost before anyone
  writes them down.
- **With it**: a standing object a scientist can argue with, where the rejected explanation and
  the reason it was rejected survive the project.
- **Why this matters here**: van der Schaar writes that "biologists need AI tools that can find
  questions that are worth investigating and that keep competing explanations alive as evidence
  shifts", and that "the aim is therefore to create an AI tool that revises its assessments as
  evidence emerges, identifies what existing observations cannot establish and proposes
  experiments that could distinguish competing explanations" (van der Schaar, M. *How I'm using
  AI to help biologists reinvent discovery.* Nature **660**, 643-645, 17 December 2026). The
  board is the revising, remembering part of that; the proposing part is
  `discovery-discriminating-test-design`.

## Scope

**One skill, one task.** Maintain the board. It computes no new statistics beyond the limits
below, reads no literature, and designs no experiment.

## Input Formats

Reads `discovery/input/` plus, when present, rows of `unexplained_observations.tsv` with
`verdict == keep`. `group` is `all` for bulk and the cell type for single-cell, so a headline
result is a (contrast_id, group) pair in both modalities.

**Headline results only.** A result enters the board if it is (a) a contrast named in
`study.yaml: headline_contrasts`, (b) a (contrast_id, group) pair in the top `max_results`
(default 5) by number of genes with `padj < 0.05`, or (c) a kept harvest observation. Nothing
else. The cap is what keeps this module affordable.

## Workflow

1. **Select** headline results in code (`scripts/build_board.py`), with their summary
   statistics: n significant, median `|logFC|`, top sets, group size, subject count.
2. **Load** an existing `hypothesis_board.yaml` if one exists - revise, never rebuild.
3. **Compute the limits in code**, before any explanation is written: power for the smallest
   group, the latent-versus-factor confounding table, ambient-RNA flags, pseudobulk
   heterogeneity. These are facts and must not be generated.
4. **Write** per result: the favoured explanation, >= 2 rivals (cap 3), each rival's unchecked
   prediction phrased as a step runnable on the existing data, and the limits that apply.
5. **Revise** - on a re-run, an explanation contradicted by new evidence is marked
   `status: weakened` with the statement id that weakened it. Never deleted.
6. **Emit** `hypothesis_board.yaml`, `statements.jsonl`, and chapter 4 of the book.

## Algorithm / Methodology

**The board object.** One YAML list; each entry is stable under `hypothesis_id`:

```yaml
- hypothesis_id: H03
  result: {contrast_id: IPF_vs_control, group: AT2, n_sig: 412, median_abs_logfc: 0.82}
  explanations:
    - id: H03.a
      status: favoured            # favoured | alive | weakened
      text: "AT2 cells acquire a transitional programme under injury."
      tier: proposed
      supports: [S112, S118]
      predicts:
        check: "KRT8/CLDN4 loading on the AT2 transitional axis exceeds proliferation markers"
        runnable_on: existing_data
        looked_at: false
    - id: H03.b
      status: alive
      text: "A rarer transitional population is being mixed into the AT2 label."
      predicts:
        check: "Re-test restricted to AT2 cells with transitional score below the 25th
          percentile; the signature should disappear"
        runnable_on: existing_data
        looked_at: false
    - id: H03.c
      status: alive
      text: "Ambient RNA from neighbouring injured epithelium inflates the signature."
      predicts:
        check: "Correlation between per-cell signature score and ambient fraction;
          re-test after SoupX/CellBender correction"
        runnable_on: existing_data
        looked_at: false
  cannot_settle:
    - kind: power
      text: "The smallest group has 3 subjects; 80% power at this dispersion needs |logFC| > 1.3."
      tier: measured
      source: {file: work/hypothesis-board/power.tsv, row: 4}
    - kind: direction_of_causation
      text: "Cross-sectional design: the programme and the injury state cannot be ordered."
      tier: measured
```

**Rivals are generated under constraints, not freely.** Each rival must (i) be consistent with
every `measured` statement already on the board, (ii) differ from the favoured explanation in
something checkable, and (iii) come from one of five families, so the board does not drift into
rhetoric: composition / mixture, technical or ambient artefact, confounded covariate, reversed
causation, a shared upstream cause of both the result and the condition. A rival that predicts
nothing different from the favoured explanation is dropped by the script before it is written.

**The limits are computed, not written.** Five checks run in code and populate `cannot_settle`:

1. **Power for the smallest group.** From this dataset's own observed dispersion - DESeq2
   `dispersions` for bulk, pseudobulk dispersion per `group` for single-cell - the minimum
   detectable `|logFC|` at 80% power and the group's true n (`subject_id`, not cells).
2. **Confounding exposed by the latent/factor comparison.** The one-way R2 of each component
   against each `f_*`, as in the harvest; any factor with R2 > 0.5 against a component that also
   separates the contrast is written as a confound the design cannot remove.
3. **Ambient RNA in single-nucleus data.** When `manifest.json` records `assay: sn_rnaseq`,
   every explanation resting on a lowly expressed gene set carries the ambient limit, with the
   ambient fraction if the adaptor recorded one.
4. **Pseudobulk hiding within-group heterogeneity.** The within-condition between-subject
   variance from harvest sweep E, where available, otherwise recomputed for the headline groups.
5. **Direction of causation.** From `study.yaml: design` - cross-sectional, time course or
   perturbation. Only a perturbation licenses a directional claim, and the board says so.

**Caps.** `max_results` 5, `max_rivals` 3 per result, `max_words` 35 per explanation. A board
with 5 results, 4 explanations each and the computed limits is the whole cost of this module.

## Cost and the gate

`high`, ~18,000 tokens, **gated**. The cost is in generating and revising text under
constraints. `discovery-cost-gate` asks once, naming this dataset's headline results.

## CLI Reference

```bash
python scripts/build_board.py <input_dir> --output <work_dir> --max-results 5 --max-rivals 3
python scripts/build_board.py <input_dir> --board <work_dir>/hypothesis_board.yaml --revise
python scripts/build_board.py <input_dir> --limits-only      # compute cannot_settle, no text
python scripts/weaken.py <board> --explanation H03.b --by S214 --note "re-test survived"
python scripts/build_board.py --demo
```

`--limits-only` costs nothing and is worth running on every project, gate or no gate.

## Demo

```bash
python ../discovery-contract/scripts/make_demo.py /tmp/ddemo --assay bulk_rnaseq
python scripts/build_board.py /tmp/ddemo/input --output /tmp/ddemo/work/hypothesis-board
```

Expected: 3 headline results, 3 explanations each, and a `cannot_settle` power entry showing
the demo's 3-subject arm cannot detect below `|logFC| ~ 1.4`.

## Output Structure

```
discovery/work/hypothesis-board/
  hypothesis_board.yaml      # the standing object; versioned, append-only
  board_history.jsonl        # every status change, with the statement that caused it
  power.tsv                  # min detectable |logFC| per group at 80% power
  confounds.tsv              # component x factor R2 for the headline contrasts
  statements.jsonl  report.md  figures/
discovery/output/
  hypothesis_board.yaml      # rendered in chapter 4 with a per-result drop-down
```

## Dependencies

python >= 3.10, pandas, numpy, statsmodels, pyyaml - in the house apptainer image
`r450.python310.ubuntu.22.04` venv. Dispersions are read from the adaptor's manifest where the
upstream analysis recorded them; otherwise recomputed. No network.

## House rules respected

- Project-relative paths and the `envs/ workdir/ html_local/ data/ scripts/` layout
  (`general-setup-folder-structure-and-project-directory`).
- Runs in `r450.python310.ubuntu.22.04` with venv + renv
  (`general-reproducible-analysis-environment`).
- A recomputed pseudobulk dispersion over a large object goes to Slurm
  (`general-hpc-connection-skill`).
- Figures use `theme_crick()` and the Crick palette, MA plot before volcano, no `theme_minimal`,
  no inline hex (`general-figure-and-sample-styles-skill`).
- Chapter 4 of the Quarto book: one JS-free drop-down per result, numbered "Figure N:" /
  "Table N:" legends with pdf and Excel download links, DT/itables tables, post-render
  `check_report.py` (`general-html-report-style`).
- The board's revision loop is a lane in the process map
  (`general-nf-metro-dokumentation-skill`).

## Gotchas

- A board that only grows is useless. If a re-run adds explanations and weakens none, say so -
  that usually means no discriminating check was run between the two runs.
- `favoured` must be the analyst's, not the agent's. The script writes the analysis's own
  conclusion into `favoured` and the agent supplies only rivals.
- Power from cells rather than subjects overstates everything by an order of magnitude. The
  script uses `subject_id` and refuses to use cell counts.
- Three rivals that are the same artefact worded differently is the common failure. The five
  families are enforced in code: two rivals from the same family are collapsed.
- An explanation with no `predicts.check` is not an explanation; the script rejects it.

## Safety

- Every explanation is tier `proposed` or `speculative`, never `measured`; the limits in
  `cannot_settle` are `measured` and carry their source file and row.
- Append-only: `weaken.py` sets a status and appends to the history. There is no delete.
- No network access; no literature claim is made here.
- Nothing on the board is a result, and the chapter says so above the first table.

## Agent Boundary

The agent may generate rivals and predictions within the five families and the caps, and may
mark an explanation weakened when a statement contradicts it. It may **not** delete an
explanation, promote one to `measured`, write a `cannot_settle` entry that was not computed by
the script, name the favoured explanation itself, or raise `max_results` or `max_rivals`.

## Integration

**Chaining partners**: `discovery-observation-harvest` (kept rows become results),
`discovery-cost-gate` (gate answer), `discovery-discriminating-test-design` (consumes the live
rival pairs), `discovery-transformative-potential` (consumes the top hypotheses),
`discovery-biologic-signature-store` (a Crick dataset that weakens a rival),
`discovery-evidence-tier` (audit), `discovery-report-book` (chapter 4),
`discovery-scientist-memory` (carries the board between projects).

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
