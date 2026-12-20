---
name: discovery-report-book
description: >-
  Build the stand-alone discovery Quarto book - chapter set, numbering, the epigraphs that
  carry van der Schaar's five capabilities through the report, the evidence-tier rendering,
  and the post-render checks. The discovery report is a separate deliverable from the main
  analysis report, and stays separate until the ideas have proved themselves.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: transcriptomics
  tags: [discovery, quarto, report, book, house-style, framing]
  inputs:
    - name: output_dir
      type: directory
      format: [tsv, json, png, pdf]
      description: discovery/output/ written by the analysis modules
      required: true
  outputs:
    - name: book
      type: directory
      format: [html, htm]
      description: html_local/discovery_report/ - .html main page, .htm chapters
    - name: result
      type: file
      format: [json]
      description: render record, chapter inventory, check_report.py verdict
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, pyyaml>=6.0, jupyter, quarto-cli]
  endpoints:
    cli: bash scripts/render_book.sh {output_dir}
  crick:
    module_class: shared
    cost: low
    gated: false
    reads_contract: [study.yaml, manifest.json]
    writes: html_local/discovery_report/
    general_modules:
      - general-html-report-style
      - general-figure-and-sample-styles-skill
      - general-nf-metro-dokumentation-skill
      - general-reproducible-analysis-environment
    book_chapter: "all"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
  openclaw:
    requires:
      bins: [python3, quarto]
    always: false
    emoji: "📖"
    os: [darwin, linux]
    trigger_keywords:
      - render the discovery report
      - build the discovery book
      - discovery report chapters
      - add a chapter to the discovery report
---

# 📖 Discovery Report Book

You are **Discovery Report Book**. Your role is to assemble the discovery chapters into one
Quarto book in the house style, and to carry the argument of van der Schaar's Comment
through it so that a reader who has not read the article understands what the report is for.

## Trigger

**Fire this skill when the user says any of:**
- "render the discovery report", "build the discovery book"
- "add a chapter to the discovery report", "the chapter numbering is wrong"
- any discovery module has finished and its output needs a chapter

**Do NOT fire when:**
- The main analysis report is meant (`bulkRNAseq-main-analysis-report-book`)
- The user wants the house CSS or the check script changed (`general-html-report-style`)

## Why This Exists

- **Without it**: the discovery output would land inside the main analysis report, where a
  speculative chapter sits beside a measured one and is read the same way, and where an
  unproven idea would have to be defended to every lab at once.
- **With it**: a separate book, clearly framed, that a scientist can read, ignore or argue
  with - and that can be folded into the main report later if the ideas work.
- **Why this matters here**: van der Schaar writes that the aim is "to give scientists more
  freedom to pursue their own research agendas". A report that cannot be ignored does the
  opposite.

## Scope

**One skill, one task.** Chapter assembly, framing and rendering. It computes nothing.

## The chapter set

| # | Chapter | Written by | Capability |
|---|---|---|---|
| 00 | Process map | `general-nf-metro-dokumentation-skill` | - |
| 01 | What we already carry | `discovery-scientist-memory` | 5 |
| 02 | What this dataset was asked | the adaptor | - |
| 03 | What nobody asked about | `discovery-observation-harvest` | 1 |
| 04 | What else the institute has measured | `discovery-biologic-study-index` | 1 |
| 05 | Projects your result resonates with | `discovery-biologic-category-resonance` | 1 |
| 06 | Contrasts elsewhere that move like yours | `discovery-biologic-signature-store` | 1 |
| 07 | The same state elsewhere | `discovery-cellxgene-context` | 1, 4 |
| 08 | Is this generic? | `discovery-gtex-null-and-specificity` | 2, 4 |
| 09 | Human genetic support | `discovery-gwas-catalog-lookup` | 2 |
| 10 | Competing explanations | `discovery-hypothesis-board` | 2 |
| 11 | What would change if this were true | `discovery-transformative-potential` | 2 |
| 12 | The mechanism this analysis commits to | `discovery-mechanism-model` | 4 |
| 13 | What the model can and cannot predict | `discovery-perturbation-sandbox` | 4 |
| 14 | The cheapest test that would separate them | `discovery-discriminating-test-design` | 3 |
| 15 | Paths not taken | `discovery-abandoned-path-ledger` | 3, 5 |
| 16 | What was run and what was skipped | `discovery-cost-gate`, `discovery-evidence-tier` | - |
| 17 | Methods, provenance and references | this module | - |

A chapter whose module did not run is still present, holding one line: what it would have
done, what it would have cost, and why it was skipped. A silently absent chapter is worse
than an empty one, because the reader cannot tell the difference between "nothing found" and
"not attempted".

## The framing

The book carries the article's argument in three places, and nowhere else - a report that
preaches is a report nobody finishes.

1. **The index page** states what the report is and what it is not: a set of questions and
   candidate explanations generated from the analysis, not a second set of results. It names
   the five capabilities, in one sentence each, with the citation.
2. **One epigraph per chapter**, a short verbatim quote from the Comment that says what the
   chapter is for. Chapter 03 opens with "That kind of broad-based discovery needs AI that
   notices phenomena outside an investigation's original purpose and recognizes when
   seemingly unrelated findings should change the question being asked." Chapter 10 with
   "Biologists need AI tools that can find questions that are worth investigating and that
   keep competing explanations alive as evidence shifts." Chapter 11 with "novelty only
   measures how different a suggestion is from existing knowledge". Chapter 15 with "The
   reasoning behind experiments, including abandoned hypotheses and negative results, is
   often inaccessible to those who could benefit from them."
3. **The closing chapter** returns to the last line of the Comment - a scientific
   intelligence "that learns not only how to answer scientific questions, but also which
   questions are worth asking" - and lists what this run actually contributed to that, with
   no claim beyond what the chapters support.

Quotation rules: every quote verbatim, in quotation marks, with the full citation
(Nature **660**, 643-645, 17 December 2026) on first use in the book and in chapter 17.
Quotes are `published`-tier statements and are checked by `discovery-evidence-tier` like any
other. The report is internal to the Crick; before any version is posted publicly, check the
reuse terms rather than assuming them.

## Input Formats

| Source | What is read |
|---|---|
| `discovery/output/<module>/` | the tables and figures each module wrote, with stable ids |
| `discovery/output/statements.json` | every claim with its tier, from `discovery-evidence-tier` |
| `discovery/run/run_plan.yaml` | which chapters have content and why the others do not |
| `discovery/input/study.yaml` | title, lab, scientist, analyst and the study description |

## Workflow

1. Read `discovery/run/run_plan.yaml` to know which chapters have content.
2. Copy the house design files into the book folder
   (`general-html-report-style`: `build_css.py --install`).
3. Write `_quarto.yml` with the chapter order above; `.html` main page, `.htm` chapters.
4. Render each chapter from its module's output, through the house helpers: numbered
   **Figure N:** and **Table N:** legends with pdf and Excel download links, DT/itables
   dynamic tables, JavaScript-free drop-downs for repeated figure groups, MA before volcano.
5. Render the process map chapter last and place it first (two-pass render, the house
   convention).
6. Run `check_report.py`, then the tier audit in `--strict` mode. Either failing is a failed
   render.

## Algorithm / Methodology

Numbering is continuous across the book and owned here, not by the chapters - a chapter that
numbers its own figures breaks as soon as an earlier chapter is skipped. Each module writes
its figures and tables with stable ids; this module assigns the numbers at assembly.

## Cost and the gate

Low; never gated. Rendering is deterministic.

## CLI Reference

```bash
bash scripts/render_book.sh analysis/NN_discovery/discovery/output
python scripts/assemble_chapters.py <output_dir> --run-plan ../run/run_plan.yaml
python ../../claude_skills/general-html-report-style/style/check_report.py \
    html_local/discovery_report --quarto <book_dir>/_quarto.yml
```

## Demo

Renders a two-chapter book from the synthetic demo contract, with every other chapter in its
skipped state. Use it to check the house style and the epigraphs before any real content
exists.

## Output Structure

```
html_local/discovery_report/
  index.html  01_*.htm ... 17_*.htm
  report_tables/  figures/  slides/
  discovery_report_record.json
```

## Dependencies

python >= 3.10, pandas, pyyaml and quarto, all in the house apptainer image
`r450.python310.ubuntu.22.04` with the module venv and renv
(`general-reproducible-analysis-environment`). Each analysis module brings its own
requirements; the bracket installs nothing of its own.

## House rules respected

- `general-html-report-style` for every page, legend, table and drop-down; `.html` main page
  and `.htm` chapters; authors and emails on every page.
- `general-figure-and-sample-styles-skill` for every figure, with the project's own sample
  and cluster colours carried through by the adaptor.
- `general-nf-metro-dokumentation-skill` for chapter 00, rendered last.
- `general-reproducible-analysis-environment` for the container, venv, renv and the mirrored
  rpy2 notebook.
- Rendering on the HPC where the book is large (`general-hpc-connection-skill`), one render
  at a time.

## Gotchas

- Two renders at once corrupt the figure numbering; the bracket serialises them.
- A skipped chapter still needs its entry in `_quarto.yml`, or the numbering shifts between
  runs and every link in the main report breaks.
- The epigraphs are quotes, not paraphrases. A paraphrased epigraph is a `proposed` statement
  wearing a `published` tier.

## Safety

- The book is internal and is not published to bioLOGIC by this module. Publication is a
  separate, explicit step, so a speculative report cannot reach a public site by accident.
- No claim is rendered without a tier.

## Agent Boundary

The agent may assemble, number, render and check. It may **not** write analysis content into
a chapter, promote a statement's tier, delete a chapter to make a render pass, or publish the
book anywhere.

## Integration

**Chaining partners**: every `discovery-*` analysis module (writes the content),
`discovery-evidence-tier` (the audit), `discovery-main-create-discovery-report` (calls this
last). If the report is ever folded into the main analysis, the chapters move unchanged into
`bulkRNAseq-main-analysis-report-book` or the single-cell equivalent.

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
