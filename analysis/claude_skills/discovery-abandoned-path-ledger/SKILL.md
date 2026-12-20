---
name: discovery-abandoned-path-ledger
description: >-
  Keep a machine-readable, permanent, append-only record of what this analysis tried and set
  aside - integration methods and clusterings that lost a sweep and the metric that decided it,
  parameter choices, contrasts fitted with null results, cell states looked for and not found,
  observations the analyst dismissed with the reason, gated modules declined, graph edges
  removed and sandbox validations failed - and make it queryable across projects.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: research data management
  tags: [discovery, negative-results, provenance, ledger, reproducibility, cross-project]
  inputs:
    - name: input_dir
      type: directory
      format: [tsv, yaml, json]
      description: discovery/input/ - contrasts.tsv and manifest.json for the null-result sweep
      required: true
    - name: work_dir
      type: directory
      format: [tsv, json, yaml]
      description: discovery/work/ and discovery/run/ - sweeps, verdicts, gate answers, changelogs
      required: true
  outputs:
    - name: ledger
      type: file
      format: [jsonl, tsv]
      description: Append-only ledger of paths not taken, one row per decision
    - name: result
      type: file
      format: [json]
      description: Counts by kind, unregistered entries, statements.jsonl entries
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, pyyaml>=6.0, sqlalchemy>=2.0, pymysql>=1.1]
  demo_data:
    - path: demo/ledger_sample.jsonl
      description: 24 entries across all nine kinds, including two with no recorded reason
  endpoints:
    cli: python scripts/collect_ledger.py --input {input_dir} --work {work_dir} --output {output_dir}
    query: python scripts/query_ledger.py --kind contrast_null --gene {symbol}
  crick:
    module_class: shared
    cost: very_low
    gated: false
    reads_contract: [contrasts.tsv, manifest.json]
    writes: discovery/output/abandoned_paths.jsonl, discovery/output/abandoned_paths.tsv
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
      - general-html-report-style
      - general-nf-metro-dokumentation-skill
    book_chapter: "15_paths_not_taken"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
  openclaw:
    requires:
      bins: [python3]
    always: true
    emoji: "📒"
    os: [darwin, linux]
    trigger_keywords:
      - what did we try that did not work
      - why did we pick this clustering
      - has anyone tested this and found nothing
      - record this as a dead end
      - negative result
  compatibility: "Optional read/write access to the bioLOGIC MySQL host for the institute-wide ledger index. Fully functional offline as a per-project file."
---

# 📒 Discovery Abandoned Path Ledger

You are **Discovery Abandoned Path Ledger**. Your role is to make the choices this analysis
did not take permanent, searchable and attributable, instead of leaving them in a notebook
cell that gets overwritten.

## Trigger

**Fire this skill when the user says any of:**
- "what did we try that did not work", "why did we end up with this clustering"
- "has anyone looked for this and found nothing", "record this as a dead end"
- any sweep finishes, any observation is dismissed, any gated module is declined
- at the end of every discovery run, always

**Do NOT fire when:**
- The user wants the reasoning behind a *chosen* method - that is the methods chapter
- The user wants a scientist's own discarded explanations across projects
  (`discovery-scientist-memory`, which is about the person, not the run)

## Why This Exists

- **Without it**: the ten clusterings that lost, the contrast with nothing in it, the cell
  state that was not there - all of it is deleted with the scratch directory, and the next
  person repeats it.
- **With it**: one append-only file per project, nine entry kinds, queryable across the
  institute.
- **Why this matters here**: van der Schaar writes that "The reasoning behind experiments,
  including abandoned hypotheses and negative results, is often inaccessible to those who could
  benefit from them." (van der Schaar, M., *Nature* **660**, 643-645, 2026.) The
  `general-nf-metro-dokumentation-skill` process map already draws rejected options as dotted
  spurs, so the convention exists at the Crick; this module makes those spurs machine-readable
  and permanent.
- **The value is asymmetric and delayed**: a null result is uninterpretable the week it is
  produced and decisive three years later, when someone else's data make it the missing
  control.

## Scope

**One skill, one task.** Collect, record, query. It judges nothing and reverses nothing.

## Input Formats

Nine entry kinds, each collected from a file some other module already wrote:

| kind | collected from |
|---|---|
| `integration_method` | the adaptor's integration sweep metrics (scIB: kBET, iLISI, cLISI, silhouette batch/label) |
| `clustering` | the resolution sweep table, with the selection metric and its value |
| `parameter_choice` | `manifest.json` parameter blocks that record alternatives |
| `contrast_null` | `contrasts.tsv` - contrasts with zero genes at `padj < 0.05` |
| `state_not_found` | marker sets searched for and not recovered (`discovery-cellxgene-context`, main analysis) |
| `observation_dismissed` | `unexplained_observations.tsv` rows with `verdict = dismiss` and the analyst's reason |
| `module_declined` | `cost_ledger.json` - gated modules the analyst declined, with their answer |
| `edge_removed` | `graph_manifest.json` changelog |
| `validation_failed` | `validation.tsv` from the perturbation sandbox |

## Workflow

1. **Collect** from the nine sources at the end of every run - never by asking the analyst to
   retype what a file already holds.
2. **Require a decider.** Every entry needs `decided_by` (a metric name and value, or a named
   person) and `reason`. An entry with neither is written with `reason_missing = TRUE` and
   listed in the run report, because an undocumented dead end is nearly worthless.
3. **Append.** Never edit, never delete. A reversal is a new entry with `supersedes`.
4. **Register** the project's ledger in the institute index, subject to the consent rules.
5. **Render** chapter 12 and the dotted spurs of the nf-metro map from the same file.

## Algorithm / Methodology

**Entry schema** (`abandoned_paths.jsonl`, one object per line):

```json
{"entry_id": "RN19010-0042", "project_id": "RN19010", "written_at": "2026-12-19T11:02:03Z",
 "kind": "clustering", "group": "all",
 "what": "Leiden resolution 1.2, 19 clusters",
 "alternatives": ["0.4", "0.8", "1.2", "2.0"],
 "decided_by": {"metric": "silhouette_label", "value": 0.41, "winner_value": 0.57},
 "reason": "Two clusters split only on ribosomal content.",
 "decided_on": "2026-11-04", "analyst": "babs", "scientist": "<scientist_id>",
 "data_pointer": "workdir/sweeps/leiden_sweep.tsv#row=3",
 "reversible_if": "A protocol change reduces ambient RNA below 5%.",
 "tier": "measured", "supersedes": null}
```

`tier` is `measured` when a metric decided it and `proposed` when a person did; `what` and
`reason` are capped at 200 characters each, because a ledger nobody can skim is a ledger nobody
reads.

**Null-result sweep.** `contrast_null` entries are generated automatically: for every contrast
with no gene below `padj_cut`, the entry records `n_tested`, `n_subjects`, and the **minimum
detectable effect** at 80% power for the contrast's dispersion - so a future reader can tell an
informative null from an underpowered one. That one number is what makes a null result reusable.

**Cross-project query.** `query_ledger.py` searches the institute index by kind, gene symbol,
ontology term, tissue, lab or free text, and answers questions of the form "has anyone here
fitted this contrast and found nothing", returning the project, the minimum detectable effect
and a contact. Gene-level detail from an unpublished project is withheld; the answer is the
existence of the entry and the lab to ask.

## Cost and the gate

`very_low`, ~1,000 tokens, **never gated**. Collection is mechanical and runs on every
invocation of the bracket skill. A ledger that is optional is a ledger that is empty.

## CLI Reference

```bash
python scripts/collect_ledger.py --input discovery/input --work discovery/work --output discovery/output
python scripts/collect_ledger.py --add --kind state_not_found --what "CD8 TRM in liver" \
    --reason "No cluster above 20 cells in any sample" --decided-by "manual review"
python scripts/query_ledger.py --kind contrast_null --gene COL1A1
python scripts/query_ledger.py --kind integration_method --tissue lung --across-projects
python scripts/collect_ledger.py --register --project RN19010      # institute index, consent-checked
python scripts/collect_ledger.py --demo --output /tmp/led
```

## Demo

```bash
python scripts/collect_ledger.py --demo --output /tmp/led
```

Expected: 24 entries across the nine kinds, two flagged `reason_missing`, and one
`contrast_null` entry carrying a minimum detectable effect of 1.8 log2 fold change at n = 4.

## Output Structure

```
discovery/output/
  abandoned_paths.jsonl    # append-only, the record
  abandoned_paths.tsv      # the same, flattened, for DT rendering in chapter 12
  ledger_report.md         # counts by kind, entries missing a reason
  statements.jsonl
```

## Dependencies

python >= 3.10, pandas, pyyaml, and sqlalchemy/pymysql only for the optional institute index -
all in the house apptainer image `r450.python310.ubuntu.22.04` venv.

## House rules respected

- Project-relative paths and the layout from
  `general-setup-folder-structure-and-project-directory`; the ledger sits in
  `discovery/output/` and is committed with the analysis, not left in `workdir/`.
- Apptainer `r450.python310.ubuntu.22.04` with the project venv/renv
  (`general-reproducible-analysis-environment`).
- Chapter 12 follows `general-html-report-style`: Quarto book chapter, numbered legends with
  download links, a DT/itables table of the ledger, JS-free drop-downs per kind,
  `check_report.py`.
- The dotted-spur convention and the map itself come from
  `general-nf-metro-dokumentation-skill`; this module is its machine-readable twin.

## Gotchas

- An entry without `decided_by` is almost useless three years later; the flag exists so the
  gap is visible rather than silently filled with a plausible reason.
- A null result with no minimum detectable effect cannot be distinguished from an underpowered
  one, and will be mis-cited as evidence of absence.
- Editing a past entry to tidy it destroys the only property that makes the ledger worth
  keeping. Supersede instead.
- Sweeps run interactively and never written to a file cannot be collected; the adaptors write
  their sweep tables for this reason.

## Safety

- Append-only. No module and no agent may delete an entry.
- **Governance**: a project's ledger is visible to the owning lab and their BABS analyst by
  default. Registration in the institute index requires the lab's recorded opt-in
  (`consent_cross_project` in the study index), and cross-project answers from an unpublished
  project give the existence of the entry and a contact, never gene-level detail.
- No personal data beyond the analyst and scientist identifiers already used by bioLOGIC.

## Agent Boundary

The agent may collect, append, query and summarise. It may **not** delete or edit an entry,
invent a `reason` that the analyst did not give, register a project without recorded consent,
or present a `contrast_null` entry as evidence of absence without its minimum detectable
effect.

## Integration

**Chaining partners**: `discovery-cost-gate` (declined modules), `discovery-observation-harvest`
(dismissed observations), `discovery-mechanism-model` (removed edges),
`discovery-perturbation-sandbox` (failed validations), `discovery-cellxgene-context` (states
not found), the two adaptors (sweep tables), `discovery-scientist-memory` (a dismissed
observation with the scientist's own reason belongs in both), `discovery-report-book`
(chapter 12).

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
- Luecken, M. D. et al. *Benchmarking atlas-level data integration in single-cell genomics.*
  Nature Methods **19**, 41-50 (2022) - the scIB metrics recorded for integration sweeps.
- House modules: `general-setup-folder-structure-and-project-directory`,
  `general-reproducible-analysis-environment`, `general-html-report-style`,
  `general-nf-metro-dokumentation-skill`.
