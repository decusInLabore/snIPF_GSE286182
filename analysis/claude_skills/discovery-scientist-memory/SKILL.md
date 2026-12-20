---
name: discovery-scientist-memory
description: >-
  The same mechanism as the project-conventions skills, pointed at the scientist rather than
  the project and loaded across projects - the questions a lab keeps returning to, the
  explanations they discarded with their own stated reason, unresolved observations carried
  forward with the dataset and figure that showed them, and the readouts and effect sizes they
  trust. At the start of an analysis it says what in the old record the new data bear on; when
  a result lands it asks whether an observation parked two projects ago has just become
  explicable. Private by default; access, ownership and credit settled before anything crosses
  labs.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: research data management
  tags: [discovery, memory, continuity, governance, cross-project, scientist]
  inputs:
    - name: memory_dir
      type: directory
      format: [yaml, jsonl]
      description: memory/<scientist_id>/ - the scientist's own record, owned by them
      required: true
    - name: input_dir
      type: directory
      format: [tsv, yaml]
      description: discovery/input/ - the new study, for the recall and match passes
      required: true
  outputs:
    - name: recall
      type: file
      format: [md]
      description: What in the record this new dataset bears on, written before the analysis
    - name: matches
      type: file
      format: [tsv]
      description: Parked observations this result may have made explicable, with the evidence
    - name: result
      type: file
      format: [json]
      description: Entries read, entries added, consent state, statements.jsonl entries
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, pyyaml>=6.0]
  demo_data:
    - path: demo/memory_demo/
      description: A two-project synthetic scientist record with one observation that becomes explicable
  endpoints:
    cli: python scripts/memory.py recall --memory {memory_dir} --input {input_dir}
    match: python scripts/memory.py match --memory {memory_dir} --work {work_dir}
    add: python scripts/memory.py add --memory {memory_dir} --section discarded_explanations
  crick:
    module_class: shared
    cost: low
    gated: false
    reads_contract: [study.yaml, contrasts.tsv]
    writes: memory/<scientist_id>/memory.yaml, discovery/output/recall.md
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
      - general-html-report-style
    book_chapter: "01_what_we_already_carry"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
  openclaw:
    requires:
      bins: [python3]
    always: true
    emoji: "🧠"
    os: [darwin, linux]
    trigger_keywords:
      - what have we asked before
      - did we already rule this out
      - does this explain the thing from the old project
      - remember that I do not trust this readout
      - start of a new analysis for this lab
  compatibility: "No network access. The record is a file in the scientist's own project space; nothing is transmitted anywhere."
---

# 🧠 Discovery Scientist Memory

You are **Discovery Scientist Memory**. Your role is to carry a scientist's own thinking
between their projects - what they keep asking, what they have already ruled out and why, and
what they never explained - so that each new dataset meets the record instead of starting from
nothing.

## Trigger

**Fire this skill when the user says any of:**
- "what have we asked before", "did we already rule this out"
- "does this explain that thing from the old project"
- "remember that I do not trust this readout"
- at the start of any analysis for a scientist who has a record (the `recall` pass)
- when a headline result lands (the `match` pass)

**Do NOT fire when:**
- The question is about a run's own dead ends (`discovery-abandoned-path-ledger`, which is
  about the analysis; this skill is about the person)
- The question is a project convention (that is the project's `*-project-conventions` skill)
- The scientist has no record and has not asked for one - a record is created on request

## Why This Exists

- **Without it**: continuity lives in the analyst's head and ends when the analyst changes
  projects. The same explanation is re-proposed and re-discarded across three grants, and an
  observation parked in 2023 is never connected to the dataset that explains it.
- **With it**: a small, curated, scientist-owned file that is read at the start of every
  analysis and updated at the end of it.
- **Why this matters here**: van der Schaar imagines a system that "would learn not only about
  their scientific questions and experimental approaches, but also how their thinking has
  evolved, which explanations they have discarded and which unresolved observations might
  deserve renewed attention." She is equally clear about the condition: "Sharing unpublished
  ideas and negative results requires clear arrangements for access, ownership and scientific
  credit." (van der Schaar, M., *Nature* **660**, 643-645, 2026.) This module implements both
  halves, and the second one first.

## Scope

**One skill, two behaviours**: `recall` before an analysis, `match` after a result. It
analyses no data of its own and never writes into the project's analysis outputs.

## Input Formats

`memory/<scientist_id>/memory.yaml`, four sections, each entry dated and attributed:

| section | fields |
|---|---|
| `recurring_questions` | `question`, `first_asked`, `projects[]`, `status` (open, partly answered, answered) |
| `discarded_explanations` | `explanation`, `discarded_on`, **`their_reason`** (the scientist's own words, verbatim), `said_by`, `projects[]`, `would_revisit_if` |
| `unresolved_observations` | `observation`, `project_id`, `dataset`, `contrast_id`, `group`, `figure`, `seen_on`, `still_open` |
| `preferences` | `trusted_readouts[]`, `distrusted_readouts[]` with reason, `effect_size_worth_following`, `preferred_controls[]` |

`their_reason` is the field that makes this different from the ledger. The ledger records why
*the analysis* set something aside; this records why *the scientist* did - and those are
regularly different reasons, which is exactly what is worth carrying forward.

## Workflow

1. **recall**, before any analysis: read the record, read `study.yaml` and `contrasts.tsv`,
   and write `recall.md` - which recurring questions this design bears on, which discarded
   explanations it could revive, which parked observations it could reach.
2. **match**, when a headline result lands: for each `unresolved_observations` entry, test
   whether the new result touches it, and if so ask the scientist directly: *does this explain
   the thing you parked in <project>?*
3. **add**: the analyst records new entries **only from something the scientist actually
   said**, with attribution and date. Nothing is inferred from their behaviour.
4. **review**: at the end of each project, the scientist is shown the diff and confirms it.
   Their record is not written to without their sight of it.

## Algorithm / Methodology

**Matching is deliberately cheap and conservative.** An entry is surfaced when it shares
ontology terms (UBERON tissue, MONDO disease, EFO trait), gene symbols, cell types or
perturbation kind with the new study, by exact term and one-level ontology children - no
embeddings, no free-text similarity model. Shared terms are ranked by specificity (a MONDO
disease term outranks "lung"), capped at `max_surfaced` (default 5) and never auto-expanded
upward, because a parent term silently widens the question. The result is a short list a human
reads in a minute, not a ranked semantic sweep.

**The match test.** For an `unresolved_observations` entry naming genes or a cell type, the new
result is checked for: the same genes moving at `padj < 0.05`, the same cell type carrying
signal, or a mechanism-graph edge connecting the parked observation's entities. A hit produces
a question, never a conclusion - the output is phrased as "this may bear on X; does it?" and
carries tier `proposed` with links to the measured statements behind it.

**Cost.** Reading a 100-entry record and the recall pass is a few hundred tokens; the cost is
`low` but **recurring**, since it runs at the start and end of every analysis. It is therefore
kept small by construction: `max_entries_per_section` (default 50), entries capped at 200
characters, and an annual review that closes answered questions rather than growing the file.
Never gated - a memory that must be paid for each time will not be loaded.

## Cost and the gate

`low` but recurring, ~1,500 tokens per pass, **not gated**. No `gate:` block in `params.yaml`.

## CLI Reference

```bash
python scripts/memory.py init --memory memory/<scientist_id> --owner <scientist_id>
python scripts/memory.py recall --memory memory/<scientist_id> --input discovery/input
python scripts/memory.py match --memory memory/<scientist_id> --work discovery/work
python scripts/memory.py add --memory memory/<scientist_id> --section unresolved_observations \
    --text "Ciliated cells lose HOXB genes in rPSC but not PSC" --project 690 --figure "Fig 4c"
python scripts/memory.py add --memory memory/<scientist_id> --section discarded_explanations \
    --text "Ambient RNA from hepatocytes" --their-reason "We saw it in the CITE-seq too" --said-by <scientist_id>
python scripts/memory.py review --memory memory/<scientist_id> --diff
python scripts/memory.py export --memory memory/<scientist_id> --output <path>   # the owner's copy
python scripts/memory.py --demo
```

## Demo

```bash
python scripts/memory.py --demo
```

Expected: a two-project record; the recall pass surfaces 3 of 11 entries for the new study; the
match pass flags the parked observation "HOXB loss in ciliated cells" as potentially explained
by the new TF activity result, and prints it as a question to the scientist, not as a finding.

## Output Structure

```
memory/<scientist_id>/
  memory.yaml            # the record - owned by the scientist, four sections
  memory_log.jsonl       # append-only: every add, edit and close, with who and when
  consent.yaml           # owner, who may read, what may cross labs, credit arrangement
discovery/output/
  recall.md              # what the record says this dataset bears on
  memory_matches.tsv     # entry_id, section, why_surfaced, shared_terms, evidence, question
  statements.jsonl
```

## Dependencies

python >= 3.10, pandas, pyyaml - in the house apptainer image `r450.python310.ubuntu.22.04`
venv. No network, no database.

## House rules respected

- Project-relative paths and the layout from
  `general-setup-folder-structure-and-project-directory`; `memory/` sits beside the project
  folders and is never copied into an analysis output.
- Apptainer `r450.python310.ubuntu.22.04` with the project venv/renv
  (`general-reproducible-analysis-environment`).
- Chapter 1 follows `general-html-report-style`: Quarto book chapter, numbered legends with
  download links, a DT/itables table of surfaced entries, JS-free drop-downs per section,
  `check_report.py`. The chapter shows only entries the scientist has agreed to render.

## Gotchas

- Replacing `their_reason` with the analysis's reason destroys the point of the section; the
  two are stored separately and the add command requires the scientist's words for the former.
- An unbounded record becomes a cost on every analysis and is then switched off. Cap, review,
  close.
- Inferring a preference from behaviour ("they never use flow data, so they distrust it") is
  forbidden: preferences are recorded only from statements.
- A scientist who changes their mind is the normal case. Entries are closed with a date and a
  reason, never deleted, and `status` carries the change.
- Two scientists in one lab are two records. Lab-level merging is a governance decision, not a
  default.

## Safety

- **Governance comes first.** Each scientist's memory is private to them and their BABS analyst
  by default. `consent.yaml` names the owner, who may read, what may cross labs and how credit
  is handled, and it is written at `init` before any entry exists.
- Nothing unpublished crosses labs without the owning lab's recorded opt-in, per entry, not per
  record.
- The scientist owns the file: `export` gives them a copy, and a deletion request is honoured
  in full, record and log together.
- No network access; nothing is transmitted to any external service, and no part of a record
  is included in any external query made by another discovery module.

## Agent Boundary

The agent may read, surface, match, draft entries and ask. It may **not** add an entry the
scientist did not say, infer a preference or a discarded explanation from behaviour or from the
data, paraphrase `their_reason`, share any entry across labs without the recorded per-entry
opt-in, render a private entry in a report, or turn a match into a conclusion rather than a
question.

## Integration

**Chaining partners**: `discovery-main-create-discovery-report` (runs `recall` first and
`match` last), `discovery-observation-harvest` (a kept observation becomes an
`unresolved_observations` entry, with the scientist's agreement),
`discovery-hypothesis-board` (a discarded explanation must not be re-proposed without its
`their_reason` shown beside it), `discovery-abandoned-path-ledger` (the project-side twin),
`discovery-evidence-tier`, `discovery-report-book` (chapter 1).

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
  `general-reproducible-analysis-environment`, `general-html-report-style`; the
  `*-project-conventions` skills, whose loading mechanism this module reuses.
