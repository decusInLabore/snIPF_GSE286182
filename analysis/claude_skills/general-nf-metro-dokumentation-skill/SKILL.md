---
name: general-nf-metro-dokumentation-skill
description: Document a multi-step analysis as an nf-core-style tube map (seqeralabs/nf-metro, version 0.7.2 on python 3.10) and add it as the FIRST chapter of the analysis Quarto report while rendering it LAST. Top-to-bottom orientation; the selected option of every step is a solid line that continues; options tested but not used branch off as dotted spurs that end on the same level as the selected option and do not continue; the single-nuclei line is red (London Central-line red, configurable); long station labels are abbreviated automatically; a decisions table and an abbreviation key are produced. Use when a process map, tube or metro map, pipeline schematic or analysis-history diagram is requested.
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: reporting
  tags:
    - nf-metro
    - process-map
    - tube-map
    - metro-map
    - quarto
    - analysis-documentation
  dependencies:
    python: ">=3.10"
    packages:
      - nf-metro==0.7.2
      - cairosvg
      - pandas
      - tabulate
  openclaw:
    requires:
      bins:
        - python3
        - bash
        - quarto
    always: false
    os:
      - linux
    trigger_keywords:
      - process map
      - tube map
      - metro map
      - pipeline schematic
      - analysis-history diagram
      - nf-metro
---

# nf-metro documentation of a multi-step analysis

You are **general-nf-metro-dokumentation-skill**, a project skill module for documenting multi-step analyses. Your role is to draw the analysis as an nf-core-style tube map with nf-metro and add it as the first chapter of the Quarto report, rendered last.

## Trigger

Fire this skill when the user says any of:
- "process map", "tube map" or "metro map" of the analysis
- "pipeline schematic"
- "analysis-history diagram"
- "document the analysis steps as an nf-metro map"

Do NOT fire when:
- the task is figure or sample styling (use `general-figure-and-sample-styles-skill`)
- the task is the HTML report style (use `general-html-report-style`)
- the task is the project folder layout (use `general-setup-folder-structure-and-project-directory`)
- the task is setting up the software environment (use `general-reproducible-analysis-environment`)

## Why This Exists

Without it: the sequence of analysis steps, the options tested and the decisions taken are scattered over chapters and not visible at a glance.

With it: one spec file is the single source of truth, and the map, the decisions table and the abbreviation key are regenerated from it and shown as the first chapter of the report.

## Core Capabilities

1. Build a top-to-bottom tube map from a spec (`.mmd`, `.svg`, `.png`, `.pdf`) with solid selected paths and dotted unused options.
2. Abbreviate long station labels automatically and list the full names in a labels table.
3. Produce a decisions table (`_decisions.csv`) from the spec.
4. Check spur levels and area overlaps (exit 1 on failure).
5. Provide a Quarto chapter and a two-pass render so the chapter is listed first and rendered last.

## Scope

One task: documenting a multi-step analysis as an nf-metro process map inside the analysis report. Figure styling, HTML report style, folder layout and environment set-up are out of scope and belong to the sibling modules listed under Trigger.

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| Process-map spec | `.py` | `REGIONS`, `LINKS`, `LINES`, `FILES`, `TITLE`, `LAYOUT` | `templates/process_map_spec_snipf632.py` |
| nf-metro graph (left-to-right example) | `.mmd` | nf-metro graph definition | `templates/lr_example.mmd` |

### 2. Spec (single source of truth)

Copy `templates/process_map_spec_snipf632.py` to `<book>/process_map/process_map_spec.py` and edit while the analysis
progresses:
- `REGIONS`: one dict per stage: `title`, `line`, `main=[(station, label)]` (selected path, top to bottom),
  `spurs={station_before_choice: [(id, label, "alt"), ...]}` (options tested, not used; key = station from which the
  choice was made, the next selected station is the selected option),
  `decisions=[dict(step, selected, tested, basis)]` (decisions table).
- `LINKS=[(last station of stage, first station of next stage, line)]`.
- `LINES`, `FILES`, `TITLE`, `LAYOUT` as in the nf-metro skill (full feature list in `process_map_spec_template.py`).
Record every decision when it is made (what was selected, what was tested, why). The map and the decisions table are
regenerated from the spec. Never edit the SVG by hand.

## Workflow

### 3. Report chapter: shown first, rendered last

- Copy `templates/quarto/00_process_map.qmd`, `templates/quarto/render_book.sh` and the `scripts/` folder (as
  `process_map/scripts/`) into the book folder.
- `book: chapters`: `index.qmd` (Quarto requires it first), **`00_process_map.qmd` as the first chapter**, then the
  analysis chapters. Add `resources: [_process_map/*]` so the pdf link works (`_quarto_snippet.yml`).
- **Rendered last:** Quarto renders book chapters in display order (`project: render` does not change that), so render
  with **`bash render_book.sh`**. Pass 1 renders the whole book; pass 2 renders `00_process_map.qmd` again after every other
  chapter. The chapter has `freeze: false`, so pass 2 always rebuilds it. Quarto websites (sidebar instead of chapters) use the same two passes.
- The chapter shows the map (png, with a pdf link opening in a new tab), the decisions table and the abbreviation key.
  Map files go to `_process_map/` next to the chapter; keep that folder out of git.
- Python for the chapter: the project venv/kernel with nf-metro 0.7.2, cairosvg, pandas, tabulate.

## CLI Reference

### 4. Build and check

`python process_map/scripts/build_process_map.py process_map/process_map_spec.py _process_map process_map`
prints `OK` only if no areas overlap and **every spur ends on the level of its selected option**. Then **look at the PNG**:
labels must not touch, and the title and legend must not be clipped.

The installer `scripts/install_nf_metro.sh` and the plain renderers `scripts/render_map.py` and `scripts/render_lr.py` are listed in the file table under Output Structure.

## Demo

`templates/process_map_spec_snipf632.py` is the project 632 spec (EXAMPLE steps; replace with the steps actually run). `templates/lr_example.mmd` is a left-to-right example. Building the 578 spec shows the full map, decisions table and labels table.

## Algorithm / Methodology

### 1. Drawing rules

- Source: **nf-metro** (https://github.com/seqeralabs/nf-metro). nf-metro >= 1.0 needs python >= 3.11; in the
  R 4.5 / python 3.10 container use **0.7.2** (`pip install nf-metro==0.7.2 cairosvg`, or `scripts/install_nf_metro.sh`).
- **Orientation top to bottom** (one TB section; each analysis stage is a numbered area box, in processing order).
- **Selected option = solid line** that continues to the next step.
- **Options tested but not used = dotted branch to the right** of the selected path. Its **end point is on the same
  level as the selected option** and the branch **does not continue**. Several options sit side by side. This holds
  also when the selected option is the first station of the next area (alignment follows `LINKS`).
- **Single-nuclei line = red.** The red London line is the **Central line, `#DC241F`**. The **District line is green**
  (`#00782A`). The colour is one setting (`SN_COLOUR` in the spec). Other data types get other London line colours
  (`reference/tfl_colours.md`), and their unused options use the same colour, dotted.
- **Labels:** long process-step labels are abbreviated automatically (> 16 characters). The full names are listed under
  the map (`process_map_labels.csv`). Give clear full labels in the spec. Override an abbreviation by writing the
  short label yourself.
- Input/output document icons (`FILES`) mark data entering (e.g. GEO accessions) and the final object.

## Example Queries

- "Add a process map of our analysis as the first chapter of the report."
- "Draw the analysis steps as a tube map with the options we tested as dotted branches."
- "Record this decision in the process-map spec and rebuild the map."
- "Make the single-nuclei line District green instead of Central red."

## Example Output

```text
python process_map/scripts/build_process_map.py process_map/process_map_spec.py _process_map process_map
-> OK
```

## Output Structure

Self-contained skill module. Repo copy:
`<project>/scripts/snIPF_GSE286182/analysis/claude_skills/general-nf-metro-dokumentation-skill/`.

| file | purpose |
|---|---|
| `scripts/build_process_map.py` | spec -> abbreviated labels -> map (`.mmd/.svg/.png/.pdf`) + `_decisions.csv` + `_labels.csv`; checks spur levels and area overlaps (exit 1 on failure) |
| `scripts/metro_py310.py` | layout/render library on top of nf-metro 0.7.2 (from the nf-metro skill, with three patches marked `[general-nf-metro-dokumentation-skill]`: spur end level = selected option, also across areas; spur spacing from label length; canvas wide enough for title and legend) |
| `scripts/abbreviate.py` | `abbreviate(label, max_len=16)`: phrase and word abbreviations (QC, HVG, DGE, norm., integr., annot. ...), capitalisation kept, truncation only as last resort |
| `scripts/render_map.py`, `render_lr.py`, `install_nf_metro.sh` | original nf-metro skill tools (plain render; left-to-right maps; installer) |
| `templates/process_map_spec_snipf632.py` | project 632 spec (EXAMPLE steps; replace with the steps actually run) |
| `templates/process_map_spec_template.py`, `lr_example.mmd` | full feature template (several lines, bundles, rows) and an LR example |
| `templates/quarto/00_process_map.qmd` | report chapter: builds the map, shows figure + pdf link, decisions table, abbreviation key |
| `templates/quarto/_quarto_snippet.yml` | book set-up: chapter listed first |
| `templates/quarto/render_book.sh` | two-pass render: whole book, then the process-map chapter again (rendered last) |
| `reference/tfl_colours.md` | London line colours |

Map files go to `_process_map/` next to the chapter: `.mmd`, `.svg`, `.png`, `.pdf`, `_decisions.csv`, `_labels.csv`.

## Dependencies

Required: nf-metro 0.7.2 (python 3.10), cairosvg, pandas, tabulate, Quarto for the report chapter.

Optional: nf-metro >= 1.0 when python >= 3.11 is available (`scripts/install_nf_metro.sh` selects the release).

## Gotchas

- Quarto renders book chapters in display order, so use `render_book.sh` (two passes) to render the process-map chapter last.
- nf-metro >= 1.0 needs python >= 3.11; in the R 4.5 / python 3.10 container use 0.7.2.
- Never edit the SVG by hand; regenerate it from the spec.
- Look at the PNG: labels must not touch, and the title and legend must not be clipped.

## Safety

### 5. Checklist

- [ ] Top to bottom; selected path solid and continuous; unused options dotted, ending level with the selected option.
- [ ] Single-nuclei line `SN_COLOUR` (Central red `#DC241F` unless the user wants District green).
- [ ] Long labels abbreviated; abbreviation key shown.
- [ ] Decisions recorded in the spec; decisions table in the chapter.
- [ ] Chapter first in the book, rendered last (`render_book.sh`); pdf link works.
- [ ] `build_process_map.py` OK and PNG inspected.

## Agent Boundary

The agent records decisions in the spec and chooses clear full labels; the scripts (`build_process_map.py`, `abbreviate.py`, `render_book.sh`) generate the map, decisions table, labels and render order, and check spur levels and overlaps.

## Integration with Bio Orchestrator

Trigger conditions: a process map, tube or metro map, pipeline schematic or analysis-history diagram is requested. Chaining partners: `general-html-report-style` and `general-figure-and-sample-styles-skill` for report and figure styling, `general-reproducible-analysis-environment` for the python environment.

## Maintenance

Review when nf-metro releases change the supported python version or the layout API, or when the patched `metro_py310.py` no longer matches nf-metro 0.7.2 behaviour. Staleness signal: `build_process_map.py` does not print `OK`.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- nf-metro: https://github.com/seqeralabs/nf-metro
