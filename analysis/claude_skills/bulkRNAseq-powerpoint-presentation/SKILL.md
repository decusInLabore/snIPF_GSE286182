---
name: bulkRNAseq-powerpoint-presentation
description: "Build the result-summary PowerPoint deck of a bulk RNA-seq project from results that already exist in the rendered report books (html_local/ figures and report_tables/, workdir tables) - no new analysis. Crick design template (.potx converted on the fly), cover from the project metadata JSON (title, lab, scientist, Computational Biology analyst), overview (answer first), objectives (SCQA), analysis schematic (nf-metro process map, embedded as SVG with PNG fallback), assertion-titled key-result slides, summary, next steps, resources. Barbara Minto pyramid storyline approved as a ghost deck first. Every element editable (native text, native tables, separate pictures), figures downsized to display size, unused template layouts and media dropped, every quoted number asserted against its source table before the deck is written. Output <project>/presentations/<id>.result.summary.pptx."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags: [bulk-rna-seq, presentation, powerpoint, pptx, result-summary, minto]
  dependencies:
    python: ">=3.10"
    packages: [python-pptx==1.0.2, pandas, openpyxl, pillow, lxml, pyyaml, nf-metro==0.7.2, cairosvg]
  openclaw:
    requires:
      bins: [python3]
    always: false
    os: [linux]
    trigger_keywords: [presentation, powerpoint, slides, result summary deck, pptx, slide deck]
---

# Result-summary PowerPoint presentation

You are **bulkRNAseq-powerpoint-presentation**, a project skill module that turns the finished analysis of a bulk
RNA-seq project into an editable result-summary deck in the Crick design template. Your role is the storyline and
the deck; every figure and number comes from the rendered report books.

## Trigger

**Default stage - fires without being asked (analyst 2026-12-18).** Every bulk RNA-seq project gets a result-summary
deck: fire automatically (a) once the Main Analysis book is final and deployed (orchestrator stage D6, right after
D5), and (b) again whenever a further module book (coverage, pathway / TF activity, correlation, WGCNA, ...) has been
deployed, to add its key-result slide and refresh the deck. Skip only when the settings record says
`presentation.enabled: false` with `answered_by` / `answered_on` (analyst opt-out). The ghost deck (Minto storyline)
is still shown to the analyst for approval before the deck is written - the trigger starts the stage, it does not
skip the approval. With `biologic.enabled: true` hand over to `bulkRNAseq-publish-powerpoint-presentation-on-biologic`
straight after the deck is written. (Found 2026-12-18: two live project websites had no deck, because this
module only fired on an explicit request and the orchestrator deferred it until "all books are final".)

Also fire when the user asks for a presentation, slide deck, PowerPoint or result summary slides of the analysis.
Do NOT fire for publishing the deck on bioLOGIC (`bulkRNAseq-publish-powerpoint-presentation-on-biologic`), for
new analyses (the deck uses only what the books already contain) or for report chapters.

## Why This Exists

Without it: decks are assembled by hand from screenshots, numbers are re-typed (and drift from the tables), slides
end up as flattened images nobody can edit, and a 36 MB template turns every deck into a 40 MB file.

With it: one YAML spec per project, a storyline agreed before building, numbers asserted against their source
tables, every element editable, and a deck of about 1 MB.

## Core Capabilities

1. Inventory of the rendered books (`html_local/<book>/report_figures/`, `report_tables/`) and workdir tables.
2. Minto ghost deck (governing message, SCQA, MECE sections, one assertion title per slide) for approval.
3. Analysis schematic from the nf-metro process map (`general-nf-metro-dokumentation-skill`), SVG + PNG fallback.
4. Deck build from a YAML spec: cover from the metadata JSON, text, native tables, downsized figures, footer and
   slide numbers from the template, speaker notes.
5. Number checks (`checks:`) and an editability audit; exit 1 on any failure.

## Scope

One task: the result-summary deck. JPEG export and website publishing belong to
`bulkRNAseq-publish-powerpoint-presentation-on-biologic`.

## Input Formats

| input | path | used for |
|---|---|---|
| design template | `<project>/presentations/template/<template>.potx` (kept out of git: ~36 MB) | layouts, theme, logos |
| project metadata | `scripts/<id>/design/<id>.metadata.json` | cover: `experiment_title`, `project_id`, `labname`, `scientist`, `analyst`, `organization` |
| figures | `html_local/<book>/report_figures/*.png` | slide figures (the PNGs the report shows) |
| tables | `html_local/<book>/report_tables/*.xlsx`, `workdir/<book>/*.tsv` | native tables and number checks |
| process map | `workdir/<presentation>/process_map/_process_map/process_map.{svg,png}` | schematic slide |
| deck spec | `scripts/<id>/analysis/NN_presentation/<id>.presentation_spec.yaml` | the deck (see `examples/`) |

## Workflow

1. **Load the project conventions** and confirm the plan with the analyst (house rule).
2. **Inventory** the books: summary and review chapters, `dge_summary`, `lrt_summary`, enrichment tables, module
   books (e.g. coverage / knockout). List the candidate figures. No new analysis; if a result the story needs is
   missing, say so instead of computing it.
3. **Ghost deck** (Minto): governing message first; overview slide = the answer (3-4 key statements + contents);
   objectives as Situation / Complication / Question / Approach; one assertion title per result slide, grouped in
   MECE sections; summary; next steps; resources; closing slide. List inconsistencies between sources (e.g. a later
   module book that revises a main-report statement) and say which source the deck follows. **Show it and get
   approval** before building.
4. **Schematic**: write a process-map spec with the steps actually run (selected path solid, options tested dotted;
   module branches on their own line colour, ending in their own terminus so they do not rejoin the trunk), build
   with `build_process_map.py ... --max-len 30` (no label abbreviation needed on a slide) and look at the PNG.
5. **Spec**: copy `examples/example.presentation_spec.yaml`, replace the slides (the resources slide names the
   bioLOGIC website only when `biologic.enabled: true` in the settings record - bioLOGIC is optional; otherwise list
   the report books delivered with `html_local/` and the result workbook); put every number a text element
   quotes under `checks:` (file, query, column, expected value, tolerance).
6. **Build**: `python scripts/build_presentation.py <spec>` -> number checks, deck, editability audit, size report.
7. **Preview**: export with `bulkRNAseq-publish-powerpoint-presentation-on-biologic/scripts/export_slides.sbatch`
   into `workdir/<presentation>/preview/slides` and look at every slide (contact sheets): titles clear of the logo,
   no wrapped table headers, captions not overlapping, figures readable.
8. **Analyst edits**: if the deck was edited in PowerPoint after a build (modification time later than the build),
   diff the shapes against a fresh build (`--out workdir/.../fresh_build.pptx`) before rebuilding, carry the edits
   into the spec, and keep a copy of the edited file in `workdir/`.

## Algorithm / Methodology

- **Template**: a `.potx` differs from a `.pptx` only in the main content type; the builder rewrites it, drops the
  sample slides and, after building, every layout no slide uses (their background media leave the file).
- **Editable by construction**: titles in the layout's title placeholder; body text in text boxes (theme font, size
  set explicitly); tables via `add_table` (theme table style); figures as individual pictures; the process map as
  SVG (`asvg:svgBlip`) with PNG fallback, so PowerPoint can *Convert to Shape*. Unused placeholders are removed, so
  no empty "Click to add" boxes remain; footer and slide-number placeholders are copied from the layout.
- **Downsizing**: each figure is fitted into its box and re-encoded at the displayed size (150 dpi): palette PNG
  when the figure has <= 4096 colours (plots), optimised PNG otherwise, JPEG only for photograph-like images.
- **Numbers**: text numbers are asserted by `checks:` against the saved tables; table elements are read from the
  tables directly. A failed check stops the build.
- **Audit**: no full-slide picture, no empty placeholder, no shape beyond the slide; counts of text shapes, tables,
  pictures and SVG pictures printed.
- **Figure legends** name the contrast, the test and n per group (project rule); MA plot first, volcano second; a volcano slide is always preceded by the MA plot of the same comparison, and if only one fits, use the MA plot.

## CLI Reference

`python scripts/build_presentation.py <spec.yaml> [--out <deck.pptx>]`

Spec keys: `project_dir`, `template`, `metadata_json`, `output`, `work_dir`, `dpi`, `footer`, `title_box`
(default `[0.55, 0.3, 11.15, 1.25]` in - ends before the Crick logo), `checks`, `slides`. Slide keys: `layout`
(template layout name), `kind` (`cover` | `closing` | content), `title`, `title_size`, `elements`, `notes`,
`footer`. Element types: `text` (`items`, `size`, `bullet`), `figure` (`file`, `svg`, `caption`), `table`
(`file`, `query`, `columns`, `rename`, `col_widths`, `font_size`, `digits`, or inline `data`). Boxes are
`[left, top, width, height]` in inches on the 13.33 x 7.5 in slide; content area y 1.65-6.85 in.

## Example Queries

- "Summarise the key results of this analysis in a PowerPoint presentation."
- "Rebuild the result-summary deck after the re-analysis."
- "Add a slide on the knockout check to the presentation."

## Example Output

```text
check sig_comp2: table 3 vs deck 3 -> ok
... (29 checks)
wrote <project>/presentations/<id>.result.summary.pptx (0.97 MB); {'slides': 18, 'pictures': 11, 'svg_pictures': 1, 'tables': 5, 'text_shapes': 80}
figures: 11, 1.26 MB -> 0.80 MB after downsizing
editability audit: OK
```

## Output Structure

```text
<project>/presentations/
  <id>.result.summary.pptx          the deck (editable)
  <id>.result.summary.pdf           written by the export job
  template/<template>.potx          design template (not in git)
<project>/workdir/<NN_presentation>/
  process_map/                      process-map spec + _process_map/ (svg, png, pdf)
  figures_downsized/                re-encoded figures, template_as_pptx.pptx
  preview/slides/                   preview export
scripts/<id>/analysis/<NN_presentation>/<id>.presentation_spec.yaml
```

Module files: `scripts/build_presentation.py`, `examples/example.presentation_spec.yaml`.

## Dependencies

python >= 3.10 with python-pptx 1.0.2, pandas, openpyxl, Pillow, lxml, PyYAML; nf-metro 0.7.2 + cairosvg for the
schematic. Previews need the LibreOffice image of the publish module.

## Gotchas

- Long assertion titles run under the Crick logo at the top right unless the title box ends at ~11.7 in.
- Narrow table columns wrap headers ("signific-ant"); shorten the header (`rename`) or widen the column.
- A tall top-to-bottom process map is height-limited on a 16:9 slide; tightening `y_spacing` below ~50 makes area
  titles collide with their first station. Keep the map readable in the SVG and keep the text column beside it.
- LibreOffice renders previews without the template's Aptos font (substitute font); line breaks in the JPEGs can
  differ slightly from PowerPoint. The pptx itself is unaffected.
- **bioLOGIC is optional.** Read `biologic.enabled` from `design/<id>.analysis.settings.json`; if false or unset,
  the deck carries no website URL or viewer link and is delivered with `html_local/` / the outputs folder.
- Never compute a new result for the deck. If the main report and a later module book disagree, follow the later,
  table-backed statement and say so in the ghost deck.
- The analyst may edit the deck in PowerPoint; a rebuild overwrites the file. Diff and carry edits into the spec first.

## Safety

### Checklist

- [ ] Ghost deck approved; inconsistencies between sources listed and resolved.
- [ ] Only existing results used; every text number under `checks:`; build passes all checks.
- [ ] Editability audit OK; deck size reported.
- [ ] Preview inspected slide by slide.
- [ ] Analyst edits (if any) carried into the spec before a rebuild.

## Agent Boundary

The agent writes the ghost deck, the spec and the checks, and inspects the previews; the script converts the
template, builds the slides, downsizes figures, asserts numbers and audits editability.

## Integration with Bio Orchestrator

Runs after the report books are rendered and checked (`bulkRNAseq-main-analysis-report-book`, module books) and
uses `general-nf-metro-dokumentation-skill` for the schematic and `general-hpc-connection-skill` for preview jobs.
Followed by `bulkRNAseq-publish-powerpoint-presentation-on-biologic`.

## Maintenance

Review when the Crick template changes (layout names, placeholder indices, logo position) or python-pptx changes
its picture/table API. Staleness signal: a layout name in the spec is not found, or the audit reports empty
placeholders.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.
