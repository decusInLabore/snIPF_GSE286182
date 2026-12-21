---
name: bulkRNAseq-publish-powerpoint-presentation-on-biologic
description: "Publish the result-summary PowerPoint deck of a bulk RNA-seq project on the bioLOGIC website: export every slide as a JPEG named 001_slide_1.jpg, 002_slide_2.jpg, ... into <project>/presentations/slides (Slurm job; LibreOffice headless in a pinned Apptainer image for pptx -> pdf, PyMuPDF for pdf -> jpeg), copy slides/ next to html/ in the web folder (the bioLOGIC Slideshow button shows it, https://biologic.crick.ac.uk/<id>/about), copy the pptx and pdf to report_presentations/ in the web folder, and amend the bioLOGIC Report text with a marked 'Result summary presentation' section (Slideshow pointer + download links), logged with its undo. Nothing is deleted: earlier folders and files are renamed."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags: [bulk-rna-seq, biologic, website, slideshow, presentation, publish]
  dependencies:
    python: ">=3.10"
    packages: [pymupdf==1.24.14]
  openclaw:
    requires:
      bins: [python3, ssh]
    always: false
    os: [linux]
    trigger_keywords: [publish presentation, slideshow, bioLOGIC slides, export slides, jpeg slides, presentation download]
---

# Publish the result-summary presentation on bioLOGIC

You are **bulkRNAseq-publish-powerpoint-presentation-on-biologic**, a project skill module that puts the finished
result-summary deck on the project's bioLOGIC website: as a slideshow (JPEG per slide) and as a download (pptx and
pdf) announced in the Report text.

## Trigger

**bioLOGIC is optional - ask first.** Before any bioLOGIC-dependent step, ask the analyst (a) whether they have
access to the bioLOGIC server (database + web folder) and (b) whether they want a bioLOGIC website for this project.
For details and access, refer them to Stefan Boeing (stefan.boeing@crick.ac.uk). Record the answer as
`biologic.enabled: true|false` (+ `answered_by`, `answered_on`) in the settings record. If false: the reports are
rendered to `html_local/` only; skip every DB / web-folder step; interactive viewer links are omitted (not left
broken) and legends keep only the download links; nothing fails because bioLOGIC is absent.

Fire **only when `biologic.enabled: true`**. With `biologic.enabled: false` only the slide export (step 2, pdf +
JPEG preview) is used, and the deck (pptx + pdf) is delivered with `html_local/` / the outputs folder
(`bulkRNAseq-finish-copy-results-to-output-folder`); steps 4-6 are skipped.

**Default stage - fires without being asked (analyst 2026-12-18)** whenever `bulkRNAseq-powerpoint-presentation`
has written or refreshed `<project>/presentations/<id>.result.summary.pptx` and `biologic.enabled: true`: export the
slides, publish them to `<web root>/slides/` so the **Slideshow** button on `<site>/<id>/about` shows them, put the
pptx and pdf into `<web root>/report_presentations/`, and run `STEP=report_presentation` (DB write, approval first)
so the Report text offers the download. The project driver must have the `report_presentation` branch (template
`biologic_website_driver.R` of the website module; check before use and add it if missing - <project_id>'s driver lacked
it until 2026-12-18). A bioLOGIC website is not complete without the deck on the about page and in the Report text
(website module, Report text update protocol, point 5).

Also fire when the user asks to publish / show the presentation on bioLOGIC, to export the slides as images, to fill the
Slideshow of the experiment page, or to make the deck downloadable from the website.
Do NOT fire for building the deck (`bulkRNAseq-powerpoint-presentation`) or the website itself
(`bulkRNAseq-main-build-biologic-website`, which must be live first).

## Why This Exists

Without it: slide images get exported by hand with names that sort wrongly (`Slide10` before `Slide2`), the
website folder layout differs per project, and the Report text never tells readers that a deck exists.

With it: one Slurm export with fixed names, one copy step with verification, and one marked, logged Report section.

## Core Capabilities

1. Pinned headless LibreOffice (Apptainer image in `envs/libreoffice/`; NEMO has no LibreOffice module).
2. Slide export: pptx -> pdf -> JPEG per slide, `NNN_slide_N.jpg` (zero-padded, sorts naturally), 1920 x 1080.
3. Web copy: `slides/` and `report_presentations/` next to `html/`; verification by name order and checksum.
4. Report amendment: `data-section="presentation"` section + "Slideshow" entry in "Where to start".

## Scope

One task: publish an existing deck. Deck content and website tables are out of scope.

## Input Formats

| input | path |
|---|---|
| deck | `<project>/presentations/<id>.result.summary.pptx` |
| settings | `scripts/<id>/design/<id>.analysis.settings.json`: `biologic.website.web_folder`, `site_url`, `experiment_code`, and the block `biologic.website.presentation = {title, pptx, pdf, folder: "report_presentations", slides_folder: "slides", n_slides}` |

## Workflow

1. **Image (once per project)**: `sbatch --export=ALL,PROJECT=<project> scripts/pull_libreoffice_image.sbatch`
   -> `envs/libreoffice/gotenberg_9.11.1-libreoffice.sif` + `libreoffice_image.json` (tag, digest, sif sha256,
   LibreOffice version). Submit from `workdir/slurm_logs/` over SSH to the login node (`general-hpc-connection-skill`).
2. **Export**: `sbatch --export=ALL,PROJECT=<project>,PPTX=<project>/presentations/<id>.result.summary.pptx scripts/export_slides.sbatch`
   -> `presentations/slides/001_slide_1.jpg ...` and `presentations/<id>.result.summary.pdf`. An earlier `slides/`
   is renamed `slides.bak_<stamp>`. The PyMuPDF venv (`envs/slides_export_venv`, lock file beside it) is built on the
   first run. For previews pass `OUT=<project>/workdir/<presentation>/preview/slides`.
3. **Look at the JPEGs** (contact sheet) before publishing.
4. **Copy to the web folder**: `python scripts/publish_presentation.py --settings <settings> --pptx <deck> --dry-run`,
   then without `--dry-run`. Prints the manifest (slides identical, pptx identical, URLs) and writes
   `presentations/<id>.result.summary.publish_manifest.json`.
5. **Report text**: set `biologic.website.presentation` in the settings (n_slides = number of JPEGs), then
   `STEP=report_presentation sbatch scripts_slurm/run_biologic_website_<id>.sh` (project driver sources
   `scripts/biologic_presentation_section.R`). The section is inserted before "Gene-level views", replaced if an
   earlier version differs, left alone if up to date; the old Report text is saved to `workdir/02_biologic_website/`
   and the change logged with its undo in `operational_db_changes.json`.
6. **Live check** from the login node (Crick CA certificates): HTTP 200 for `<site>/mdata/<id>/slides/001_slide_1.jpg`,
   the pptx and pdf URLs, `<site>/<id>/about` and `<site>/<id>/report`; look at the Slideshow.

## Algorithm / Methodology

- Web root = parent of `biologic.website.web_folder`; layout `html/` (books), `slides/` (Slideshow),
  `report_presentations/` (downloads). The site serves the web root as `<site>/mdata/<id>/`.
- Slide names: `printf '%03d_slide_%d.jpg'`; `publish_presentation.py` refuses a folder that is not a gap-free
  001.. sequence with matching numbers.
- pptx -> pdf by LibreOffice (`soffice --headless --convert-to pdf`, private profile via `--home`), pdf -> JPEG by
  PyMuPDF at the requested width (quality 88). The poppler module on NEMO lacks `libpoppler.so`; the LibreOffice
  image has no rasteriser and no python - hence the split over two containers.
- Report section (exactly two `<p>`, marker `data-section="presentation"`): Slideshow button and the about URL, the
  pptx download (`download` attribute), the pdf link, and a sentence that the report remains the reference.
- Permissions on the web: folders 2775, files 664 (as `web_deploy.py`).

## CLI Reference

| script | key options |
|---|---|
| `pull_libreoffice_image.sbatch` | env `PROJECT`, optional `IMAGE_REF`, `IMAGE_TAG` |
| `export_slides.sbatch` | env `PROJECT`, `PPTX`, optional `OUT`, `WIDTH` (1920), `QUALITY` (88), `LO_SIF`, `PY_SIF`, `VENV`, `PYMUPDF` |
| `publish_presentation.py` | `--settings`, `--pptx`, `--slides`, `--pdf`, `--dry-run` |
| `biologic_presentation_section.R` | `bl_report_presentation(cfg)` (needs `biologic_operational.R` of the website module) |

## Example Queries

- "Publish the presentation on bioLOGIC."
- "Export the slides as JPEGs for the Slideshow."
- "Add the presentation download to the Report text."

## Example Output

```text
exported 18 slides to <project>/presentations/slides; pdf <project>/presentations/<id>.result.summary.pdf
{"n_slides": 18, "slides_first": "001_slide_1.jpg", "slides_last": "018_slide_18.jpg", "slides_identical": true,
 "pptx_identical": true, "urls": {"about": "https://biologic.crick.ac.uk/<id>/about",
 "pptx": "https://biologic.crick.ac.uk/mdata/<id>/report_presentations/<id>.result.summary.pptx", ...}}
report 523, section presentation: <n> -> <m> characters
```

## Output Structure

```text
<project>/envs/libreoffice/                 gotenberg_9.11.1-libreoffice.sif, libreoffice_image.json
<project>/envs/slides_export_venv/ (+ .lock)
<project>/presentations/slides/             001_slide_1.jpg ... (one per slide)
<project>/presentations/<id>.result.summary.pdf, .publish_manifest.json
<web root>/slides/                          copy of presentations/slides
<web root>/report_presentations/            <id>.result.summary.pptx, .pdf
```

Module files: `scripts/pull_libreoffice_image.sbatch`, `scripts/export_slides.sbatch`,
`scripts/publish_presentation.py`, `scripts/biologic_presentation_section.R`.

## Dependencies

Singularity/3.11.3 module; image `gotenberg/gotenberg:9.11.1-libreoffice` (digest
`sha256:e33b622c3bdea412eed6790d4e9cf0c63aa356157703409f9052a6b11ca6e08f`); the house container
`r450.python310.ubuntu.22.04.v3.sif` with PyMuPDF 1.24.14 in the project venv; R with DBI/RMySQL via the website
module's container for the Report step.

## Gotchas

- `--env HOME=...` is refused by Singularity ("Overriding HOME ... is not permitted"); use `--home <dir>`.
- The rendered JPEGs use a substitute for the template font Aptos; wording and layout match, glyph widths differ a
  little. Check line breaks in the preview.
- The deck may have been edited in PowerPoint after the last build; export the file as it is (the export never
  rebuilds) and carry edits into the spec before the next rebuild (`bulkRNAseq-powerpoint-presentation`).
- Write the Report section only after the files are on the web folder - the links must resolve.
- Private experiments answer unauthenticated requests with a redirect; check links from a logged-in browser too.

## Safety

### Checklist

- [ ] `biologic.enabled: true` recorded (otherwise stop after the export; deliver the deck with `html_local/`).
- [ ] Image pulled and recorded (tag, digest, sif sha256).
- [ ] JPEGs gap-free 001.., inspected; count = slides in the deck.
- [ ] Web copy verified (identical names and checksums); nothing deleted (earlier copies renamed).
- [ ] Report section written once, logged with undo; previous Report text saved.
- [ ] Live URLs return 200; Slideshow shows the slides in order.

## Agent Boundary

The agent submits the jobs, inspects the JPEGs, runs the copy and the Report step and checks the live site. The
scripts name, copy, verify and log; they never rebuild the deck or delete files.

## Integration with Bio Orchestrator

After `bulkRNAseq-powerpoint-presentation` (deck built and approved) and `bulkRNAseq-main-build-biologic-website`
(experiment live). Uses `general-hpc-connection-skill` for the Slurm jobs and the website module's
`biologic_operational.R` for the Report text. `bulkRNAseq-finish-copy-results-to-output-folder` follows.

## Maintenance

Review when the bioLOGIC Slideshow convention (folder name, file naming), the web folder layout or the pinned image
changes. Staleness signal: the Slideshow is empty although `slides/` is on the web folder, or the export job fails
at the pdf step.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.
