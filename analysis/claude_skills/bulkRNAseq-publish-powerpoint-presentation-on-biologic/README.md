# bulkRNAseq-publish-powerpoint-presentation-on-biologic

Publishes the result-summary deck on the project's bioLOGIC website - **only when `biologic.enabled: true`**
(bioLOGIC is optional; ask the analyst first, access via Stefan Boeing, stefan.boeing@crick.ac.uk). Without bioLOGIC
only the slide export runs and the deck is delivered with `html_local/`.

```bash
sbatch --export=ALL,PROJECT=<project> scripts/pull_libreoffice_image.sbatch          # once: pinned LibreOffice image
sbatch --export=ALL,PROJECT=<project>,PPTX=<project>/presentations/<id>.result.summary.pptx scripts/export_slides.sbatch
python scripts/publish_presentation.py --settings <settings.json> --pptx <deck> [--dry-run]
STEP=report_presentation sbatch scripts_slurm/run_biologic_website_<id>.sh           # Report text section
```

- `presentations/slides/001_slide_1.jpg, 002_slide_2.jpg, ...` (1920 x 1080) + `<id>.result.summary.pdf`.
- Web folder (next to `html/`): `slides/` -> Slideshow button at `https://biologic.crick.ac.uk/<id>/about`;
  `report_presentations/` -> pptx and pdf downloads.
- Report text: marked section `data-section="presentation"` (Slideshow pointer, download links), logged with undo.
- Nothing is deleted: earlier `slides/` and files are renamed with a time stamp.
