# bulkRNAseq-powerpoint-presentation

Result-summary PowerPoint deck of a bulk RNA-seq project, built from what the rendered report books already contain
(no new analysis), in the Crick design template. Storyline: Minto pyramid (answer first, SCQA objectives, assertion
titles), approved as a ghost deck before building.

```bash
python scripts/build_presentation.py <project>/scripts/<id>/analysis/NN_presentation/<id>.presentation_spec.yaml
```

- Cover from `design/<id>.metadata.json` (title, lab, scientist, Computational Biology analyst).
- Every element editable: native text and tables, separate pictures; the nf-metro process map as SVG + PNG fallback.
- Figures downsized to display size (150 dpi); unused template layouts and media dropped (~1 MB deck from a 36 MB template).
- Every quoted number asserted against its source table (`checks:`); editability audit; exit 1 on failure.
- Output: `<project>/presentations/<id>.result.summary.pptx`. Example spec: `examples/example.presentation_spec.yaml`.

Previews and the JPEG export: `bulkRNAseq-publish-powerpoint-presentation-on-biologic`.
