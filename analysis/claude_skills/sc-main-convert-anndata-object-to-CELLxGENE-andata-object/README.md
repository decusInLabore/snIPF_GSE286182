# sc-main-convert-anndata-object-to-CELLxGENE-andata-object

Converts the final AnnData object of a single-cell analysis into a CELLxGENE Discover schema 7.1.0 object
(`<input stem>.CELLxGENE.synced.h5ad`) and validates it with `cellxgene-schema validate`. Human and mouse.

1. Install the validator (`requirements.md`).
2. Copy `params.yaml` to `<repo>/design/<ID>.cellxgene.yaml` and fill it in (example: `examples/`).
3. `scripts/celltype_to_cl.py draft` the author label -> Cell Ontology table, complete it, analyst sets `APPROVED`,
   `scripts/celltype_to_cl.py check` passes.
4. `scripts/cellxgene_convert.py --project-dir <project> --params <yaml> --download-only` (internet; once).
5. Run the conversion as a batch job (`templates/slurm_cellxgene_convert.sh`; sketch first, full after approval).
6. Read `<report_dir>/<stem>.validation.log` and `<stem>.conversion_report.json`.

See `SKILL.md` for the porting checklist, rules, gotchas and the worked example.
