# sc-main-convert-anndata-object-to-CELLxGENE-andata-object

Converts the final AnnData object of an analysis into a CELLxGENE Discover schema 7.1.0 object
(`<input stem>.CELLxGENE.synced.h5ad`) and validates it with `cellxgene-schema validate`.

1. Copy `params.yaml` to `<repo>/design/<ID>.cellxgene.yaml` and fill it in.
2. Draft the author label -> Cell Ontology table from `templates/celltype_to_CL.template.csv`; the analyst approves it.
3. `python scripts/cellxgene_convert.py --project-dir <project> --params <yaml> --download-only` (internet; once).
4. Run the conversion as a batch job (`--which geosketch`, later `full`).
5. Read `<report_dir>/<stem>.validation.log` and `<stem>.conversion_report.json`.

See `SKILL.md` for the rules, gotchas and the project 632 worked example, and `requirements.md` for versions.
