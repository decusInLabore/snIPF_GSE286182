# sc-rnaseq-base-skill

General single-cell / single-nuclei analysis approach for the project. Rules: `SKILL.md`.

| file | content |
|---|---|
| `scripts/sc_base.py` | `load_design`, `load_input` (geosketch/full switch), `make_geosketch`, `sketch_from_full`, `set_default_reduction`, `add_sample_colors`, `add_cluster_colors`, `check_conventions`, `save_latest` (fixed names + md5 + manifest), `anndata_to_seurat_rds`, `import_r_results`, `import_r_embedding` |
| `scripts/sc_base.R` | `export_seurat_results`, `export_seurat_reduction` (R results -> CSV keyed by cell id) |
| `scripts/design_csv_to_yaml.py` | legacy wide CSV design file -> `<prefix>.design.yaml` + `<prefix>.samples.csv` |
| `templates/` | `design.yaml.template`, `samples.csv.template`, `analysis_section.qmd.template` (USE_GEOSKETCH switch) |
| `examples/` | the legacy IPF design file converted (`IPF_legacy.design.yaml`, `IPF_legacy.samples.csv`) |
