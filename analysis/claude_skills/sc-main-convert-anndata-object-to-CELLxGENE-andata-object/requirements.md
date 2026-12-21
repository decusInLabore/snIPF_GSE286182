# Requirements - sc-main-convert-anndata-object-to-CELLxGENE-andata-object

Tested 2026-12: Python 3.10 (container `r450.python310.ubuntu.22.04.v3.sif`), CELLxGENE schema 7.1.0.

| package | tested | note |
|---|---|---|
| cellxgene-schema | 7.1.2 | validator for schema 7.1.x; ships the pinned gene lists (`gencode_files/`) |
| cellxgene-ontology-guide | 1.11.1 | pinned by the validator; ontology releases of the schema, offline |
| anndata | 0.11.4 | pinned by the validator |
| pandas / numpy / scipy | 2.3.3 / 2.2.6 / 1.15.3 | validator needs `pandas<3`, `scipy<1.16` |
| pyyaml | any | parameter file |
| curl | system | GENCODE download with resume |

```bash
$VENV/bin/pip install cellxgene-schema==7.1.2   # into the project venv; record in venv.lock
```
Installing 7.1.2 into a venv with anndata 0.11.4 only adds packages (dask 2024.12.0, duckdb, ibis, pysam, ...) and
downgrades `sparse` 0.17.0 -> 0.15.1. Check with `pip install --dry-run` first.

Compute: geosketch (50k cells, 41k genes) ~ 15-30 GB RAM; a 0.5 M cell object ~ 300-400 GB RAM (all matrices in
memory, plus the validator). Run as a batch job. Internet is needed only for `--download-only` (GENCODE cache).
