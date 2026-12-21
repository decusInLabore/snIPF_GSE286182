---
name: sc-main-convert-anndata-object-to-CELLxGENE-andata-object
description: "Self-contained, transferable recipe to convert the FINAL AnnData object of a single-cell / single-nuclei RNA-seq analysis (and only that object) into a CELLxGENE Discover schema 7.1.0 AnnData object (github.com/chanzuckerberg/single-cell-curation): gene symbols -> pinned GENCODE v48 Ensembl ids via older GENCODE releases, raw integer counts in raw.X, normalised X, feature_is_filtered, required obs *_ontology_term_id columns (assay EFO, suspension_type, tissue UBERON, tissue_type, disease MONDO/PATO, sex PATO, development stage HsapDv from age, self-reported ethnicity, donor_id, cell type CL from a reviewed author-label -> CL table, is_primary_data), schema-safe uns/obsm/colours, removal of Discover-reserved fields; writes <input stem>.CELLxGENE.synced.h5ad + md5 + manifest row and runs cellxgene-schema validate. Human and mouse via GENCODE (other schema organisms with Ensembl ids in var). Bundles converter, CL-table draft/check/search helper, parameter template, stand-alone Slurm template, a validated worked example and pinned requirements; port to a new project by filling one yaml and one CSV."
license: MIT
metadata:
  version: "1.1.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags:
    - single-cell
    - anndata
    - cellxgene
    - data-sharing
    - ontology
    - schema-validation
  dependencies:
    python: ">=3.10"
    packages:
      - cellxgene-schema==7.1.2
      - cellxgene-ontology-guide==1.11.1
      - anndata==0.11.4
      - pandas
      - numpy
      - scipy
      - pyyaml
  openclaw:
    requires:
      bins:
        - python3
        - curl
    always: false
    os:
      - linux
    trigger_keywords:
      - CELLxGENE
      - cellxgene schema
      - CZI curation
      - submit to CELLxGENE
      - CELLxGENE.synced
      - ontology term ids
---

# sc- module: convert the final AnnData object to a CELLxGENE-schema AnnData object

You are **sc-main-convert-anndata-object-to-CELLxGENE-andata-object**, a self-contained single-cell module. Your role is
to take the final analysis AnnData object of a project, adapt a copy of it to the CELLxGENE Discover schema
(https://github.com/chanzuckerberg/single-cell-curation, `schema/7.1.0/schema.md`), save it as
`<input stem>.CELLxGENE.synced.h5ad` and prove it with `cellxgene-schema validate`.

## Trigger

**Fire this skill when the user says any of:**
- "convert / adapt / sync the object to CELLxGENE", "CELLxGENE schema", "CELLxGENE.synced"
- "prepare the dataset for CELLxGENE Discover / CZI submission"
- "add ontology term ids (CL, UBERON, MONDO, HsapDv, EFO) to the object"

**Do NOT fire when:**
- the request concerns intermediate objects, other projects' objects or a Seurat object (convert only the final AnnData);
- the user wants public CELLxGENE data as a reference (that is `discovery-cellxgene-context`);
- the request is to upload/publish: this module prepares and validates the file, the analyst submits it.

## Why This Exists

- **Without it**: every submission rediscovers the schema rules (Ensembl ids from a pinned GENCODE release, integer raw
  counts in `raw.X`, reserved columns, ontology versions), loses genes silently when symbols do not match, and fails
  validation late.
- **With it**: one converter driven by a parameter file, an explicit and reviewed cell-type -> CL table, a gene-mapping
  audit table, md5 + manifest bookkeeping and the official validator log.

## Core Capabilities

1. **Input guard**: converts only the project's final object(s) named in the parameter file; never modifies them.
2. **Genes**: symbols (incl. Seurat `make.unique` suffixes and `_`->`-`) -> Ensembl ids through older GENCODE releases
   (cache), kept only if present in the schema's pinned human gene list; duplicates resolved by raw counts; full audit CSV.
3. **Matrices**: raw integer counts -> `raw.X` (float32 CSR), normalised -> `X`, extra author layers kept,
   `feature_is_filtered` set for genes all-zero in `X` but not in `raw.X`; empty / identical raw profiles reported.
4. **obs**: all required `*_ontology_term_id` columns + `donor_id`, `suspension_type`, `tissue_type`, `is_primary_data`;
   every term checked (exists, not obsolete) against the ontologies pinned by `cellxgene-ontology-guide`; author columns kept,
   reserved names renamed `author_<name>`.
5. **uns / obsm**: `title`, `organism_ontology_term_id`, `default_embedding`, `batch_condition`; schema-invalid colour
   vectors, empty values and Discover-reserved keys removed; only valid `X_<suffix>` embeddings kept.
6. **Bookkeeping + validation**: gzip h5ad, `.md5`, manifest row, JSON conversion report, `cellxgene-schema validate` log.

### Files in this module

| file | content |
|---|---|
| `scripts/cellxgene_convert.py` | the converter (CLI / env-var driven; `--download-only` fills the GENCODE cache; `--output-dir` for test runs) |
| `scripts/celltype_to_cl.py` | `draft` the CL table from an obs column, `check` it against the pinned CL release, `search` CL |
| `params.yaml` | parameter template (all keys, with comments) |
| `templates/celltype_to_CL.template.csv` | author label -> CL table layout (with `review_status`) |
| `templates/slurm_cellxgene_convert.sh` | stand-alone Slurm wrapper (no project preamble needed) |
| `examples/` | validated worked example: human lung snRNA-seq parameter file + approved CL table |
| `requirements.md` | pinned versions, installation, compute |
| `README.md` | short human guide |

## Scope

One task: produce and validate a CELLxGENE-schema copy of the final AnnData object. Choosing CL terms is an analyst
decision supported by the module (draft + review), not automated. Upload to CELLxGENE Discover, collection metadata
(publication DOI, contributors) and scATAC/spatial assets are out of scope.

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| Final AnnData object | `.h5ad` | raw integer counts layer, normalised `X`, gene symbols in `var_names`, donor / sex / age / disease / cell-type columns in `obs` | `<project_id>_geosketch.h5ad`, `<project_id>_full.h5ad` |
| Parameter file | `.yaml` | sections `schema`, `objects`, `matrices`, `genes`, `obs`, `uns` | `params.yaml` |
| Cell type -> CL table | `.csv` | `author_label`, `cell_type_ontology_term_id`, `cl_label`, `rationale`, `review_status` | `templates/celltype_to_CL.template.csv` |

## Porting to a new project (checklist)

1. Copy the skill folder into the new project's skill folder; nothing in it points to another project.
2. Install the validator into the project venv (`requirements.md`) and record it in the lock file.
3. `cp params.yaml <repo>/design/<ID>.cellxgene.yaml`; fill every `<...>`. Decide per object:
   - where the integer counts are (`raw_layer`: a layer, `raw` or `X`) and what is normalised (`normalized`);
   - gene identifiers: `id_column` if var already holds Ensembl ids (10x `gene_ids`), otherwise symbols plus the
     alignment-era `legacy_gencode_releases` (Cell Ranger reference -> GENCODE release, noted in the template);
   - for each of sex / disease / development_stage: `{constant: term}` or `{column, map}` (age column + `age_unit`).
4. `python scripts/celltype_to_cl.py draft --h5ad <final object> --column <cell type column> --out <repo>/design/<ID>_cellxgene_celltype_to_CL.csv`;
   fill the empty rows (`celltype_to_cl.py search <words>`), give the table to the analyst, who sets `APPROVED`;
   `celltype_to_cl.py check --table ... --h5ad ... --column ...` must exit 0. Keep `require_approved: true`.
5. `--download-only` on a node with internet (GENCODE cache), then copy `templates/slurm_cellxgene_convert.sh` and run it
   for the sketch / default object; full object only after analyst approval.
6. Fix until the validator log says `is_valid=True`; report as in Example Output.

## Workflow

1. **Plan + confirm** with the analyst (object, schema version, constants, `is_primary_data`, title).
2. **Read the schema** of the pinned version (`schema/<version>/schema.md` in the curation repo) and install the matching
   validator (`requirements.md`). Note changes since the last use (changelog, Appendix A).
3. **Fill the parameter file** (copy `params.yaml` to the project `design/` folder). Check GEO / paper for assay chemistry,
   tissue, ancestry; is the dataset already on CELLxGENE (`https://api.cellxgene.cziscience.com/curation/v1/collections`)?
   If yes, `is_primary_data: false`.
4. **Draft the cell type -> CL table** (one row per author label): `scripts/celltype_to_cl.py draft`, then `search`; prefer the most accurate non-obsolete term, never `CL:0000255/0000257/0000548`,
   note states without a CL term in `rationale`. Set `review_status: DRAFT`; the analyst changes it to `APPROVED`.
5. **Fill the GENCODE cache** on a node with internet: `cellxgene_convert.py --download-only`.
6. **Convert + validate** as a batch job (sketch first, full object after approval):
   `python scripts/cellxgene_convert.py --project-dir <project> --params design/<id>.cellxgene.yaml --which geosketch`.
7. **Fix until `cellxgene-schema validate` passes** (exit code 0). Read `<stem>.validation.log`; warnings are reported.
8. **Report**: genes kept / unmapped / duplicate, counts fraction kept, CL review status, validation result.

## CLI Reference

```bash
# GENCODE cache (internet; once)
python scripts/cellxgene_convert.py --project-dir $PROJECT --params design/ID.cellxgene.yaml --download-only
# convert + validate (batch job)
python scripts/cellxgene_convert.py --project-dir $PROJECT --params design/ID.cellxgene.yaml --which geosketch
# test run into another folder (no manifest row, reports under <dir>/reports)
python scripts/cellxgene_convert.py --project-dir $PROJECT --params design/ID.cellxgene.yaml --which geosketch --output-dir workdir/cellxgene/test
# CL table helper
python scripts/celltype_to_cl.py draft --h5ad data/anndata/ID_geosketch.h5ad --column clusterName --out design/ID_cellxgene_celltype_to_CL.csv
python scripts/celltype_to_cl.py check --table design/ID_cellxgene_celltype_to_CL.csv --h5ad data/anndata/ID_geosketch.h5ad --column clusterName
python scripts/celltype_to_cl.py search alveolar macrophage
# environment-variable form used by Slurm wrappers: CXG_PROJECT_DIR, CXG_PARAMS, CXG_WHICH, CXG_OUTPUT_DIR
cellxgene-schema validate data/anndata/ID_geosketch.CELLxGENE.synced.h5ad   # re-validate by hand
```

## Demo

`examples/example_human_snRNAseq.cellxgene.yaml` + `examples/example_human_lung_celltype_to_CL.csv`: GEO GSE286182
(human lung, 10x 3' v3.1 snRNA-seq); both the 50,000-nuclei sketch and the 488,392-nuclei full object pass
`cellxgene-schema validate` 7.1.2. Its paths are those of the original project: adapt them.

## Algorithm / Methodology

- **Gene ids.** The schema requires `var.index` = `gene_id` of its pinned reference (human: GENCODE v48 / Ensembl 114,
  shipped as `cellxgene_schema/gencode_files/genes_homo_sapiens.csv.gz`). Older objects carry symbols of the
  reference used at alignment time, and many clone-based lncRNA names (e.g. `AL627309.1`) no longer exist in v48. Each
  symbol is therefore resolved through the older GENCODE releases listed in `genes.legacy_gencode_releases` (gene names
  made unique as Seurat does), the stable Ensembl id is taken without version, and it is kept only if present in the v48
  list; then unique v48 names are tried. Genes without a valid id are removed from `X`, `raw.X` and all layers
  (the schema forbids features outside its reference); several old symbols on one id keep the one with more raw counts.
- **Matrices.** UMI data: `raw.X` = de-duplicated integer counts (float32, CSR), every cell >= 1 non-zero, no two
  identical cells; `X` = normalised values; same cells and genes in every layer.
- **Ontologies.** Terms must be valid in the ontology releases pinned by the schema; `cellxgene-ontology-guide`
  (pinned by the validator) carries them offline. Development stage from an age column: HsapDv (human) / MmusDv (mouse) `<n>-<year|month|week>-old stage`.
- **Reserved fields.** Curators must not write `assay`, `cell_type`, `development_stage`, `disease`,
  `self_reported_ethnicity`, `sex`, `tissue`, `organism`, `observation_joinid`, `perturbation_types` in `obs`,
  `feature_*` (except `feature_is_filtered`) in `var`, or `schema_version`, `schema_reference`, `citation`, `organism`,
  `is_pre_analysis` in `uns`; CELLxGENE Discover adds them.

## Example Queries

- "Convert the final object of this project to CELLxGENE."
- "Make the geosketch CELLxGENE-compliant and validate it."
- "Which cell types have no exact CL term?"

## Example Output

```text
genes: input 41115, kept 40275, unmapped 760, duplicate_dropped 80, raw counts kept 99.67 %
cell types: 47 author labels -> 45 CL terms (review_status APPROVED 47)
validation: cellxgene-schema validate exit 0 -> data/anndata/<id>_geosketch.CELLxGENE.synced.h5ad
```

## Output Structure

| output | location |
|---|---|
| CELLxGENE object | `<objects.output_dir>/<input stem>.CELLxGENE.synced.h5ad` (+ `.md5`, manifest row `cellxgene_<which>`) |
| gene audit | `<report_dir>/<input stem>.gene_mapping.csv` (symbol, gene_id, id_source, raw counts, kept, reason) |
| conversion report | `<report_dir>/<output stem>.conversion_report.json` |
| validator log | `<report_dir>/<output stem>.validation.log` |
| GENCODE cache | `<genes.gencode_cache>/gencode_v<N>_genes.csv` |

The input object keeps its name and content. The output is a separate file; it is not one of the project's fixed-name
working objects and is never read back into the analysis.

## Dependencies

`cellxgene-schema==7.1.2` (validator; pins `anndata==0.11.4`, `cellxgene-ontology-guide==1.11.1`, `scipy<1.16`,
`pandas<3`), `pyyaml`, `curl` for the GENCODE download. See `requirements.md`.

## Gotchas

You will want to map symbols straight to the current gene list. Do not: about a third of the symbols of a 2020-2021
reference are clone-based names that fail; go through the older GENCODE releases first (see Algorithm).

You will want to put the decontaminated (decontX / SoupX / CellBender) counts into `raw.X`. Do not: they are not
integers. Use the de-duplicated UMI counts; keep corrected counts as an extra layer.

You will want to annotate `cell_type`, `disease`, `sex`, ... as readable labels. Do not: only the `*_ontology_term_id`
columns are curator fields; Discover writes the labels and the validator rejects them.

You will want to set `self_reported_ethnicity_ontology_term_id` from a guess. Do not: use `unknown` unless the donors'
self-reported ethnicity is documented.

You will want to keep every `uns` entry. Do not: empty values, `{column}_colors` for non-categorical or reserved columns,
and colours that are not hex/CSS4 make the file invalid; the converter drops them and lists them in the report.

You will want to add `experimental_condition_ontology_term_id = "na"` because the schema text says "Curator MUST
annotate". Do not: the 7.1.2 validator refuses the column when every value is `na`; add it only for real perturbation
(CHEBI / EFO / uniprot) experiments. The converter skips an all-`na` constant.

The EBI FTP sometimes refuses or truncates GENCODE downloads; the converter resumes with curl and checks the gzip stream.
Compute nodes may lack internet, so fill the cache first (`--download-only`).

## Safety

- Read-only input; atomic write of the output (`.part` + rename); md5 + manifest row.
- The CL mapping ships as `DRAFT`; with `require_approved: true` the converter refuses to run until every used label is
  `APPROVED` by the analyst.
- No personal identifiers: `donor_id` must be a study code (e.g. GEO subject id), never a name or hospital number.
- `is_primary_data` must be `False` if the cells are already in CELLxGENE.
- Full-object runs only after analyst approval (geosketch first).

## Agent Boundary

The agent reads the schema, drafts the parameter file and the CL table, runs the converter as a batch job and reports the
validator result. The analyst approves the CL terms, `is_primary_data`, the title and the full-object run, and submits the
file to CELLxGENE Discover.

## Integration with Bio Orchestrator

Trigger: a request to prepare the final object for CELLxGENE. Upstream: the project's final object (house rules of the
project). Sibling: `discovery-cellxgene-context` (reads public CELLxGENE data; unrelated to submission). Batch jobs:
`general-hpc-connection-skill`. Environment: `general-reproducible-analysis-environment` (record the validator in `venv.lock`).

## Project 632 worked example (GSE286182, added 2026-12-20)

- Parameters: `scripts/snIPF_GSE286182/design/SNIPF632.cellxgene.yaml`; CL table:
  `scripts/snIPF_GSE286182/design/SNIPF632_cellxgene_celltype_to_CL.csv` (47 `clusterName` labels, status APPROVED by the analyst 2026-12-21, as were tissue UBERON:0002048 and is_primary_data=True).
- Final objects: `data/anndata/SNIPF632_geosketch.h5ad` (default) and `SNIPF632_full.h5ad` (approved 2026-12-21).
  Outputs: `data/anndata/SNIPF632_{geosketch,full}.CELLxGENE.synced.h5ad`, both valid; reports in `workdir/cellxgene/`.
  Full run: 488,392 x 40,275, 14 min, 36 GB peak memory.
- Slurm: from `analysis/`: `sbatch --export=ALL,CXG_WHICH=geosketch slurm/cellxgene_convert.sh`
  (full: `CXG_WHICH=full --mem=96G --time=04:00:00`).
- Values: assay `EFO:0022980` (10x 3' v3.1), `suspension_type` nucleus, tissue `UBERON:0002048` lung, disease
  Control -> `PATO:0000461`, IPF -> `MONDO:0800504`, `donor_id` = `GSE286182_<Subject.ID>`, age -> HsapDv year stage,
  ethnicity `unknown`, `is_primary_data` true (no CELLxGENE collection for GSE286182 on 2026-12-20),
  `raw.X` = `counts` (GEO RNA counts), `X` = log-normalised decontX counts, `decontX_counts` kept as a layer,
  `default_embedding` = `X_umap`, `batch_condition` = `sampleName`.
- Genes: GEO symbols resolved via GENCODE v36 -> v32 -> v39 -> v38 -> v48 names; 760 of 41,115 symbols have no v48 id.

## Maintenance

Review when a new schema version is released (check `schema/` in the curation repo and the changelog), when the
validator pins a new GENCODE release, or when the project's final object or its annotation columns change. Staleness
signals: validator errors about schema version, unknown gene ids or obsolete ontology terms.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- CELLxGENE Discover schema 7.1.0: https://github.com/chanzuckerberg/single-cell-curation/blob/main/schema/7.1.0/schema.md
- CZ CELLxGENE Discover: CZI Cell Science Program et al., Nucleic Acids Res 2025, 53:D886-D900.
- GENCODE: Frankish et al., Nucleic Acids Res 2023.
