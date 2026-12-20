# discovery-contract

The schema every `discovery-*` module reads. Rules: `SKILL.md`.

    python scripts/validate_contract.py <project>/analysis/NN_discovery/discovery/input
    python scripts/make_demo.py /tmp/discovery_demo --assay bulk_rnaseq
    python scripts/make_demo.py /tmp/discovery_demo_sc --assay sc_rnaseq

| file | content |
|---|---|
| `scripts/validate_contract.py` | the validator; exit 0 = PASS, 1 = numbered defects |
| `scripts/make_demo.py` | synthetic bulk and single-cell contract folders for testing |

Seven files: `study.yaml`, `contrasts.tsv`, `samples.tsv`, `manifest.json` (required);
`latent.tsv` + `latent_loadings.tsv`, `composition.tsv`, `sets.gmt` (optional).
`group` is `all` for bulk and the cell type for single-cell - that column is what makes one
module serve both.
