# discovery-discriminating-test-design

For each live pair of rival explanations, the cheapest observation that separates them, in a
fixed tier order. Rules: `SKILL.md`.

    python scripts/design_tests.py <board> --input <input_dir> --output <work_dir>
    python scripts/design_tests.py <board> --input <input_dir> --tier1-only
    python scripts/design_tests.py <board> --input <input_dir> --max-tier 3
    python scripts/power.py <input_dir> --group AT2 --n-subjects 6 --target-logfc 1.0

Tier 1 already in this dataset (unfitted contrast, subset, interaction, group-restricted
re-test, emitted as Slurm-ready steps); tier 2 public data via `bulkRNAseq-prep-GEO-download`
and `-create-design-file-from-GEO`; tier 3 another Crick dataset from
`discovery-biologic-signature-store`; tier 4 only then a new experiment, with power from this
dataset's observed dispersion in subjects, not cells. Every proposal carries both rivals'
predictions, and a test on which they agree is dropped. Gated at `medium_high` (~30k tokens).
