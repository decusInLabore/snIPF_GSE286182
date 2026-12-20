# discovery-biologic-signature-store

One row per contrast across every bioLOGIC project: the shrunken logFC vector over a fixed
human-ortholog universe plus the top 250 up and down genes. Rules: `SKILL.md`.

    python scripts/build_signature_store.py --backfill        # one Slurm sweep
    python scripts/query_signature_store.py --input discovery/input --output discovery/work/signature_store
    python scripts/query_signature_store.py --demo --output /tmp/sig

Four design choices: CMap-style connectivity scored in both directions, so an anti-correlated
contrast counts as much as a correlated one; empirical nulls from permuted contrast labels and
size-matched random sets, because same-tissue and same-platform contrasts correlate for
non-biological reasons; the institute's generic axes (first PCs over all signatures) reported
separately and projected out before ranking; and scoping by the study index, where a strong
residual hit across tissue and across lab is the interesting cell. Single-cell contrasts enter
with the cell type in `group`. Cheap to query, expensive to build; never gated. Published
projects first - unpublished only on the owning lab's opt-in.
