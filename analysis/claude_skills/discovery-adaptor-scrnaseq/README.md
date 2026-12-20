# discovery-adaptor-scrnaseq

Annotated single-cell or single-nucleus analysis in, discovery input contract out.
Rules: `SKILL.md`.

    python scripts/adapt_sc.py --adata data/<project>_full.h5ad --dge workdir/pseudobulk_dge \
        --group-col clusterName --output analysis/NN_discovery/discovery/input
    python scripts/adapt_sc.py --adata ... --list-obs     # candidate group columns, then stop

`group` is the settled cell-type label. Pseudobulk only - per-cell tests are refused as a
source. Carries `n_cells` and `subject_id`, because cell count and donor structure are what
every downstream score has to respect.
