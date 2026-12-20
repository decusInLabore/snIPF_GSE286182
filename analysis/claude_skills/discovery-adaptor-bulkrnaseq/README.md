# discovery-adaptor-bulkrnaseq

Bulk RNA-seq in, discovery input contract out. Rules: `SKILL.md`.

    python scripts/adapt_bulk.py --source workdir/deseq2 --design scripts/<repo>/design \
        --output analysis/NN_discovery/discovery/input
    python scripts/adapt_bulk.py --biologic RN19010 --design scripts/<repo>/design --output ...

Sets `group` to `all`; that single convention is why the same fourteen modules serve bulk and
single-cell. Asks only for the three things the sources cannot say: tissue, disease,
perturbation. Finished only when `discovery-contract` validates the folder.
