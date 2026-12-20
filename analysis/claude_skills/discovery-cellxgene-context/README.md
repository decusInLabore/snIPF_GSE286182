# discovery-cellxgene-context

Three questions against CZ CELLxGENE Census, no matrix ever downloaded. Rules: `SKILL.md`.

    python scripts/build_cube.py --census-version 2025-01-30 --tissues lung,liver,skin --output <ref_dir>
    python scripts/cellxgene_context.py --input discovery/input --output discovery/work/cellxgene
    python scripts/cellxgene_context.py --demo --output /tmp/cxg

(a) Does this cell state already exist elsewhere under another name - answered from CellGuide
curated marker sets with no matrix at all. (b) Where else is the gene programme expressed -
scored against a cached per-cell-type mean-expression cube, with a pan-tissue flag. (c) What is
this cell type's normal abundance, per donor, so a proportion change can be read against the
normal IQR. The Census version is an LTS pin, never `latest`: without it two renders of the same
report disagree. Gated at `low_medium` (~9k tokens). Bulk studies get question (b) only.
