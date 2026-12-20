# discovery-gtex-null-and-specificity

GTEx used only as a null model, three ways. Rules: `SKILL.md`.

    python scripts/fetch_gtex_reference.py --release v10 --output <shared_reference_folder>/gtex
    python scripts/gtex_null.py --input discovery/input --output discovery/work/gtex
    python scripts/gtex_null.py --input discovery/input --edges discovery/work/mechanism/edges.tsv

(a) Is the signature simply the tissue's own identity programme - tau across all 54 tissues in
one pass. (b) Does an inferred module actually co-vary - hundreds of donors give a free test of
every edge the mechanism model proposes, independent of the project's own samples. (c) Does the
signature track sex or age, which the GTEx covariates expose where a small donor set cannot.
Limits go in the chapter body, not a footnote: human, bulk, post-mortem, donors without the
disease. It answers "is this generic" well and "is this disease-specific" not at all. Cost
`low`, never gated.
