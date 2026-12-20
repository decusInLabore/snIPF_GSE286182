# discovery-gwas-catalog-lookup

A deliberately shallow EBI GWAS Catalog lookup - three questions only. Rules: `SKILL.md`.

    python scripts/gwas_lookup.py --input discovery/input --output discovery/work/gwas
    python scripts/gwas_lookup.py --input discovery/input --gene NLRP3
    python scripts/gwas_lookup.py --demo --output /tmp/gwas      # offline, shipped cache

1. Do my signature genes carry published associations for traits matched to the study's EFO
terms? 2. Is my gene set enriched for a trait's mapped genes, against a null matched on
expression, gene length and local gene density - not the genome? 3. For a named candidate, what
human genetic support exists?

This is NOT GWAS discovery: no heritability partitioning, no LDSC, no fine-mapping, no
colocalisation, no MR. Every response is cached with the catalogue release in `manifest.json`.
Caveats go in the chapter, not a footnote: mapped genes are nearest-gene-biased, an association
is not a causal gene, EFO trait matching is coarse, and the catalogue's ancestry bias limits
transfer. Cost very_low, never gated; only gene symbols and EFO ids leave the network.
