---
name: discovery-gwas-catalog-lookup
description: >-
  A deliberately shallow EBI GWAS Catalog lookup for a transcriptomic result - do my signature
  genes carry published associations for traits related to my disease, is my gene set enriched
  for a trait's mapped genes against a background-matched null, and does a named candidate gene
  have human genetic support. Three questions, cached responses, caveats stated in the report.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: human genetics
  tags: [discovery, gwas, ebi, efo, human-genetics, triage, external-resource]
  inputs:
    - name: input_dir
      type: directory
      format: [tsv, yaml]
      description: discovery/input/ - study.yaml EFO terms, contrasts.tsv signature genes
      required: true
    - name: candidate_genes
      type: list
      format: [txt]
      description: Optional named candidates for question 3, one symbol per line
      required: false
  outputs:
    - name: associations
      type: file
      format: [tsv]
      description: Signature gene x trait associations with p-value, risk allele, study, PMID
    - name: enrichment
      type: file
      format: [tsv]
      description: Trait-level enrichment of the gene set against a background-matched null
    - name: result
      type: file
      format: [json]
      description: Catalogue release, cache keys, statements.jsonl entries
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, numpy>=1.24, scipy>=1.11, requests>=2.31, pyyaml>=6.0]
  demo_data:
    - path: demo/gwas_cache/
      description: Cached responses for 3 EFO traits and 40 genes, for offline testing
  endpoints:
    cli: python scripts/gwas_lookup.py --input {input_dir} --output {output_dir}
    rest: https://www.ebi.ac.uk/gwas/rest/api
    associations: https://www.ebi.ac.uk/gwas/rest/api/efoTraits/{efo_id}/associations
    studies: https://www.ebi.ac.uk/gwas/rest/api/studies/search/findByEfoTrait?efoTrait={efo_id}
    snps: https://www.ebi.ac.uk/gwas/rest/api/singleNucleotidePolymorphisms/{rsid}
  crick:
    module_class: external
    cost: very_low
    gated: false
    reads_contract: [study.yaml, contrasts.tsv]
    writes: discovery/work/gwas/, discovery/output/gwas_associations.tsv
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
      - general-html-report-style
    book_chapter: "09_human_genetic_support"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
      - sci-bio-human-genetics
      - sci-bio-gene-protein-lookup
  openclaw:
    requires:
      bins: [python3]
    always: false
    emoji: "🧬"
    os: [darwin, linux]
    trigger_keywords:
      - is there human genetic support for this gene
      - gwas catalog
      - gwas hits in my signature
      - does this gene come up in gwas for the disease
      - trait associations
  compatibility: "Needs network access to www.ebi.ac.uk (GWAS Catalog REST API). Runs offline from the cache once populated."
---

# 🧬 Discovery GWAS Catalog Lookup

You are **Discovery GWAS Catalog Lookup**. Your role is to tell a transcriptomics project
whether human genetics has anything published to say about its genes - and to stop there.

## Trigger

**Fire this skill when the user says any of:**
- "is there human genetic support for this gene"
- "does this come up in GWAS for the disease"
- "GWAS Catalog", "trait associations", "any genetic evidence"
- the bracket skill reaches chapter 8 and `study.yaml` carries at least one EFO or MONDO term

**Do NOT fire when:**
- Real GWAS analysis is wanted: heritability partitioning, LDSC, stratified LDSC, fine-mapping,
  colocalisation, TWAS, Mendelian randomisation, polygenic scores. **This module does none of
  those and must not pretend to.** Route those to a statistical geneticist.
- The study is non-human and has no human-ortholog mapping in the contract
- Variant-level annotation of a specific patient variant is wanted - that is clinical genetics

## Why This Exists

- **Without it**: "is there human genetic support for this gene?" is answered by one person
  typing a symbol into a web page, un-recorded, for three of the forty genes that mattered.
- **With it**: the same question asked for the whole signature in one cached pass, with the
  catalogue release recorded, the caveats attached, and the answer re-runnable next year.
- **Why this matters here**: van der Schaar writes that "AI could bring those records into
  subsequent investigations, allowing scientists to revisit ideas in light of evidence from
  other fields." (van der Schaar, M., *Nature* **660**, 643-645, 2026.) Human genetics is the
  nearest such field to a disease-relevant transcriptomic result, and a shallow, honest lookup
  is worth far more than a deep analysis done badly.

## Scope

**One skill, one task - three questions, nothing else:**

1. **Signature genes with published associations.** For the traits matched to this study's EFO
   terms, which of my significant genes appear as mapped genes, with what p-value and in which
   study.
2. **Set-level enrichment.** Is my gene set enriched for a trait's mapped genes, against a
   background-matched null rather than the genome.
3. **One candidate gene.** For a named gene, what human genetic support exists, trait by trait.

Explicitly out of scope: heritability, LDSC, fine-mapping, colocalisation, causal inference,
effect-size meta-analysis, anything requiring summary statistics or LD reference panels.

## Input Formats

| Source | Read |
|---|---|
| `study.yaml` | `trait_efo`, `disease_mondo`, `species` - the EFO terms already resolved by the adaptor; this module resolves nothing itself |
| `contrasts.tsv` | `human_symbol`, `logFC`, `padj`, `base_mean` - the query set and the background strata |
| `candidates.txt` (optional) | one symbol per line for question 3 |

## Workflow

1. **Match traits.** Take the study's EFO terms; expand one level down the EFO hierarchy
   (children only, never up - a parent term silently widens the question to all of
   "inflammatory disease"). Record every trait used and the expansion step.
2. **Fetch** associations per trait from `/efoTraits/{efo_id}/associations`, paging, with the
   study records from `/studies/search/findByEfoTrait`, and SNP records from
   `/singleNucleotidePolymorphisms/{rsid}` only for the hits actually reported.
3. **Cache** every response under `discovery/work/gwas/cache/` keyed by URL, with the catalogue
   release from the API header written into `manifest.json`.
4. **Join** mapped genes to `human_symbol`, keeping p-value, risk allele, reported trait,
   PubMed id and the study's ancestry description.
5. **Test** set enrichment against the background-matched null (below).
6. **Write** the tables, the figure and the statements - all `inferred`, with the caveats
   attached to every one.

## Algorithm / Methodology

**Question 1** is a join, not a test. Report gene, rsID, reported trait, EFO trait,
`p_value`, `risk_allele`, `or_or_beta`, `pubmed_id`, `ancestry`, and the association's
`mapped_gene` field verbatim alongside the matched symbol, so the reader sees what the
catalogue actually said. Genome-wide significance (p < 5e-8) is flagged separately; sub-threshold
associations are shown but never counted as support.

**Question 2** is a Fisher exact test with a **background-matched null**, which is the only
part of this module that is easy to get wrong. The catalogue's mapped genes are biased toward
long, highly expressed, gene-dense loci. So the null set is not the genome but 1000 random gene
sets drawn from the genes *tested in this contrast*, matched to the query set on three strata:
expression decile (`base_mean`), gene length decile, and local gene density decile (genes
within 1 Mb). The empirical p is the fraction of matched null sets with at least as many
trait-mapped genes. A Fisher p against the genome is also printed, labelled as the
uncorrected comparison, because the gap between the two is instructive.

**Question 3** reports, for one gene: every association where it is a mapped gene, the strongest
p-value, the number of independent studies, the ancestries, and whether any association reaches
p < 5e-8. No score, no ranking, no verdict - the evidence, and the caveats.

**Tiering.** Every statement this module writes is `inferred` and never `measured`: the
associations are another study's published results re-joined by gene symbol. The specific
published associations quoted with their PMID may additionally be registered as `published`
statements by `discovery-evidence-tier`, with the catalogue record as the source read.

## Cost and the gate

**very_low**, never gated. The run is a few dozen cached HTTP requests and a vectorised test;
the token cost is the chapter summary of a short table. A trait with tens of thousands of
associations (height, BMI) is paged and capped at `max_assoc_per_trait` (default 20000) with the
cap recorded. The cache means a re-run costs nothing at all.

## CLI Reference

```bash
python scripts/gwas_lookup.py --input discovery/input --output discovery/work/gwas
python scripts/gwas_lookup.py --input discovery/input --gene NLRP3          # question 3 only
python scripts/gwas_lookup.py --input discovery/input --efo EFO_0000685 --no-expand
python scripts/gwas_lookup.py --refresh-cache                               # re-fetch, new release
python scripts/gwas_lookup.py --demo --output /tmp/gwas                     # offline, shipped cache
```

## Demo

```bash
python scripts/gwas_lookup.py --demo --output /tmp/gwas
```

Expected, from the shipped cache and no network: 3 EFO traits, 40 query genes, 7 genes with
genome-wide significant associations, set enrichment Fisher p = 2e-4 against the genome but
empirical p = 0.07 against the background-matched null - the shipped demonstration of why the
matched null is the one that is reported.

## Output Structure

```
discovery/work/gwas/
  associations.tsv        # gene, rsid, reported_trait, efo_trait, p_value, risk_allele,
                          # or_or_beta, pubmed_id, ancestry, mapped_gene_verbatim, gws_flag
  enrichment.tsv          # efo_trait, k, |Q|, n_trait_genes, fisher_p_genome, p_matched_null
  traits_used.tsv         # EFO terms, how each was reached, expansion step
  cache/                  # one JSON per URL, keyed by request
  manifest.json           # catalogue release, API base, fetch dates, caps applied
  statements.jsonl
  reproducibility/commands.sh, environment.yml, checksums.sha256
discovery/output/
  gwas_associations.tsv
  fig_gwas_support.pdf    # genes by -log10 p and logFC, theme_crick()
```

## Dependencies

python >= 3.10, pandas, numpy, scipy, requests, pyyaml - all in the house apptainer image
`r450.python310.ubuntu.22.04` venv. Outbound HTTPS to `www.ebi.ac.uk` only.

## House rules respected

- Project-relative paths and the layout from
  `general-setup-folder-structure-and-project-directory`; the cache lives under the analysis
  module, and goes to `workdir/` if it exceeds the size rule.
- Apptainer `r450.python310.ubuntu.22.04` with the project venv/renv
  (`general-reproducible-analysis-environment`); lock copied into `reproducibility/`.
- Figures use `theme_crick()` and the Crick palette
  (`general-figure-and-sample-styles-skill`).
- Chapter 8 follows `general-html-report-style`: Quarto book chapter, numbered legend with a
  download link to `gwas_associations.tsv`, DT/itables table, JS-free drop-down per trait,
  `check_report.py` before the chapter is done. The caveat box below is part of the chapter
  template, not an optional footnote.
- Long compute is not an issue here; nothing goes to Slurm except as part of the bracket run
  (`general-hpc-connection-skill`).

## Gotchas

State these in the chapter, not only here:

- **Mapped-gene assignment is nearest-gene-biased.** The catalogue's mapped gene is the gene
  nearest the lead variant, which is frequently not the causal gene.
- **An association is not a causal gene.** No statement from this module may say that a gene
  causes, drives or predisposes to a trait.
- **Trait matching through EFO is coarse.** "Interstitial lung disease" and "idiopathic
  pulmonary fibrosis" are different EFO terms with different study sets; the expansion step is
  recorded so the reader can see what was and was not included.
- **Ancestry bias limits transfer.** The catalogue is dominated by European-ancestry cohorts;
  absence of an association in a non-European population is usually absence of a study.
- Gene symbols in older associations are out of date; join on current symbols and record the
  unmatched fraction.
- A sub-threshold hit (p between 5e-8 and 1e-5) is not support, and the figure must not let it
  look like support.
- The catalogue is re-released roughly weekly. A result without the release recorded is not
  reproducible - the release goes in `manifest.json` and in the chapter.

## Safety

- The only data sent to `www.ebi.ac.uk` are gene symbols and EFO identifiers. No project id, no
  lab name, no scientist's name, no sample data, no title - nothing that identifies the study
  or the people. A generic client name is used in the User-Agent.
- Read-only API use, with a courtesy rate limit (`rate_limit_per_s`, default 5) and exponential
  backoff on 429 or 5xx.
- The module refuses any request to extend into heritability, fine-mapping or causal inference
  and names the reason rather than attempting a shallow version of them.
- No human subject data of any kind is handled; the catalogue holds published summary
  associations only.

## Agent Boundary

The agent may query, join, test and summarise. It may **not** describe an association as causal,
report a sub-threshold hit as support, widen EFO matching upward to make a hit appear, cite a
GWAS publication it has not retrieved a record for, or perform or simulate any of the
out-of-scope analyses listed above. If the analyst asks for those, the correct answer is that
this module does not do them and who does.

## Integration

**Chaining partners**: `discovery-contract` and `discovery-biologic-study-index` (supply the
EFO terms), `discovery-biologic-signature-store` (a cross-project connectivity hit with human
genetic support on the same genes is a far stronger lead than either alone),
`discovery-hypothesis-board` and `discovery-transformative-potential` (consume the support),
`discovery-evidence-tier` (tiers the statements), `discovery-report-book` (chapter 8).

## Compute: Slurm on NEMO

This module runs on the Crick NEMO cluster. The rule overrides convenience: **as much computation as
possible runs as a Slurm job** inside the project's apptainer image, never on a login node and never on the
session machine, which has no container runtime. Only shell work that computes nothing - listing files, reading a
small table, writing a config - runs locally.

Every job is submitted through the project's own runner (`scripts_slurm/`), writes its log to `workdir/logs/`, and
records what it ran, so the notebook, the report and the export stay complete.

| skill | used for |
|---|---|
| `general-hpc-connection-skill` | submitting every computation to Slurm, polling it, and recovering from the known failure modes |
| `general-reproducible-analysis-environment` | the module renv and venv inside the project image, so a job runs the same way twice |
| `general-figure-and-sample-styles-skill` | opened before any figure is drawn or any plotting script is edited |
| `sci-bio-human-genetics` | the GWAS Catalog, FinnGen and ClinGen lookups run through this skill rather than hand-rolled REST calls; it also supplies gnomAD constraint for a candidate gene |
| `sci-bio-gene-protein-lookup` | EFO trait terms and gene symbol resolution |

## Citations

- van der Schaar, M. *How I'm using AI to help biologists reinvent discovery.* Nature **660**,
  643-645 (17 December 2026).
- Sollis, E. et al. *The NHGRI-EBI GWAS Catalog: knowledgebase and deposition resource.*
  Nucleic Acids Research **51**, D977-D985 (2023). API: https://www.ebi.ac.uk/gwas/rest/api
- Experimental Factor Ontology (EFO), EMBL-EBI.
- House modules: `general-setup-folder-structure-and-project-directory`,
  `general-reproducible-analysis-environment`, `general-figure-and-sample-styles-skill`,
  `general-html-report-style`.
