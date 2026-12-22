---
name: bahler-gene-scan-core
description: "Core statistics of the Bähler gene-scan hypothesis module (bracket bahler-main-gene-scan-hypothesis-report; method identical to the former sc-unknown-bahler-lab-gene-scan). Self-contained, transferable recipe to scan a list of conserved but under-studied ('orphan', 'priority unstudied') genes - by default the Bähler-lab fission-yeast gene list (bundled, 128 S. pombe genes with human orthologs) - against an annotated single-cell / single-nuclei RNA-seq AnnData object. Steps: ortholog mapping (HGNC previous symbols; ortholog inference for non-human species), detection tiers, 100 expression-matched control genes per gene, cell-type over-representation (donor-paired one-vs-rest pseudobulk, tau, scDRS-style set score), cell-state over-representation (cell cycle, disease axis, SenMayo senescence, G0 arrest, transitional and fine states), condition effects (read-out of genome-wide pseudobulk DGE and trend tests plus set-level calibration), a gated sex comparison (run only if the design allows it), and a ranking that gives most report space to genes with large or significant effects. Bundles the statistics library, gene list, gene annotation, senescence/quiescence gene sets, literature survey and Quarto-book / notebook templates."
license: MIT
metadata:
  version: "2.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags:
    - single-cell
    - understudied-genes
    - orphan-genes
    - gene-list-scan
    - pseudobulk
    - matched-controls
    - senescence
    - quiescence
  dependencies:
    python: ">=3.10"
    packages:
      - anndata
      - numpy
      - pandas
      - scipy>=1.11
      - scanpy
      - matplotlib
      - seaborn
      - plotnine
      - itables
  openclaw:
    requires:
      bins:
        - python3
    always: false
    os:
      - linux
    trigger_keywords:
      - Bähler lab genes
      - Bahler gene list
      - orphan genes
      - priority unstudied genes
      - unknown gene scan
      - understudied genes
      - conserved unknown genes
---

# Bähler module, core: scan of Bähler-lab orphan (priority unstudied) genes

You are **bahler-gene-scan-core**, a skill module that scans a list of conserved but under-studied genes against an annotated single-cell or single-nuclei RNA-seq dataset. Your role is to find anything interesting about these genes: the cell types and cell states they are over-represented in, and any change with disease, treatment, perturbation, fibrosis/progression grade or sex. You report the results in a Quarto book that spends most space on genes with large or significant effects.

## Place in the module

This is chapters 01-06 of the Bähler hypothesis module. Load the bracket `bahler-main-gene-scan-hypothesis-report` to run the whole module (scan, then observations, hypothesis board, checks, transformative potential, ledger and gene dossiers). Methods and statistics are unchanged from the former `sc-unknown-bahler-lab-gene-scan` (v1.0.0), so results are comparable with book 07 of project 632. Paths: library `bahler-gene-scan-core/scripts/orphan_scan.py`; chapter templates `templates/notebook_sources/01..06`.

## Trigger

**Fire this skill when the user says any of:**
- "scan the Bähler genes" / "Bähler lab gene list" / "Jürg Bähler orphan genes"
- "priority unstudied genes" / "conserved unknown genes" / "understudied genes" in a single-cell dataset
- "where are these unknown genes expressed and do they change with disease?"
- a request to run this module on a new dataset (e.g. "run the orphan-gene scan on GSE135893")

**Do NOT fire when:**
- the task is a genome-wide DGE (use a pseudobulk DGE module) or a known pathway signature (use gene-set scoring / enrichment);
- the dataset is not annotated with cell types and donors (annotate first).

## Why This Exists

- **Without it**: an arbitrary gene list is tested against nuclei as replicates and against the whole genome. Lowly expressed understudied genes then show spurious "enrichment", and every new dataset is scanned differently.
- **With it**: one recipe with the donor as the unit of replication, each gene calibrated against expression-matched control genes, fixed state axes, a gated sex comparison and a ranking-first report. The Bähler gene list and annotation are bundled.

## Core Capabilities

1. **Gene list handling**: split multi-paralog ortholog entries, map human symbols to the dataset annotation (exact → HGNC previous symbol → alias), infer orthologs for non-human species.
2. **Detection audit**: tiers *testable / low / not detected*; absence of signal is never reported as absence of expression.
3. **Matched controls**: 100 control genes per orphan gene from the same mean-expression × detection-rate bin.
4. **Cell-type over-representation**: donor-paired one-vs-rest pseudobulk test, tau specificity, scDRS-style gene-set score.
5. **Cell-state over-representation**: cell cycle, a disease/pseudotime axis, SenMayo senescence, G0 arrest, transitional disease states vs parent, fine annotation labels vs the rest of the parent type.
6. **Condition effects**: read-out of genome-wide pseudobulk DGE / trend results plus set-level calibration against matched control sets.
7. **Sex (gated)**: formal female vs male test only if at least 2 subjects per sex and condition are present; otherwise a descriptive n = 1 fallback, clearly labelled.
8. **Ranking and highlights**: evidence table, ranking by axes hit, per-gene panels only for genes with hits.

## Scope

One task: scan a defined gene list against one annotated AnnData object and report it. Genome-wide DGE, annotation, integration and the report styling belong to the sibling modules (pseudobulk DGE, single-cell base, HTML report style, figure style).

## Input Formats

| Format | Extension | Required fields | Example |
|---|---|---|---|
| Gene list | `.tsv` | `Systematic ID`, `Human orthologs` (comma-separated paralogs); optional `Gene name`, `Product description`, `UniProt ID` | `data/jurg_bahler_gene_list_2026_24.tsv` |
| AnnData object | `.h5ad` | layers `counts` (raw) and a log-normalised layer; obs: cell type, donor/subject, sample/core, condition, sex; optional cell-cycle `Phase`, a disease axis, fine annotation labels | `<project_id>_geosketch.h5ad` |
| HGNC table | `.txt` | HGNC complete set (`symbol`, `prev_symbol`, `alias_symbol`, `hgnc_id`) | download once to `workdir/<module>/reference/` |
| Genome-wide results (optional) | `.csv` | pseudobulk DGE per cell type (`gene`, `logFC`, `padj`, `baseMean`, contrast) and trend results (`name`, `lfc`, `adj_pval`, `analysis`, `celltype`) | outputs of the project's DGE / trend chapters |
| Gene sets | `.tsv` | `set`, `gene`, `direction`, `source_doi` | `data/genesets_senescence_quiescence.tsv` (SenMayo, Wiecek 2023 G0 arrest) |

## Workflow

1. **Plan and confirm** with the analyst (house rule). Fix: the object (sketch first), the cell-type column, the donor column, the condition labels and any treatment/perturbation labels, the disease/pseudotime axis, the transitional-state pairs and the sex column.
2. **Gene list** (chapter 01): `load_gene_list` → `explode_orthologs` → `map_to_dataset(rows, adata.var_names, hgnc_tsv)`.
   - **Other species**: the bundled list gives human orthologs only. For mouse, map human → mouse with HGNC HCOP or Ensembl Compara (one-to-one first, keep one-to-many as a family). For any other species, infer orthologs of the *S. pombe* systematic IDs directly: PomBase ortholog files, Ensembl Compara (Ensembl Fungi/Metazoa) or OMA. Record the method and version in the report; never guess orthologs from gene names.
3. **Detection and controls** (chapter 01): `detection_audit(...)` (tiers) and `matched_controls(..., exclude=mt+ribo genes, seed=632)`.
4. **Cell types** (chapter 02): `celltype_one_vs_rest`, `tau_spm`, `geneset_score` with donor-level testing.
5. **Cell states** (chapter 03): `subset_contrast` (cell cycle, transitional vs parent, fine labels) and `tertile_contrast` (disease axis, SenMayo, G0 arrest) within cell types.
6. **Conditions** (chapter 04): read the genome-wide pseudobulk results, call orphan hits (padj < 0.05 and |log2FC| ≥ 1; for nested core designs require the patient-level check), and run `results_vs_controls` for the set-level view. Show every DE result as volcano **and** MA plots with the orphan genes highlighted. If no genome-wide results exist, run the pseudobulk DGE module first rather than fitting orphan-only models. **Every condition or treatment label** in the object (e.g. drug, time point, genotype) is a contrast here.
7. **Sex — do if possible** (chapter 05): `sex_gate(obs, sex, subject, celltype, min_subjects_per_sex=2, condition_col=...)`. If the gate passes, run `sex_test(...)`; if not, state why and show the descriptive fallback (single-sex-minority donor vs the majority range, no p values).
8. **Ranking** (chapter 06): build the evidence table, `rank_genes(...)`, per-gene highlight panels for genes with ≥ 1 hit, compact table for the rest, paralog-family table.
9. **Render** the book (process map first, rendered last), run the house report check, and record parameters in the design file.
10. **Full object** only after the analyst approves the sketch results.

## CLI Reference

No command-line interface; the library is imported in the notebooks:

```python
sys.path.insert(0, "<analysis>/claude_skills/bahler-gene-scan-core/scripts")
import orphan_scan as osc
gm = osc.map_to_dataset(osc.explode_orthologs(osc.load_gene_list(GL)), adata.var_names, HGNC)
det, det_ct = osc.detection_audit(adata, genes, "clusterName")
ctrl, gs = osc.matched_controls(adata, genes, exclude=mt_ribo)
pb = osc.PB(adata, genes + ctrl.control_gene.tolist())
res = osc.finalize(osc.celltype_one_vs_rest(pb, ct, donor, genes, ctrl))
```

Notebooks run as Slurm jobs (house rule); templates in `templates/`.

## Demo

`templates/notebook_sources/01..06_*.py` is the complete worked example (project 632, GSE286182, IPF lung cores). `examples/` holds the ranking table of that run once it is approved.

## Algorithm / Methodology

- **Pseudobulk engine** (`PB`): raw counts summed per key (e.g. cell type × donor), CPM with the library size of **all** genes, log2(CPM + 1); keys need ≥ 10 nuclei.
- **Paired contrast** (`paired_contrast`): for each donor with both states, log2 CPM(A) − log2 CPM(B); log2FC = mean over donors; Wilcoxon signed-rank over donors (≥ 4 donors); empirical two-sided p of the log2FC among the gene's 100 matched controls; z vs controls.
- **Call** (`finalize`): FDR_Wilcoxon (BH) < 0.05 **and** empirical p < 0.05 **and** |log2FC| ≥ 1. Cell-type over-representation counts only the "up" direction.
- **Tau** on log2 of donor-averaged CPM per cell type (≥ 3 donors), with its percentile among the matched controls.
- **Gene-set score**: mean z-scored expression of the testable orphan genes minus the mean of 100 matched control sets, divided by their sd (scDRS-style), averaged per donor × cell type, tested one-vs-rest.
- **Tertile contrast**: within a cell type, top vs bottom tertile of a continuous per-nucleus covariate, paired by donor.
- **Set-level calibration**: fraction of orphan genes with padj < 0.05 and mean |log2FC| per context vs 100 matched control sets.
- **Sex gate**: per cell type and condition, ≥ 2 subjects of each sex with ≥ 10 nuclei. Test: female − male donor means per condition, Mann-Whitney over donors, Stouffer-combined across conditions, empirical p vs controls.
- **Ranking**: number of axes with a hit, then number of hits, then the largest significant |log2FC|, then best FDR.

Choices follow `references/methods_survey.md` (44 references; Squair 2021, Yanai 2005, Kryuchkova-Mostacci 2017, Tirosh 2016, Zhang 2022 scDRS, Saul 2022 SenMayo, Wiecek 2023, Stoeger 2018 and others).

## Example Queries

- "Scan the Bähler genes in this dataset."
- "Are any of the priority unstudied genes enriched in senescent fibroblasts?"
- "Run the orphan-gene scan on the GSE135893 object, including the sex comparison."
- "Which of the orphan genes change with treatment in the macrophages?"

## Example Output

```text
162 dataset genes (154 exact, 8 HGNC previous; 5 unresolved); tiers: 76 testable, 79 low, 7 not detected
cell types: N over-represented gene x cell type pairs in M genes (FDR < 0.05, empirical p < 0.05, log2FC >= 1)
ranking: K genes with >= 1 significant hit; per-gene highlight panels in chapter 06
sex: gate failed (1 female subject) -> descriptive only
```

## Output Structure

```
workdir/<module>/<geosketch|full>/
  gene_map.tsv  detection_overall.tsv  detection_by_celltype.tsv  matched_controls.tsv  genome_gene_stats.tsv
  celltype_one_vs_rest.tsv  celltype_tau.tsv  celltype_geneset_score.tsv  celltype_mean_cpm_donor_averaged.tsv
  cell_state_results.tsv  state_scores_per_nucleus.tsv.gz
  condition_ipf_vs_control.tsv  condition_*_set_calibration.tsv  condition_fibrosis_trend.tsv
  sex_gate.tsv  sex_test.tsv | sex_descriptive_female_vs_male_controls.tsv
  evidence_long.tsv  gene_ranking.tsv
html_local/analysis/<book>/   main page .html, chapters .htm, report_figures/, report_tables/
```

## Files in this module

| file | content |
|---|---|
| `scripts/orphan_scan.py` | statistics library (all functions above) |
| `data/jurg_bahler_gene_list_2026_24.tsv` | Bähler-lab gene list: 128 *S. pombe* genes, product description, UniProt ID, human orthologs |
| `data/gene_annotation_human_orthologs.tsv` | per human ortholog: HGNC ID, previous symbols, aliases, UniProt function, PubMed counts (total / lung / fibrosis / senescence-quiescence, title/abstract and gene2pubmed), top PMIDs, ambiguity flags (retrieved 2026-11-24) |
| `data/genesets_senescence_quiescence.tsv` | SenMayo (125 genes, Saul et al. 2022) and G0-arrest signature (27 up / 112 down, Wiecek et al. 2023), with DOIs |
| `references/methods_survey.md`, `methods_survey_refs.tsv` | literature survey on scanning unknown genes against disease single-cell data |
| `references/bahler_background.md` | Bähler lab background, links and key papers |
| `templates/notebook_sources/` | chapter sources 01–06 (percent format) |
| `templates/book/` | `_quarto.yml`, main page, literature page, process-map chapter and spec |

## Dependencies

Required: python ≥ 3.10 with anndata, numpy, pandas, scipy ≥ 1.11 (`stats.false_discovery_control`, axis-wise `wilcoxon`), scanpy (scores), matplotlib, seaborn, plotnine, itables. Genome-wide pseudobulk results from a DGE module for chapter 04.

Optional: nf-metro 0.7.2 for the process map.

## Gotchas

- You will want to call a lowly expressed gene "enriched" because its log2FC is large. Do not: the call needs the empirical p against matched controls as well.
- You will want to test nuclei as replicates. Do not: every contrast is per donor.
- You will want to report genes without hits as "not expressed" or "unchanged". Report them as *not assessed at this depth* when their tier is *low* or *not detected*.
- You will want to run a sex test with one minority-sex donor. Do not: the gate decides; the fallback is descriptive and has no p values.
- Dataset annotations are often older than HGNC: always run the previous-symbol mapping, and never use read-through or shared-locus genes as proxies.
- PubMed counts of short or ambiguous symbols (e.g. KIN, IK) are inflated; use the gene2pubmed columns and the ambiguity flag.
- With 100 controls the smallest empirical p is about 0.02, so the empirical p is a filter, not the FDR.

## Safety

The module reads the AnnData object and writes new files only under `workdir/<module>/` and `html_local/<book>/`. It never overwrites the project objects. Heavy steps run as Slurm jobs.

### Checklist

- [ ] Plan confirmed by the analyst (object, columns, conditions, axes, state pairs, sex column).
- [ ] Gene map with routes; unresolved genes listed; ortholog method recorded for non-human species.
- [ ] Detection tiers and matched controls written; control matching plot checked.
- [ ] All contrasts donor-paired or patient-level; FDR + empirical p + effect-size rule applied.
- [ ] Every DE result shown as volcano and MA plot.
- [ ] Sex gate run; test only if passed; fallback labelled descriptive.
- [ ] Ranking chapter: highlights only for genes with hits; compact table for the rest.
- [ ] Sketch first; full object only after approval.

## Agent Boundary

The agent confirms the plan, chooses the columns, state pairs and condition contrasts, and writes the interpretation. The library performs the mapping, pseudobulk aggregation, tests, calibration, gating and ranking.

## Integration with Bio Orchestrator

Trigger: a request to scan the Bähler (or another) under-studied gene list in a single-cell dataset. Chaining partners: the project conventions module (plan, objects, columns), the pseudobulk DGE module (genome-wide results for chapter 04), the HTML report style, figure style and nf-metro documentation modules, and the HPC module (Slurm jobs).

## Project 632 worked example

GSE286182 (54 microCT-graded IPF and control lung cores, 19 subjects), geosketch of 50,000 nuclei. Cell types `clusterName` (47 manuscript types), donor `meta_Subject`, core `sampleName`, condition `sample_group`, disease axis `disease_axis`, fine labels `cta_celltypist_HLCA`, sex `meta_Sex` (1 female control → sex gate fails). Transitional pairs: AberrantBasaloid vs ATII and vs Basal, AlvIntermediate vs ATII, Fibroblast_Fibrotic vs Fibroblast_Alveolar, MacProfibrotic vs MacAlveolar, VE_Venule-pb vs VE_Venule. Condition read-out from the patient-level glmGamPoi DGE and the core/patient-level fibrosis trend tests. Book `analysis/07_bahler_gene_scan/`. Next planned use: GSE135893 (both sexes; sex test expected to pass).

## Maintenance

Review when the Bähler gene list is updated (new file version in `data/`, keep the old one), when HGNC renames genes, or when the senescence/quiescence gene sets change. Staleness signals: many unresolved symbols, or the literature survey older than two years.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- Wood V et al. (2019) Open Biol 9:180241, doi:10.1098/rsob.180241
- Rodríguez-López M et al. (2023) eLife 12:RP88229, doi:10.7554/eLife.88229
- Hassan S et al. (2026) eLife RP113054, doi:10.7554/eLife.113054.1
- Squair JW et al. (2021) Nat Commun, doi:10.1038/s41467-021-25960-2; Yanai I et al. (2005) Bioinformatics, doi:10.1093/bioinformatics/bti042; Zhang MJ et al. (2022) Nat Genet, doi:10.1038/s41588-022-01167-z; Saul D et al. (2022) Nat Commun, doi:10.1038/s41467-022-32552-1; Wiecek AJ et al. (2023) Genome Biol, doi:10.1186/s13059-023-02963-4. Full list: `references/methods_survey_refs.tsv`.
