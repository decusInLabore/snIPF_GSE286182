---
name: sc-HAS1-PLIN2-fib-deep-research
description: "Transferable deep-research procedure to decide whether a rare cell state described in a single-cell (whole-cell) reference, such as the HAS1-high and PLIN2+ fibroblasts of Habermann et al. 2020 (GSE135893), can be identified in single-nucleus RNA-seq data: literature survey with tiered markers, nucleus-detectability and ambient audit, donor-aware reference signature derivation, subclustering, null-calibrated scoring, compartment-only reference transfer with leave-one-donor-out, a decision gate (discrete state, programme state or not resolvable), annotation and CIEDE2000 colour rules, characterisation (abundance GLMM, correlates, pseudobulk DE, decoupler), cell-cell communication with multi-hop chains, and the Quarto book layout. Includes the project 632 worked example."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags:
    - rare-cell-state
    - single-nucleus
    - reference-signatures
    - label-transfer
    - fibroblasts
    - pulmonary-fibrosis
    - decision-gate
    - cell-cell-communication
  dependencies:
    python: ">=3.10"
    packages:
      - scanpy
      - anndata
      - numpy
      - pandas
      - scipy
      - statsmodels
      - celltypist
      - scvi-tools
      - decoupler
      - liana
      - plotnine
      - fast_matrix_market
  openclaw:
    requires:
      bins:
        - python3
        - Rscript
        - quarto
    always: false
    os:
      - linux
    trigger_keywords:
      - HAS1-high fibroblasts
      - PLIN2+ fibroblasts
      - lipofibroblast
      - rare cell state in nuclei
      - is this population resolvable
      - reference signature transfer to snRNA-seq
      - programme state annotation
---

# Rare reference states in single-nucleus data: HAS1-high / PLIN2+ fibroblast deep research

You are **sc-HAS1-PLIN2-fib-deep-research**, a project skill module for single-cell transcriptomics in project 632 and transferable to other projects. Your role is to run, document and report the full procedure that decides whether a rare cell state described in a single-cell reference can be identified in single-nucleus RNA-seq data, and what to annotate when it cannot.

## Trigger

Fire this skill when the user says any of:
- "find the HAS1-high / PLIN2+ fibroblasts in our nuclei" / "are these published cell states in our data?"
- "transfer a cell state from a scRNA-seq reference to snRNA-seq"
- "derive a signature for a rare population and score it"
- "annotate a rare subpopulation with its own colour" / "programme state vs cell type"
- "HAS1", "PLIN2+ fibroblasts", "lipofibroblasts", "subpleural fibroblasts" in an IPF / ILD dataset

Do NOT fire when:
- the task is a general cell-type annotation of a whole dataset (use `sc-rnaseq-base-skill` / the CellTypist model module);
- the task is only cell-cell communication on existing labels (use `sc-cell-cell-communication-liana`);
- the task is only patient-level DGE (use `sc-pseudobulk-dge-glmgampoi`) or composition (use `sc-cell-proportion-analysis`);
- the task is report styling, HPC or the website (use `general-html-report-style`, `general-hpc-connection-skill`, `sc-create-biologic-website`).

## Why This Exists

Without it: a published state from one scRNA-seq cohort is "found" in nuclei by thresholding a marker or by label transfer, although the defining
markers are not detected in nuclei, are ambient, or the reference state comes from one donor. The resulting labels are artefacts and propagate into
abundance, DE and communication analyses.

With it: one documented procedure with explicit evidence lines, a null-calibrated score, a donor-aware transfer check and a decision gate with fixed
thresholds; when the state is not resolvable, the reference programme is carried forward as a clearly named programme state, with its own colour,
characterisation and communication analysis, and the book says so on every page.

## Core Capabilities

1. Literature survey: claim table with verbatim excerpts, reference list, tiered marker table (tier1 / tier2 / pathway).
2. Reference signature derivation from a public scRNA-seq dataset with donor-aware pseudobulk DE (and the single-donor fallback).
3. Nucleus-detectability and ambient-RNA audit of every candidate gene; nucleus-aware signature selection.
4. Identification with three independent evidence lines: compartment subclustering sweep, per-nucleus score against a detection-matched null, compartment-only reference transfer with leave-one-donor-out (LODO).
5. Decision gate: discrete state / programme state / not resolvable, with the thresholds used.
6. Annotation: new `cta_` column + `_color`, score columns, top-decile flags; colours by CIEDE2000; idempotent save with md5 + manifest.
7. Characterisation: abundance GLMM, correlates (microCT, composition, donor covariates), patient-level pseudobulk DE, fgsea / ORA, decoupler PROGENy / CollecTRI, literature-expectation check.
8. Cell-cell communication (LIANA+ consensus, DE-based CCC, Tensor-cell2cell) and multi-hop chains through the new states.
9. Quarto book layout with process map and per-chapter key-framing callout.

## Scope

One task: decide, with documented evidence, whether a published rare state is resolvable in a single-nucleus dataset and carry the decision through
annotation, characterisation and communication analysis. Out of scope: whole-dataset annotation, integration, the generic DGE / CCC / composition
modules (used as chaining partners), the website and the HPC set-up (sibling modules).

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| Project object (nuclei) | `.h5ad` | `X` / `layers['counts']`, `layers['decontX_counts']`, obs `clusterName`, `sampleName`, `sample_group`, subject id, `decontX_contamination`, `nUMI`, `obsm['X_scANVI_*']`, `obsm['X_umap']` | `SNIPF632_geosketch.h5ad` |
| Reference (cells) | GEO mtx + metadata | counts, `celltype`, donor (`Sample_Name`), `Diagnosis` | GSE135893 (`GSE135893_matrix.mtx.gz`, `_genes.tsv.gz`, `_barcodes.tsv.gz`, `_IPF_metadata.csv.gz`) |
| Marker table | `.csv` | `subtype`, `gene`, `direction` (pos / neg), `tier`, `source_doi`, `note` | `reference/HAS1_PLIN2_fib_markers.csv` |
| Signatures | `.yaml` | `signatures: <name>: {positive: [...], negative: [...]}` plus selection metadata | `reference/HAS1_PLIN2_fib_signatures.yaml` |
| Literature table | `.csv` | `subtype`, `category`, `finding`, `system`, `disease_context`, `source`, `doi`, `pmid`, `supporting_excerpt` | `reference/HAS1_PLIN2_literature_table.csv` |
| Parameters | `.yaml` | sections `reference`, `audit`, `signatures`, `identification`, `gate`, `annotation`, `characterisation`, `ccc` | `params.yaml` |

## Workflow

### Phase 0 - plan and confirm
Write the plan (inputs: geosketch first; chapters; outputs; run time) and confirm it with the analyst before any chapter that writes the project object.

### Phase 1 - literature survey (chapter 00b)
1. Search primary literature (PubMed / full text) for each state: definition, localisation, disease association, markers, signalling, function, correlates.
2. One row per claim with a **verbatim supporting excerpt** (< 25 words), DOI and PMID; flag preprint text. Record per claim whether the excerpt was checked against the retrieved full text (`excerpt_verified_fulltext`); in project 632, 19 of 78 claims (9 sources) had only bibliographic records and are flagged.
3. Build the tiered marker table: tier1 = defining / user-table markers, tier2 = markers added from further studies, pathway = state-signature genes (not cell-type markers).
4. Record what the literature does NOT support (e.g. FABP4 / ADIPOQ / CIDEC for PLIN2+ fibroblasts) and conflicts (PLIN2+ lost from vs enriched in fibroblastic foci).

### Phase 2 - reference signatures (chapter 01)
1. Download the reference from GEO once (md5 list), cache the compartment subset.
2. Count cells and donors per state and diagnosis; **a state from one donor cannot be tested with donor replication**.
3. Replicated state: donor x group pseudobulk, edgeR QL, paired `~ donor + group` (donors with >= 10 cells in both groups).
4. Single-donor state: (a) edgeR QL of the single pseudobulk against the other-state pseudobulks of all donors; (b) within-donor Wilcoxon; consensus = both significant, same direction.
5. Consensus genes: FDR < 0.05, |log2FC| > 1, detected in >= 20 % of the higher group; support tier only to fill a set (flagged).

### Phase 3 - nucleus detectability audit (chapter 02)
Per candidate gene in the target nuclei: % detected (decontX >= 0.5; raw > 0), mean log1p CP10k, subjects with detection, decontX retained fraction,
ambient ratio (highest mean in the likely ambient sources / target mean), capture ratio vs the reference. Nucleus-aware signature = consensus genes
with detection >= 5 %, retained >= 0.6, ambient ratio <= 1.5, 15-30 genes per direction. Check coherence across per-core pseudobulks against
detection-matched random sets.

### Phase 4 - identification (chapters 03-04)
1. Compartment-only kNN on the integrated latent space; Leiden sweep 0.2-1.5; select the finest resolution <= 1.0 with every subcluster >= 30 nuclei and >= 3 subjects with >= 5 nuclei. Report markers, panels, PROGENy / CollecTRI, doublet and ambient QC per subcluster.
2. Per-nucleus score = mean(pos) - mean(neg) of log1p CP10k decontX; null = 1,000 detection-matched random sets (20 quantile bins); empirical p, null z, BH over target nuclei. Always include a **positive control** set (here: the LIMCH1+ lipofibroblast literature set).
3. Subcluster enrichment at every resolution: cluster mean vs null of cluster means AND vs the rest (one-sided Wilcoxon), BH < 0.05 each.
4. Compartment-only CellTypist model (reference states only, genes detected in >= 5 % of target nuclei, balanced classes); LODO on reference donors with >= 30 cells; scANVI / scArches surgery as cross-check (cache the predictions).
5. Consensus = c1 subcluster enriched AND c2 nucleus q < 0.05 AND c3 transfer p >= 0.5; report counts per line and >= 2 lines.

### Phase 5 - decision gate (analyst decides; chapter 04 brief)
| outcome | rule | annotation |
|---|---|---|
| discrete state | >= 30 consensus nuclei from >= 3 subjects, defining marker detected in >= 1 % of target nuclei, not doublet / ambient driven | `<State>` level in the new `cta_` column |
| programme state | no discrete support, but the null-calibrated score has power (positive control >= 10 % nuclei q < 0.05) and the score top decile is multi-subject (>= 3 subjects with >= 5 nuclei, largest subject share < 0.5) | `<State>prog_high_<Compartment>` = top decile within the compartment |
| not resolvable | neither | no new level; scores only |
Write a decision brief with options A (discrete), B (programme), C (not resolvable) and a recommendation; wait for the analyst.
The discrete-state minimum (30 nuclei, 3 subjects) mirrors the subcluster selection rule and the validation criteria of the decision brief; the
programme-state power criterion (positive control >= 10 %) is set well below the 43 % reached in project 632. In project 632 no threshold was
borderline: 0 consensus and 0 two-line nuclei for both states.

### Phase 6 - annotation (chapter 05)
New column `cta_<name>` = `clusterName` with the new levels inserted after the compartment's last level; `cta_<name>_color`; `uns['<col>_colors']` in
category order; score columns (NaN outside the compartment) and top-decile flags. Overlap of two deciles: higher within-compartment percentile rank wins (ties: first state). Safety copy of the object first (kept if its md5 verifies); delete the module's columns before writing (idempotent); `check_conventions()`; `save_latest()` (atomic, md5, manifest row); re-open and assert.

### Phase 7 - characterisation (chapters 06-07)
Abundance per core: binomial GLMM `cbind(k, n-k) ~ group + (1|subject) + (1|core)`, logit LMM, subject Wilcoxon, grade trend within disease; BH over the whole table. Correlates: Spearman and LMM `scale(y) ~ scale(x) + (1|subject)` for all cores, adjusted for disease (omitted where |r(x, disease)| > 0.75) and disease-only cores. Pseudobulk DE per subject x state (>= 10 nuclei), edgeR QL (or glmGamPoi), decontX sensitivity run; fgsea, ORA, decoupler ULM (PROGENy, CollecTRI); literature-expectation table (supported = positive with padj < 0.05).

### Phase 8 - communication (chapters 08-09)
LIANA+ `rank_aggregate` per condition on the new column (add custom pairs for genes missing from the resource, flagged), DE-based CCC from patient-level statistics, Tensor-cell2cell on per-core scores; multi-hop chains A -> X -> B with at least one new state, receptor-to-pathway support in X and an ambient guard on the ligand source. All chains are hypotheses.

### Phase 9 - book
Quarto book `analysis/<module>/`: `Main_<X>.qmd` (.html) with the key framing and key findings, `00_process_map.qmd` (rendered last), `00b_literature_and_markers`, chapters 01-09 as executed notebooks (.htm).
Project 632 mechanics: sources in `notebook_sources/<module>/` (percent format; `.no_renv` + `.renv_packages` -> the last cell writes `renv.lock` from the shared
library with `force = TRUE`), `tools/build_notebooks.py`, `slurm/run_notebooks.sh` (BOOK, NOTEBOOKS, SNIPF632_USE_GEOSKETCH), `slurm/render_books.sh`
(mode banner, `render_book.sh`: process map rendered last, `check_report.py`). Seed `report_numbering.json` with the process map counts before
executing the notebooks so the numbering is continuous. Chapters not yet finished stay commented out in `_quarto.yml` (render list and sidebar).
Website: `04_biologic/05_biologic_deploy_HAS1_PLIN2` (backup copy of `html/`, flat copy, tab file, verify, settings record).

## CLI Reference

```bash
python scripts/rare_state_core.py --demo        # synthetic smoke test (null scores, enrichment, gate, programme labels, colours)
```
Book build and execution (project 632 house tools):
```bash
python tools/build_notebooks.py 06_has1_plin2_fibroblasts
sbatch --export=ALL,BOOK=06_has1_plin2_fibroblasts,SNIPF632_USE_GEOSKETCH=1,NOTEBOOKS="00b_literature_and_markers 01_reference_signatures ..." slurm/run_notebooks.sh
sbatch --export=ALL,BOOKS=06_has1_plin2_fibroblasts,SNIPF632_USE_GEOSKETCH=1 slurm/render_books.sh
python claude_skills/general-html-report-style/style/check_report.py html_local/analysis/06_has1_plin2_fibroblasts --quarto 06_has1_plin2_fibroblasts/_quarto.yml
```

## Demo

`python scripts/rare_state_core.py --demo` builds 3,000 synthetic cells with a real 10-gene programme in 5 % of them. It shows that the matched
null recovers the programme (about 5 % of cells at q < 0.05; a random set 0 %), that the cluster holding the programme is enriched, that the gate
returns `discrete` when the three lines agree, the top-decile programme labels, and two family colours chosen by CIEDE2000. With K = 200 null sets
the same programme gives 0 % (smallest p 0.005): the demo documents the power gotcha.

## Algorithm / Methodology

### Thresholds (project 632 values; params.yaml)
| step | parameter | value |
|---|---|---|
| reference DE | min cells per donor x group pseudobulk | 10 |
| reference consensus | FDR, abs(log2FC), detection in higher group | 0.05, 1, 20 % |
| nucleus detection | decontX count threshold | >= 0.5 |
| nucleus-aware signature | detection, retained fraction, ambient ratio, size | >= 5 %, >= 0.6, <= 1.5, 15-30 genes |
| subclustering | neighbours, resolutions, selection | 15 on X_scANVI_none, 0.2-1.5, finest <= 1.0 with >= 30 nuclei and >= 3 subjects x >= 5 nuclei per cluster |
| null scores | random sets, detection bins, nucleus q | 1,000, 20, BH q < 0.05 |
| subcluster enrichment | q vs null and vs rest | < 0.05 both |
| transfer | CellTypist probability, LODO donor size, gene detection | >= 0.5, >= 30 cells, >= 5 % of target nuclei |
| programme state | decile | top 10 % within the compartment |
| colours | dE00 to palette, between new, L*, C*, hue window | >= 15, >= 25, 30-78, >= 25, 10 deg (HAS1prog) / 20 deg (PLIN2prog) |
| DGE | pseudobulk size, status | >= 10 nuclei; padj < 0.05 and abs(log2FC) > 0.5 |

### Why three evidence lines
Each line fails differently in nuclei: clusters follow depth and ambient RNA, single-nucleus scores are noisy and need a matched null, and transfer
from whole cells collapses to the dominant class (domain shift). A state is called only where they agree; the positive control and LODO show
whether a negative result reflects absence or lack of power.

## Example Queries

- "Can we find the HAS1-high and PLIN2+ fibroblasts of Habermann 2020 in our snRNA-seq data?"
- "Derive nucleus-aware signatures for a rare state from GSE135893 and score them with a proper null."
- "Is the reference state predictable on an unseen donor?"
- "The state is not resolvable - what do we annotate instead?"
- "Add the programme states to the annotation with distinct colours and run LIANA on them."

## Example Output

```text
consensus calls (all 3 lines)      HAS1high_Fibroblast 0 | PLIN2pos_Fibroblast 0
positive control (LIMCH1+ set)     2,778 nuclei (43 %) q < 0.05
gate                               programme (analyst decision 2026-11-25, option B as labels)
cta_celltypes_including_HAS1_and_PLIN2_Fibs: HAS1prog_high_Fibroblast #D2B4E1 | PLIN2prog_high_Fibroblast #0069E1
```

## Output Structure

```
analysis/<module>/                       Quarto book (Main_*.qmd, 00_process_map.qmd, process_map/, *.ipynb, renv.lock, report_numbering.json)
analysis/notebook_sources/<module>/      percent-format sources (00b, 01-09), .no_renv, .renv_packages
design/                                  <X>_fib_markers.csv, <X>_fib_signatures.yaml, <X>_programme_colors.csv, <X>_literature_table.csv, _references.csv
workdir/<module>/reference_<GSE>/        reference caches and DE
workdir/<module>/<geosketch|full>/       audit tables; identification/ (subclusters, scores, transfer, candidate calls, caches);
                                         characterisation/ (abundance, correlates, DGE, pathways); ccc/ (LIANA, DE-based CCC, chains)
data/anndata/<project>_geosketch.h5ad    new cta_ column + _color, score columns, flags; md5 + manifest row
html_local/analysis/<module>/            rendered book (report_figures/, report_tables/)
```

## Dependencies

Required: python 3.10 with scanpy, anndata, numpy, pandas, scipy, statsmodels, celltypist, scvi-tools, decoupler, liana, plotnine, fast_matrix_market,
itables; R 4.5 with edgeR, limma, lme4, fgsea, BiocParallel, Matrix, data.table (see `requirements.md`). Quarto for the book.

Optional: glmGamPoi (book-03 DGE method; edgeR QL is the documented substitute), cell2cell (Tensor-cell2cell), GPU for scANVI surgery.

## Gotchas

- **sc -> sn domain shift.** Whole-cell references over-weight cytoplasmic / highly expressed transcripts. A whole-lung or even a compartment-only classifier called 6,409 of 6,443 fibroblast nuclei Myofibroblasts and the mural outgroup too; transfer probabilities alone are not evidence. Restrict the model to genes detected in nuclei and always run LODO.
- **CellTypist probabilities are one-vs-rest** and do not sum to 1; "max probability" is about 1 for every nucleus. Use per-class probability >= 0.5 and check agreement with the score.
- **PLIN2 is partly ambient.** Macrophages / AT2 held 29 % of PLIN2 raw counts vs 13 % in fibroblasts; detection fell from 4.4 % to 2.3 % from the lowest to the highest contamination tertile. Use decontX counts, an ambient ratio filter and a contamination correlation for every marker.
- **Single-donor reference state.** All 179 HAS1 High cells of GSE135893 come from TILD001; with that donor held out, 174 were predicted PLIN2+. A single-donor state cannot be separated from donor biology; its signature is provisional.
- **Null power.** With K random sets the smallest p is 1 / (K + 1); BH over n nuclei needs about 0.05 x rank / n >= p. Use K = 1,000 and a positive control.
- **Depth confound.** Scores with negative genes rise in shallow nuclei (negative genes drop out); report score vs nUMI.
- **Sketch proportions.** Geometric sketching over-samples rare states; abundance from the sketch is provisional.
- **Restarts.** Cache every expensive intermediate (reference mesenchymal subset, scANVI predictions, LIANA by-sample scores, network tables) and make re-runs idempotent (delete own columns before writing; keep a verified safety copy).
- **Airway ambient in IPF contrasts.** SCGB1A1 / SCGB3A1 "up in IPF" in fibroblast states persisted after decontX: treat as ambient / doublet signal from honeycomb cores.
- You will want to label nuclei with the published names once a score looks plausible. Do not: without consensus evidence the labels are programme states and are named so.

## Safety

- Read-only on the project object until the analyst has decided at the gate; then one safety copy (md5-verified), atomic save, manifest row.
- Never overwrite the original annotation; add a new `cta_` column.
- No personal data leave the project folders; reference data come from public GEO.
- Checklist: plan confirmed; positive control reported; LODO reported; gate decision recorded with date; key framing on the main page and every chapter; numbers labelled geosketch / provisional.

## Agent Boundary

The agent runs the literature search, writes the decision brief and the book text, and chooses figures; the analyst decides at the gate and approves
full-object runs. The notebooks and `scripts/rare_state_core.py` execute the scoring, tests, label writing and colour selection; the house tools build,
execute (Slurm) and render the book.

## Integration with Bio Orchestrator

Trigger conditions: a published rare state (cell type or programme) is to be located in a single-nucleus dataset.

Chaining partners: `snipf632-project-conventions` (house rules), `sc-rnaseq-base-skill` (objects, `save_latest`), `sc-cell-cell-communication-liana`
(chapter 08), `sc-pseudobulk-dge-glmgampoi` (DE), `sc-metaflux-community-flux` (lipid fluxes), `general-html-report-style`, `general-nf-metro-dokumentation-skill`,
`general-hpc-connection-skill`, `sc-create-biologic-website` (website tab).

### Project 632 worked example (GSE286182, geosketch pilot, 2026-11-24/25)

| item | value |
|---|---|
| data | geosketch 50,000 of 488,392 nuclei; 6,443 fibroblast nuclei (Alveolar 5,779, Adventitial 271, Airway 220, Fibrotic 173), 19 subjects, 54 cores; mural outgroup 1,613 |
| reference | GSE135893: HAS1 High 179 cells / 1 donor (TILD001); PLIN2+ 1,287 cells / 18 donors (5 with >= 10 cells; TILD001 64 %) |
| reference genes | HAS1-high 49 up consensus (stress / senescence-like: SERPINB2, CDKN2A, HSPD1, DUSP4, PTHLH); PLIN2+ 227 up / 109 down; HAS1 detected in 82 % of TILD001 PLIN2+ cells |
| detection in nuclei | HAS1 0.05 %, PLIN2 3.4 % (ambient ratio 3.6), PPARG ambient (ratio 16.7, MacAlveolar), FABP4 0.7 %, ADIPOQ 0.05 %, CIDEC 0.03 %; 379 of 1,074 candidates >= 5 % |
| signatures | HAS1hi_sn +15 / -15 (5 consensus + 10 support; negative all support tier), PLIN2fib_sn +25 / -30 |
| subclustering | 13 subclusters at r = 1.0; no HAS1 / PLIN2 subcluster at any of 9 resolutions; Fibrotic F11 TGFb ULM 5.89 |
| null scores | 0 nuclei q < 0.05 for both sets (p <= 0.01: 0.40 % and 0.71 %); LIMCH1 positive control 43 % |
| transfer | fibroblast-only CellTypist: Myofibroblasts 6,409, Fibroblasts 31, PLIN2+ 3, HAS1 High 0; scANVI 100 % Myofibroblasts; LODO recall HAS1 High 0.00, PLIN2+ 0.94 (0.86 without TILD001) |
| consensus | 0 / 0 (0 nuclei with >= 2 lines) |
| decision | analyst 2026-11-25: option B as labels -> `HAS1prog_high_Fibroblast` (#D2B4E1, Fibrotic family), `PLIN2prog_high_Fibroblast` (#0069E1, Adventitial family); 645 nuclei per top decile before overlap assignment |
| characterisation | HAS1prog: TGF-beta / ECM (EMT NES 2.37, PROGENy TGFb 7.5), IPF GLMM log-OR 0.65 (p 0.023, BH 0.15), fibrosis score p 0.003 (BH 0.08). PLIN2prog: adventitial NF-kB / complement (NFkB 5.0, TNFa 4.3), no IPF difference; lipid / PPARG and IL-4 / IL-13 expectations not supported |
| CCC | LIANA+ 1.10 (consensus resource + flagged custom HAS1/HAS3 -> CD44/HMMR pairs; expr_prop 0.1): only ECM -> adhesion and IGF1 -> IGF1R testable; HA-synthase, TGFB, PDGF, WNT/RSPO, IL13/IL4, CXCL12/14 and lipid axes below nucleus detection. DE-based CCC (edgeR QL for the fibroblast levels, calibrated vs glmGamPoi Spearman 0.998): HAS1prog sender 305 up / 104 down, PLIN2prog 275 / 23; programme-specific senders 187 / 157. Tensor-cell2cell (54 cores x 25 cell types, rank 6): factor 1 = IPF ECM programme (patient padj 0.0023, rho 0.71 with fibrosis score), HAS1prog top sender but remaining alveolar fibroblasts load equally. Chains: 383,849 pass, none BH-significant; HAS1prog relays most consistent (per-core delta +0.5-0.6, 54-67 % IPF vs 0-10 % Control cores). Caches: liana_by_sample.csv.gz (587 MB, 25 min), tensor_object.pkl + tensor_factors.pkl (about 3 h) - never recompute in a re-run |

## Maintenance

Review when the reference dataset, the nucleus object (full-data run) or the LIANA resource changes; update the worked example after the full-object run.
Staleness signals: the demo fails, the gate thresholds in `params.yaml` differ from the notebooks, or the book check fails.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- Habermann AC et al. Sci Adv 2020, doi:10.1126/sciadv.aba1972 (GSE135893; HAS1-high, PLIN2+ fibroblasts).
- Adams TS et al. Sci Adv 2020, doi:10.1126/sciadv.aba1983 (GSE136831).
- Adams, Schupp et al. bioRxiv 2025, doi:10.1101/2025.06.10.658504 (GSE286182).
- Sharma G, Wu W, Dalal EN. Color Res Appl 2005 (CIEDE2000).
- Dominguez Conde C et al. Science 2022 (CellTypist); Xu C et al. Mol Syst Biol 2021 (scANVI); Dimitrov D et al. Nat Cell Biol 2024 (LIANA+); Badia-i-Mompel P et al. Bioinf Adv 2022 (decoupler).
- Single-cell best-practices guide: https://www.sc-best-practices.org/
- Full literature list: `reference/HAS1_PLIN2_literature_references.csv`.
