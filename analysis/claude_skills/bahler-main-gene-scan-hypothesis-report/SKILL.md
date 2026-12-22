---
name: bahler-main-gene-scan-hypothesis-report
description: "Bracket skill of the stand-alone Bähler gene-scan hypothesis module: scan a list of conserved but unstudied ('priority unstudied') genes - by default the bundled Bähler-lab fission-yeast list via human orthologs - against an annotated single-cell / single-nuclei RNA-seq object, then turn the hits into hypotheses following van der Schaar (Nature 660, 643-645, 2026): notice observations outside the question, keep competing explanations alive on a hypothesis board, run the checks the existing data allow and revise the board by rule, state transformative potential with verbatim-verified citations, propose discriminating public-data tests, keep a ledger of set-aside paths and null results with minimum detectable effects, and carry per-gene dossiers across datasets. Orders the eight bahler-* modules, the analyst decisions, the Slurm runs, the optional language-model drafting steps and the Quarto book. Does not depend on the discovery-* modules."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags: [single-cell, understudied-genes, hypothesis-generation, bracket, quarto-book]
  dependencies:
    python: ">=3.10"
    packages: [anndata, numpy, pandas, scipy>=1.11, scanpy, matplotlib, seaborn, plotnine, pyyaml]
  openclaw:
    requires:
      bins: [python3, quarto]
    always: false
    os: [linux]
    trigger_keywords:
      - Bähler gene scan
      - Bahler hypothesis scan
      - orphan gene hypotheses
      - priority unstudied genes hypotheses
      - why do these unknown genes change
---

# Bähler gene scan with hypothesis generation (bracket)

You are **bahler-main-gene-scan-hypothesis-report**, the bracket of the Bähler module. Your role is to run the module in the right order, ask the analyst at the decision points, and stop where a human judgement is required. You contain no statistics of your own.

## Trigger

**Fire when the user says any of:** "run the Bähler gene scan (with hypotheses)", "scan the priority unstudied genes in this dataset and tell me why they change", "transfer the Bähler module to project X", "update the gene dossiers with dataset Y".

**Do NOT fire when:** only the statistics are wanted (load `bahler-gene-scan-core`), or the dataset is not annotated with cell types and donors.

## Why This Exists

- **Without it**: a gene scan stops at "where and when"; explanations are written as prose, rivals are forgotten, null results are lost, and every new dataset starts from zero.
- **With it**: every hit gets competing explanations with checkable predictions, the checks run in the data at hand, the board is revised by rule, and per-gene dossiers carry the state of knowledge to the next dataset.

## Module map (stand-alone; copy these eight folders)

| module | chapters | role |
|---|---|---|
| `bahler-gene-scan-core` | 01-06 | gene list, mapping, detection, matched controls, cell types, states, conditions, sex (gated), ranking |
| `bahler-cross-species-evidence` | 07 | PomBase deletion phenotypes (incl. Bähler phenomics screen) and GO, grouped into themes |
| `bahler-observation-harvest` | 07 | six sweeps for patterns outside the original question; analyst verdicts kept across runs |
| `bahler-function-hypotheses` | 08 | calibrated co-expression themes; the hypothesis board (rival explanations, checks, status rule) |
| `bahler-discriminating-tests` | 09, 09b, 10 | tier-1 checks in existing data; tier-2 re-tests in independent cohorts (local reference h5ad, read only); remaining public-data proposals |
| `bahler-transformative-potential` | 10 | Europe PMC cache; verbatim quote verification of drafted consequences |
| `bahler-gene-dossier-and-ledger` | 11-12 | ledger (nulls with MDE, set-aside paths), evidence-tier audit, living gene dossiers |
| `bahler-main-gene-scan-hypothesis-report` | all | this bracket: order, params loader, book templates, drafting prompts |

## Workflow

**Stage 0 - plan and confirm** with the analyst: object (sketch first), columns (cell type, donor, sample, condition and levels, sex, fine label, phase, disease axis), layers (raw counts, lognorm, ambient-corrected), genome-wide result files, transitional pairs, gene sets, dossier folder, top-N for the board, and whether the language-model drafting steps may run.

**Stage 1 - parameters.** Copy `templates/params.example.yaml` to `<repo>/design/<ID>.bahler_hypothesis_scan.yaml` and fill it. Copy `templates/book/` (including hidden files and `process_map/`, whose renderer scripts are bundled) to `analysis/NN_bahler_hypothesis_scan/` and the chapter sources (`bahler-gene-scan-core/templates/notebook_sources/01-06`, `templates/notebook_sources/00b, 07-12`) to the project's notebook sources; set the params path in each chapter.

**Porting the chapters.** The module's statistics live in the eight skill folders and need only the parameter file. The chapter sources also call a thin project helper layer (in project 632: `analysis/lib/snipf632.py`, star-imported in the notebook header). A new project must provide these names with the same meaning:

| name | role |
|---|---|
| `setup_chapter(name)` | Agg backend, figure/table numbering, returns (design, samples) |
| `load_input(design, root, use_geosketch)`, `geosketch_mode()`, `object_note(adata, use_gs)` | load the object (sketch or full) and say which one |
| `table_show(df, base, text, init=False)`, `fig_show(fig, base, text)`, `show(md)`, `gg_save` | numbered tables (DT) and figures (png + pdf) with legends |
| `rn_save_fig`, `rn_dropdown_figures`, `rn_dropdown_tables` | figure files and drop-down groups |
| `ROOT`, `WORK`, `V2WORK`, `safe()` | project root, workdir, file-name sanitiser |

A notebook builder that prepends environment cells is project-specific too: if it reads a `.no_renv` marker (as in 632), copy `templates/notebook_sources/.no_renv` along with the sources.

**Full object without a project-wide refresh (chapter 00b).** If the full object lacks annotations that only the sketch carries (fine label, disease axis, grades) or the genome-wide DGE / trend results exist only for the sketch, chapter `00b_full_inputs` computes them from the full object with the same methods and writes them under `<workdir>/full/inputs/`. The params block `mode_overrides: {full: {...}}` points `obs_inputs` and `genome_wide_results` there, and every chapter joins the columns in memory (`bahler_params.add_obs_inputs`). The object file and the project's other books stay unchanged. On the sketch, chapter 00b does nothing.

**Stage 2 - run A (Slurm):** chapters 01-08. Chapter 08 writes `evidence_pack.json`.

**Stage 3 - drafting 1 (optional, model):** gene-specific function hypotheses from the evidence pack only (`templates/prompts/function_proposals.md`) -> `function_proposals.yaml`. Each proposal must cite evidence-pack items and use the check vocabulary; it enters as *speculative*.

**Stage 4 - run B (Slurm):** chapters 08 (board with proposals), 09 (checks, board revised), 10 (literature cache).

**Stage 5 - drafting 2 (optional, model):** transformative-potential consequences from the cached abstracts only (`templates/prompts/transformative_statements.md`) -> `transformative_statements.yaml`. Verified in chapter 10 by plain string match; unverified quotes are rejected.

**Stage 5b - re-tests (Slurm, optional):** if the params name a `tier2_reference`, chapter 09b re-tests the open and favoured explanations there (project 632: 280k-cell reference, 3 layers, peak 21 GB, 4 min; request 64 GB; the reference is read only and md5-checked). Run it after 09 and before 10.

**Stage 6 - run C (Slurm):** chapters 10, 11, 12. **Stage 7 - review (optional, model):** an independent red-team review of `board.tsv` and `tier1_check_results.tsv` (`templates/prompts/board_review.md`) -> `board_review.md`; re-run chapter 11. **Stage 8 - render** (`render_book.sh`, process map last), house report check. On the very first render of a new book the check reports duplicate figure / table numbers: chapters number from a registry of the chapters before them, and the process-map page (first in the book, rendered last) is registered only by that first render. Re-run the chapters once, then render again. If the project writes a mode banner (`_mode_banner.html`, included on every page), add the new book to the banner tool.

**Stage 9 - analyst decisions:** verdicts on observations (`observations.tsv`), which proposed tests are worth pursuing, full-object run.

## Analyst decisions

| when | decision |
|---|---|
| stage 0 | object, columns, contrasts, drafting allowed |
| after run A | keep / explain / dismiss per observation (re-run keeps verdicts) |
| after run C | which explanations to pursue; which tier-2 datasets to obtain |
| always | the module proposes; it never chooses an experiment |

## Model use (cost)

Statistics, checks, verification and the status rule are deterministic code. A language model is used only for (1) drafting gene-specific function hypotheses, (2) drafting transformative-potential consequences from cached abstracts, (3) one independent review of the board - each bounded to the top-N genes and to supplied inputs. Drafted text is labelled (`drafted_by`), enters as *speculative*, and is promoted only by a check on measured data or a verified quote.

## Gotchas

- You will want to call an explanation "confirmed" when a check passes. Do not: a pass moves it to *favoured*; rivals stay on the board.
- You will want to delete weakened explanations. Do not: they move to the ledger with the check that weakened them and what would reopen them.
- When copying a book or its notebook sources, copy the hidden files too (`cp -a src/. dst/`). In a project whose notebook builder reads a `.no_renv` marker, a missing marker adds a `renv::restore()` cell to every chapter; under rpy2 that cell can run for hours without output (seen 2026-12-21, project 632).
- You will want to cite a paper from memory. Do not: only quotes found verbatim in the cached abstract are kept.
- Checks are one pre-specified test each (nominal alpha); they never replace the genome-wide calls of the core chapters.
- The tier-2 catalogue lists accessions to be confirmed by the analyst before any download. Check what a local reference object actually holds before naming its cohorts.

## Safety

Reads the object and result tables; writes only under the module workdir, the dossier folder and the book output. Every computation runs as a Slurm job. Dossiers hold results only; sharing them across projects is the analyst's decision.

## Project 632 worked example

Book `analysis/10_bahler_hypothesis_scan` (geosketch, 50,000 nuclei, GSE286182), params `design/SNIPF632.bahler_hypothesis_scan.yaml`, outputs `workdir/10_bahler_hypothesis_scan/geosketch/`, dossiers `workdir/bahler_gene_dossiers/`. Book 07 is the unchanged baseline.

First run (2026-12-21, geosketch; Slurm, 16 cpus / 160 GB; each chapter 1-5 min, whole module about 35 min of compute):

- 155 assessable genes; 28 with >= 1 significant hit; board for the top 15: 104 explanations, about 200 checks.
- PomBase: 128 yeast genes, 2,956 phenotype annotations (1,618 from the phenomics screen); 62 genes carry a G0 / stationary-phase survival phenotype - a base rate, not a signal.
- Co-expression: candidate genes annotated no more often than random genes (0.26 vs 0.31), so themes count only where they match a gene's own hit context.
- After the checks (final rules): 3 favoured, 72 alive, 29 weakened. Favoured: TTLL7 as an ATI identity marker (power-aware), BICC1 disease state in capillary endothelium, ARSJ quiescence in ATII (one G0-arrest contrast). All weakened explanations are technical rivals (13 single donor, 11 ambient, 5 composition); the 15 drafted function hypotheses stay alive.
- Drafting (Fable) steps 1-2: 15 function hypotheses for 11 genes, all pointers resolved; 34 consequences, 33 quotes verified verbatim, 1 rejected to the ledger.
- Ledger: 1,195 null gene x cell-type results with MDE (68 % could not have detected a 2-fold change), 80 low-detection genes, 29 weakened explanations.
- Drafting (Fable) step 3: independent review of 10 points; 5 led to code changes, 3 were confirmed and documented, 2 are left to the analyst (`board_review_response.md`).
- Tier-2 re-tests (2026-12-22, chapter 09b): three whole-cell cohorts in project 578's object (GSE136831 28/14, GSE135893 9/12, GSE128033 7/8 Control/IPF donors), read in place, md5 unchanged; 4 min, peak 21 GB. 76 explanations re-tested with 122 checks. After the review fixes: 7 favoured, 66 alive, 31 weakened (re-tests moved 5 to favoured, 2 to weakened, 1 back to alive). Favoured: BICC1 disease state (VE_CapGen); ARSJ quiescence, senescence and disease state in ATII (rivals favoured together, left to the analyst); BLVRB disease state in ATII (all three cohorts); KCNAB2 identity (ncMonocyte); DIP2C quiescence (VE_CapGen).
- Drafting (Fable) step 4: independent review of the re-tests. It found 7 rule errors (null favouring a technical rival, trend accepted as the effect, fine-label check duplicating the condition check, artefact checks promoted to deciding by translation, no empirical gate on state checks, loose identity bound, ambient layer unused); all fixed, cutting the newly favoured from 16 to 5 (`tier2_review_response.md`).
- Added 2026-12-22 (analyst go-ahead): within-donor joint G0 + SenMayo model (quiescence vs senescence), composition re-test within reference Leiden sub-states, and the full-object run. Geosketch with the new tests: 11 favoured, 60 alive, 33 weakened. Joint-model coefficients on the sketch were tiny (about +0.01 log expression per SD) with p near 0.05.
- Full object (488,392 nuclei; chapter 00b 18 min, CellTypist labels identical to the sketch's on all shared nuclei, disease axis rho 0.70 with the sketch axis, DGE logFC rho 0.72 and 4,634 vs 1,553 significant gene x cell-type pairs): 5 board genes changed (CRYM, HTRA1, HTRA4, TMEM150B, UBTD1 in; CPA3, CYSTM1, DHRS3, FAM102B, KCNAB2 out). Fable drafted 9 proposals for new genes / new contexts (18 of 24 accepted in all) and remapped the 34 consequences (16 kept after an id check against both boards, 14 new; 29 of 30 quotes verified). Board: 19 favoured, 58 alive, 44 weakened. Peak memory 56 GB (00b-02), 24 GB (08-12); total about 1 h on 32 CPUs.
- Minimum effect size (analyst decision 2026-12-22): with about 10x more nuclei the joint model reached significance on coefficients of +0.005 per SD, so pass / fail now also need |coefficient| >= `joint_min_coef` (0.1 log expression per SD). Result: no joint-model call passes on either object; in the cohorts only DHRS3 (Basal, SenMayo) does. Board after the floor: geosketch 8 favoured, 65 alive, 31 weakened; full object 16 favoured, 63 alive, 42 weakened.
- Lessons built into the code: *favoured* needs a deciding check (first draft let robustness checks favour 13 of 15 function hypotheses); the effect-present rule for persistence checks and the power-aware identity check (from the review); the quiescence theme is matched on the phenotype name only; copy hidden files with the book.

## Citations

- van der Schaar M (2026) How I'm using AI to help biologists reinvent discovery. *Nature* 660:643-645.
- Rodríguez-López M et al. (2023) *eLife* 12:RP88229 (phenomics screen in PomBase, PMID 37787768); Wood V et al. (2019) *Open Biol* 9:180241.
