---
name: bahler-function-hypotheses
description: "Hypothesis board for a gene-list scan (Bähler module, chapter 08): calibrated guilt-by-association themes (cell-type-centred donor pseudobulks, top partners, GMT over-representation, random-gene annotation rate) and, per top-ranked gene, competing explanations (quiescence, senescence, disease state, composition, ambient RNA, identity, single donor, gene-specific function) each with predictions from a fixed check vocabulary; statuses (alive / favoured / weakened) change only by check outcomes and every change is logged; drafted function hypotheses enter as speculative."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags: [single-cell, hypothesis-generation, competing-explanations, co-expression]
  dependencies:
    python: ">=3.10"
    packages: [numpy, pandas, scipy, pyyaml]
  openclaw:
    requires:
      bins: [python3]
    always: false
    os: [linux]
    trigger_keywords: [hypothesis board, competing explanations, function hypotheses, guilt by association]
---

# Function hypotheses and the hypothesis board (Bähler module)

You are **bahler-function-hypotheses**. Your role is to keep competing explanations for each highlighted gene alive, each with a prediction that data can test.

## Why This Exists

van der Schaar asks for tools that "keep competing explanations alive as evidence shifts" and "identify what existing observations cannot establish". One favourite explanation per gene hides the rival that would have been cheaper to test.

## Board (`scripts/board.py`)

- `build(ranking, evidence, top_n, dataset)`: explanation kinds by rule from the gene's hits (every gene: quiescence, senescence, single donor; condition / trend / transitional hit: disease state, composition, ambient; cell-type hit: identity, ambient). Each explanation carries checks from `CHECKS` with `if_passes: supports|contradicts` (`DESIGN`).
- `add_function_hypotheses(board, proposals)`: gene-specific mechanisms (e.g. drafted from the evidence pack); need >= 1 support pointer; checks outside the vocabulary are kept as "not runnable on existing data".
- `apply_checks(board, results, run_label)`: writes outcomes; status rule: favoured needs >= 1 supporting check that can *decide* the explanation and no contradiction; contradicted and never supported -> weakened; else alive. Logged in `history`; speculative -> proposed only when a check on this dataset's measurements supports it. Nothing is deleted.
- `CHECK_CLASS` / `deciding(kind, check)`: checks are `state` (a biological prediction tested here), `artefact` (ambient, composition, one donor) or `prior` (yeast phenotype, co-expression annotation). A biological explanation is decided only by a `state` check; a technical rival only by its `artefact` check. Robustness and prior support are recorded but leave the explanation alive.
- `to_table`, `checks_table`, `save`, `load`.

## Co-expression (`scripts/coexpression.py`)

`run(Mc, candidates, gmt_paths, n_partners=100, n_null=200)`: Mc = cell-type-centred donor pseudobulk log2 CPM (genes with mean >= 1). Pearson partners, hypergeometric ORA (15-500 genes, BH within gene), and the fraction of 200 random genes with any set at padj < 0.05. A theme is evidence only beyond that rate or in agreement with the gene's own hits.

## Gotchas

- Never promote an explanation by judgement; only `apply_checks` moves status.
- Passing the robustness checks (leave-one-donor-out, ambient, fine label) shows the hit is real, not why it happens; that is why they cannot favour a biological explanation (found in the first run of project 632: 13 of 15 drafted function hypotheses were 'favoured' on robustness alone).
- Two explanations can both be favoured (e.g. disease state and quiescence): that is information, not a contradiction.
- About half of random genes get some annotation; read themes against the calibration first.

## Place in the module

Part of the stand-alone Bähler gene-scan hypothesis module; run through the bracket `bahler-main-gene-scan-hypothesis-report`, which owns the order, the parameter file and the book. Libraries of the module are put on `sys.path` with `bahler_params.add_module_paths(<claude_skills>)`.

## Safety

Reads result tables and the object; writes only under the module workdir (and, for dossiers, the dossier folder). Heavy steps run inside the Slurm-executed chapters.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- van der Schaar M (2026) How I'm using AI to help biologists reinvent discovery. *Nature* 660:643-645.
