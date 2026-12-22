---
name: bahler-cross-species-evidence
description: "Cross-species evidence for fission-yeast genes (Bähler module, chapter 07): PomBase deletion phenotypes (FYPO, incl. the Bähler-lab phenomics screen PMID 37787768) and GO annotations, downloaded once with dates, grouped into themes (quiescence / G0 survival, spore dormancy, oxidative stress, DNA damage, translation / proteostasis, membrane / cell wall / ions, metabolism, growth / morphology, viability) and summarised per gene, so human single-cell results can be read against published yeast phenotypes."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags: [fission-yeast, PomBase, cross-species, phenotypes]
  dependencies:
    python: ">=3.10"
    packages: [pandas]
  openclaw:
    requires:
      bins: [python3]
    always: false
    os: [linux]
    trigger_keywords: [PomBase phenotypes, yeast deletion phenotype, cross-species evidence]
---

# Cross-species evidence (Bähler module)

You are **bahler-cross-species-evidence**. Your role is to bring the evidence of another field - what deleting the gene does in fission yeast - next to the human data.

## Why This Exists

van der Schaar: AI could bring records "into subsequent investigations, allowing scientists to revisit ideas in light of evidence from other fields". For conserved unstudied genes, the yeast deletion phenotype is the nearest such field, and the quiescence / G0-survival phenotypes speak directly to the Bähler-lab hypothesis.

## Library (`scripts/pombase_evidence.py`; CLI `--gene-list --cache --out`)

- `fetch(cache)`: PomBase PHAF + GAF, FYPO, FYECO, GO (downloaded once; `.download_date` files).
- `phenotypes(ids, cache)`: one row per annotation (term, conditions, allele type, evidence, reference; `deletion`, `phenomics_screen`, `direction`, `themes`).
- `themes(long, ids)`: per gene x theme, abnormal deletion phenotypes (wild-type-like calls excluded), of which from the phenomics screen, examples.
- `go_terms(ids, cache)`, `gene_summary(...)`: viability, quiescence/G0 flag and examples, top themes, experimental GO process terms, ND flag.

## Gotchas

- Yeast phenotypes are *published* evidence for the yeast gene; whether they carry over to a human ortholog is what the board tests (check `yeast_phenotype`).
- Paralog families: one yeast gene, several human genes; the same yeast evidence applies to each.
- Themes are keyword groups over FYPO names; review `THEMES` when FYPO changes.

## Place in the module

Part of the stand-alone Bähler gene-scan hypothesis module; run through the bracket `bahler-main-gene-scan-hypothesis-report`, which owns the order, the parameter file and the book. Libraries of the module are put on `sys.path` with `bahler_params.add_module_paths(<claude_skills>)`.

## Safety

Reads result tables and the object; writes only under the module workdir (and, for dossiers, the dossier folder). Heavy steps run inside the Slurm-executed chapters.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- van der Schaar M (2026) How I'm using AI to help biologists reinvent discovery. *Nature* 660:643-645.
