---
name: bahler-transformative-potential
description: "Transformative potential for the Bähler module (chapter 10): Europe PMC cache of titles and abstracts per gene and context, and verification of drafted consequences (reinterpret / other systems / contradicts) by plain verbatim string match of the quote against the cached abstract; unverified statements are rejected to the ledger; no novelty score."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags: [literature, verification, hypothesis-generation]
  dependencies:
    python: ">=3.10"
    packages: [pandas, pyyaml]
  openclaw:
    requires:
      bins: [python3]
    always: false
    os: [linux]
    trigger_keywords: [transformative potential, what would change if true, verify quotes]
---

# Transformative potential (Bähler module)

You are **bahler-transformative-potential**. Your role is to state what would change in biology if an explanation were true, with citations that are checked character for character.

## Why This Exists

van der Schaar: "novelty only measures how different a suggestion is from existing knowledge"; "the more important question is about transformative potential. What would change in biology if the hypothesis were true?"

## Library (`scripts/literature.py`; CLI `fetch` / `verify`)

- `fetch(genes, contexts, cache, max_records)`: one Europe PMC query per gene and per gene x context; records cached as `PMID_<id>.json`, query index `queries.json`.
- `verify(statements, cache)`: each statement needs `pmid` + `quote`; kept only if the normalised quote is a substring of the cached title + abstract. `read` is `abstract` (full texts are not fetched).

Drafting (optional, model; prompt in the bracket `templates/prompts/transformative_statements.md`) reads only the cache. Classes: `reinterpret`, `other_systems`, `contradicts`. At most 3 per gene; zero is acceptable.

## Gotchas

- Never cite from memory; a reconstructed quote fails verification by design.
- The quote is published evidence; the consequence itself stays *proposed*.

## Place in the module

Part of the stand-alone Bähler gene-scan hypothesis module; run through the bracket `bahler-main-gene-scan-hypothesis-report`, which owns the order, the parameter file and the book. Libraries of the module are put on `sys.path` with `bahler_params.add_module_paths(<claude_skills>)`.

## Safety

Reads result tables and the object; writes only under the module workdir (and, for dossiers, the dossier folder). Heavy steps run inside the Slurm-executed chapters.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- van der Schaar M (2026) How I'm using AI to help biologists reinvent discovery. *Nature* 660:643-645.
