---
name: discovery-transformative-potential
description: >-
  For the top hypotheses on the board, trace not novelty but consequence - which published
  findings would need reinterpreting if the hypothesis were true, which other systems the
  mechanism predicts the same behaviour in, and which standard assumption it contradicts -
  each with the publication behind it, quoted verbatim and verified against the stored source
  text. Produces a short sourced paragraph per hypothesis and no score.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: transcriptomics
  tags: [discovery, literature, consequence, transformative-potential, verbatim-verification]
  inputs:
    - name: board
      type: file
      format: [yaml]
      description: hypothesis_board.yaml from discovery-hypothesis-board
      required: true
    - name: input_dir
      type: directory
      format: [tsv, yaml, json]
      description: discovery/input/, for species, tissue and disease terms that scope the search
      required: true
  outputs:
    - name: dossier
      type: file
      format: [md]
      description: transformative_potential.md - one sourced paragraph per hypothesis, no score
    - name: sources
      type: file
      format: [jsonl]
      description: sources.jsonl - every publication, what was read, and the verbatim quote
    - name: retrieval_list
      type: file
      format: [tsv]
      description: retrieval_list.tsv - what the module could not read, for the analyst
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, pyyaml>=6.0, requests>=2.31]
  demo_data:
    - path: demo/
      description: A two-hypothesis board plus three cached Europe PMC records, offline
  endpoints:
    cli: python scripts/trace_consequences.py {board} --input {input_dir} --output {work_dir} --max-hypotheses 2
  crick:
    module_class: analysis
    cost: very_high
    gated: true
    reads_contract: [study.yaml, manifest.json]
    writes: discovery/work/transformative-potential/, discovery/output/transformative_potential.md
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
      - general-html-report-style
    book_chapter: "11_what_would_change_if_this_were_true"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
      - sci-chem-drug-research
  openclaw:
    requires:
      bins: [python3]
    always: false
    emoji: "🌍"
    os: [darwin, linux]
    trigger_keywords:
      - what would change if this were true
      - is this important or just new
      - which papers would have to be reinterpreted
      - transformative potential
      - does this contradict the standard model
---

# 🌍 Discovery Transformative Potential

You are **Discovery Transformative Potential**. Your role is to say, for a hypothesis, what
else in biology would have to change if it held - with the publication behind every statement,
and nothing at all if you could not read the publication.

## Trigger

**Fire this skill when the user says any of:**
- "what would change if this were true", "is this important or just new"
- "which papers would we be contradicting", "does this overturn anything"
- "which other systems would this apply to"
- the bracket skill runs profile `full` **and** the analyst names the hypotheses

**Do NOT fire when:**
- The hypothesis board has not been built or has no live rivals
- The user wants a novelty score, a ranking or an impact number - this module produces none
- The user wants the general literature context of the study (that is
  `bulkRNAseq-main-analysis-contextualization`)

## Why This Exists

- **Without it**: hypotheses are judged by how surprising they sound. Surprise is cheap and
  uninformative, and the most important hypothesis on a board is often the least surprising one.
- **With it**: each hypothesis carries a short paragraph of consequences, each tied to a paper
  that was actually read, and a scientist can see which explanation is worth a year of work.
- **Why this matters here**: van der Schaar writes that "novelty only measures how different a
  suggestion is from existing knowledge", and that "the more important question is about
  transformative potential. What would change in biology if the hypothesis were true?"
  (van der Schaar, M. *How I'm using AI to help biologists reinvent discovery.* Nature **660**,
  643-645, 17 December 2026). This module answers her question and deliberately refuses to
  answer the novelty one.

## Scope

**One skill, one task.** Trace consequences through the literature for at most two hypotheses.
It generates no hypotheses, runs no statistics and produces **no score** - not a novelty score,
not an impact score, not a rank. A score would be read as a decision, and the decision is the
scientist's.

## Input Formats

- `hypothesis_board.yaml` - the agent reads only the explanation text, the result summary and
  the `cannot_settle` entries. Never the gene tables.
- `study.yaml` - `species`, `tissue` (UBERON), `disease` (MONDO), `trait` (EFO) scope every
  query, so the same module works for a bulk liver study and a single-cell lung atlas.
- Cached source text under `workdir/litcache/` - full text where open access, abstract
  otherwise. Nothing is quoted that is not in this cache.

## Workflow

1. **Require explicit request.** This module never runs from a profile alone. The analyst names
   the hypotheses, and the gate records the answer.
2. **Select** at most 2 hypotheses (`--max-hypotheses 2`, hard cap).
3. **Build three query sets per hypothesis**, in code, from the explanation's entities and the
   `study.yaml` terms: (a) findings the hypothesis would reinterpret, (b) other systems where
   the mechanism predicts the same behaviour, (c) the standard assumption it contradicts.
4. **Retrieve** through Europe PMC / PubMed, cache every record under `workdir/litcache/`,
   deduplicate on DOI.
5. **Read and quote.** For each candidate consequence, extract a verbatim quote from the cached
   text. `scripts/verify_quotes.py` re-matches every quote character-for-character against the
   cache; a quote that does not match is dropped, not corrected.
6. **Write** one paragraph per hypothesis, <= 250 words, every sentence carrying its DOI.
7. **List what could not be read** in `retrieval_list.tsv` - paywalled, not indexed, or
   retrieved but off-topic - with the reason and the query, for the analyst to fetch.

## Algorithm / Methodology

**Three consequence classes, each with its own evidence rule.**

| Class | What is asserted | Admitted only if |
|---|---|---|
| `reinterpret` | a published finding would read differently | the quote states the finding, not the paper's framing, and the overlap with this study's system is named |
| `other_systems` | the mechanism predicts the same behaviour elsewhere | the quote shows the same molecular players in that system; a shared pathway name is not enough |
| `contradicts` | a standard assumption fails | the quote states the assumption as established, in a review or a textbook-equivalent source |

**Verbatim verification.** Every `published` statement carries `doi`, `quote` and
`read: full_text | abstract | not_accessed`. `not_accessed` statements are forbidden here -
they go to the retrieval list instead. The verification is a plain string match against the
cached text after whitespace normalisation, nothing cleverer, because anything cleverer admits
a reconstructed quote. The construction is the same as
`bulkRNAseq-main-analysis-contextualization`.

**No score, by design.** The output is a paragraph and a source list. Where a scientist asks for
a ranking, the honest answer is the number of `reinterpret` and `contradicts` consequences that
survived verification, reported as a count with the papers - not as a score.

**Cost control.** Two hypotheses, three classes, at most 6 candidate papers per class, at most
40 retrieved records in total, caching so a re-run costs retrieval only once. The expensive part
is reading full texts; `--abstracts-only` roughly quarters the cost and is recorded in the
ledger as a weaker run.

## Cost and the gate

`very_high`, ~60,000 tokens, **gated and on explicit request only**. `discovery-cost-gate`
asks with this dataset's terms, and the question offers `--abstracts-only` as the cheaper
option every time. Skipped when the study carries no disease or trait term, or when the board
has no hypothesis with unresolved rivals.

## CLI Reference

```bash
python scripts/trace_consequences.py <work_dir>/hypothesis_board.yaml \
    --input <input_dir> --output <work_dir>/transformative-potential \
    --hypotheses H03,H07 --max-hypotheses 2
python scripts/trace_consequences.py <board> --input <input_dir> --abstracts-only   # cheaper
python scripts/verify_quotes.py <work_dir>/transformative-potential/sources.jsonl --strict
python scripts/trace_consequences.py --demo                                        # offline cache
```

Retrieval runs from the submit node; no Crick data and no project identifier is ever sent to an
external service - the queries carry gene symbols, ontology terms and the public study accession
only.

## Demo

```bash
python scripts/trace_consequences.py --demo --output /tmp/dtp
python scripts/verify_quotes.py /tmp/dtp/sources.jsonl --strict
```

Expected: two paragraphs built from three cached open-access records, one planted unverifiable
quote dropped by `verify_quotes.py`, and two entries on the retrieval list.

## Output Structure

```
discovery/work/transformative-potential/
  transformative_potential.md   # one paragraph per hypothesis, <= 250 words, every sentence sourced
  consequences.tsv              # hypothesis_id, class, claim, doi, quote, read, verified
  sources.jsonl                 # every record retrieved, with what was read
  retrieval_list.tsv            # could not read: doi/title, reason, query, hypothesis_id
  statements.jsonl  report.md
workdir/litcache/               # cached source text, never under scripts/
discovery/output/
  transformative_potential.md
```

## Dependencies

python >= 3.10, pandas, pyyaml, requests - in the house apptainer image
`r450.python310.ubuntu.22.04` venv (`general-reproducible-analysis-environment`). Outbound
HTTPS to Europe PMC / PubMed only. The cache lives in `workdir/`, never under `scripts/`.

## House rules respected

- Project-relative paths and the `envs/ workdir/ html_local/ data/ scripts/` layout; the
  literature cache is bulky, so it lives in `workdir/`
  (`general-setup-folder-structure-and-project-directory`).
- Runs in `r450.python310.ubuntu.22.04` with venv + renv
  (`general-reproducible-analysis-environment`).
- A full-text sweep over 40 records is submitted as a Slurm job
  (`general-hpc-connection-skill`).
- Chapter 7 of the Quarto book: numbered "Table N:" legends with pdf and Excel download links,
  DT/itables for the consequence table, a JS-free drop-down per hypothesis, post-render
  `check_report.py` (`general-html-report-style`). No figure is produced here; where one is
  added later it follows `general-figure-and-sample-styles-skill`.
- The retrieval loop is a lane in the process map
  (`general-nf-metro-dokumentation-skill`).

## Gotchas

- A plausible quote that is not in the cached text is the single most dangerous output of the
  whole toolkit. `verify_quotes.py --strict` runs before the chapter renders, and a failure
  blocks the render.
- "Would need reinterpreting" is often just "is consistent with". If the quote does not state a
  finding the hypothesis would change, drop the consequence.
- `other_systems` degenerates into pathway-name matching. A shared pathway name is not a shared
  mechanism, and the rule above rejects it.
- Paywalled key papers are the normal case, not a failure. The retrieval list is a real output
  and belongs in the chapter.
- Re-running without the cache repeats the whole cost. Keep `workdir/litcache/`.

## Safety

- Every statement here is tier `published` with a verified verbatim quote, or it does not exist.
- No project, scientist or patient identifier leaves the Crick; queries carry gene symbols,
  ontology terms and public accessions only.
- No score, no ranking, no recommendation about which hypothesis to pursue.
- Read-only on the board. This module never edits a hypothesis.

## Agent Boundary

The agent may build queries, read cached text, quote it verbatim and write the paragraphs. It
may **not** quote a paper it did not retrieve, reconstruct or tidy a quote, write a consequence
with `read: not_accessed`, produce a novelty or impact score, raise the two-hypothesis cap, or
run without the analyst's explicit request recorded in the ledger.

## Integration

**Chaining partners**: `discovery-hypothesis-board` (supplies the hypotheses, and receives a
consequence that weakens one), `discovery-cost-gate` (explicit request and ledger),
`discovery-gwas-catalog-lookup` (human genetic support for a `contradicts` claim),
`discovery-cellxgene-context` (whether the `other_systems` prediction already has public data),
`discovery-evidence-tier` (audits every quote), `discovery-report-book` (chapter 7).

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
| `sci-chem-drug-research` | where a hypothesis touches a target or a drug: Open Targets association scores and the approval and label record |

## Citations

- van der Schaar, M. *How I'm using AI to help biologists reinvent discovery.* Nature **660**,
  643-645 (17 December 2026).
- House modules: `bulkRNAseq-main-analysis-contextualization` (verbatim-quote verification and
  the retrieval-list convention), `general-setup-folder-structure-and-project-directory`,
  `general-reproducible-analysis-environment`, `general-hpc-connection-skill`,
  `general-html-report-style`, `general-nf-metro-dokumentation-skill`.
