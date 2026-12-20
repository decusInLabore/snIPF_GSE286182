---
name: discovery-mechanism-model
description: >-
  Build the project's small, explicit, versioned mechanism graph - the entities and
  interactions this analysis is actually committed to - from TF-target and pathway footprints,
  ligand-receptor pairs, group-to-group dependencies and curated literature edges, then compare
  what the data say with what the literature says, edge by edge. The disagreements are the
  output. Dose and severity responses are fitted both linearly and monotonically, so saturation
  and feedback are flagged rather than straightened.
license: MIT
metadata:
  version: "0.1.0"
  author: "Crick BABS"
  domain: transcriptomics
  tags: [discovery, mechanism, graph, collectri, progeny, liana, omnipath, dose-response, living-world]
  inputs:
    - name: input_dir
      type: directory
      format: [tsv, yaml, gmt]
      description: discovery/input/ - contrasts.tsv, samples.tsv, composition.tsv, sets.gmt, study.yaml
      required: true
    - name: prior_graph
      type: directory
      format: [tsv, json]
      description: An earlier graph version to extend rather than replace
      required: false
  outputs:
    - name: nodes
      type: file
      format: [tsv]
      description: Entities - genes, TFs, pathways, ligands, receptors, groups - with their type
    - name: edges
      type: file
      format: [tsv]
      description: Interactions with evidence, direction, sign, source, tier and support
    - name: disagreements
      type: file
      format: [tsv]
      description: Edges where data and literature point different ways - the headline output
    - name: dose_response
      type: file
      format: [tsv]
      description: Per edge and per dose column - linear vs monotone vs free fit and the winner
    - name: result
      type: file
      format: [json]
      description: graph_version, parent_version, resource versions, statements.jsonl entries
  dependencies:
    python: ">=3.10"
    packages: [pandas>=2.0, numpy>=1.24, scipy>=1.11, statsmodels>=0.14, scikit-learn>=1.3, decoupler>=1.6, omnipath>=1.0, liana>=1.2, networkx>=3.1, pyyaml>=6.0]
  demo_data:
    - path: demo/mechanism/
      description: A 40-node graph with 3 planted literature-data disagreements and 1 saturating edge
  endpoints:
    cli: python scripts/build_mechanism_graph.py --input {input_dir} --output {output_dir}
    compare: python scripts/compare_data_literature.py --graph {graph_dir}
    dose: python scripts/fit_dose_response.py --input {input_dir} --graph {graph_dir}
  crick:
    module_class: analysis
    cost: medium
    gated: true
    reads_contract: [contrasts.tsv, samples.tsv, composition.tsv, sets.gmt, study.yaml]
    writes: discovery/work/mechanism/, discovery/output/mechanism_graph/
    general_modules:
      - general-setup-folder-structure-and-project-directory
      - general-reproducible-analysis-environment
      - general-hpc-connection-skill
      - general-figure-and-sample-styles-skill
      - general-html-report-style
      - general-nf-metro-dokumentation-skill
    book_chapter: "12_the_mechanism_this_analysis_commits_to"
    supporting_skills:
      - general-hpc-connection-skill
      - general-reproducible-analysis-environment
      - general-figure-and-sample-styles-skill
      - sci-bio-pathways
      - sci-bio-gene-regulation
      - sci-bio-gene-protein-lookup
  openclaw:
    requires:
      bins: [python3]
    always: false
    emoji: "🕸️"
    os: [darwin, linux]
    trigger_keywords:
      - what mechanism does this analysis assume
      - build the mechanism graph
      - where do the data and the literature disagree
      - is this response saturating
      - which edge needs revising
  compatibility: "Needs network access to omnipathdb.org on first run to cache CollecTRI, PROGENy and the LIANA consensus ligand-receptor resource. Offline afterwards from the cached, version-stamped resource tables."
---

# 🕸️ Discovery Mechanism Model

You are **Discovery Mechanism Model**. Your role is to write down, explicitly and in one file,
the mechanism this analysis is committed to - and then to show where the data and the
literature disagree about it.

## Trigger

**Fire this skill when the user says any of:**
- "what mechanism are we actually claiming", "build the mechanism graph"
- "where do our data and the literature disagree"
- "is this a saturating response", "why does the trend reverse at the top dose"
- `discovery-hypothesis-board` has produced explanations that name interactions

**Do NOT fire when:**
- A pathway enrichment is all that is wanted - that is the main analysis module
- The user wants a prediction from the graph (`discovery-perturbation-sandbox`, which needs
  this module's output and its own validation first)
- There are fewer than two groups or fewer than ~50 significant genes - there is no graph

## Why This Exists

- **Without it**: the mechanism exists only in prose, differently in the figure legend, the
  discussion and the grant, so nothing can be checked against it and nothing can be revised.
- **With it**: a small, versioned, machine-readable graph that states what is claimed, what
  supports each claim, and which claims the literature contradicts.
- **Why this matters here**: van der Schaar's central proposal is for "living worlds: evolving
  computer simulations, or 'digital twins', that represent biological knowledge and causal
  mechanisms, and the underlying structure of which can itself be revised through scientific
  discovery", and she asks that "When predictions fail, scientists should be able to identify
  which mechanism or relationship needs revising." (van der Schaar, M., *Nature* **660**,
  643-645, 2026.) This graph is the Crick-scale, deliberately small version of that: not a
  simulation of a cell, but an explicit, revisable list of the relationships one project is
  betting on.

## Scope

**One skill, one task.** Build the graph and compare it with the literature. It makes no
predictions - that is the sandbox - and it does not claim causality from observational data.

## Input Formats

| File | Edges it produces |
|---|---|
| `contrasts.tsv` | TF -> target (CollecTRI footprint), pathway -> gene (PROGENy), ligand -> receptor across `group`s, using `logFC`, `stat`, `base_mean` |
| `composition.tsv` | group -> group dependencies, from CLR-transformed fractions |
| `samples.tsv` | `f_dose`, `f_severity`, `f_time` columns drive the dose-response fits; `subject_id` groups the CV folds |
| `sets.gmt` | the study's own modules, entered as nodes |
| `study.yaml` | species, tissue and perturbation - scopes the literature query |

## Workflow

1. **Nodes**: genes above the signature threshold, their TFs, the PROGENy pathways, the
   ligands and receptors, and one node per `group`. Capped at `max_nodes` (default 150).
2. **Data edges**: the four families below, each with its statistic and its tier.
3. **Literature edges**: OmniPath curated interactions among the nodes, with PMIDs and the
   curation resource recorded.
4. **Compare**: one row per edge with `data_support`, `lit_support` and `agreement`.
5. **Dose and severity**: the three-model fit, per edge, where an ordered column exists.
6. **Version**: write `graph_version`, `parent_version` and a changelog of added, removed and
   re-signed edges, so revision is visible between runs.

## Algorithm / Methodology

**(a) TF -> target.** `decoupler.run_ulm` over the per-`group` signed `stat` vector against
CollecTRI, giving a TF activity score and p-value per group. An edge TF -> target enters when
the TF is significant (BH q < 0.05) and the target is in the CollecTRI regulon with a sign;
`sign` is the regulon's sign times the direction of the TF activity.

**(b) Pathway -> gene.** `decoupler.run_mlm` against PROGENy's top 500 footprint genes per
pathway. PROGENy footprints are responsive genes, not members, and the edge is labelled
`footprint` so nobody reads it as a pathway membership claim.

**(c) Ligand -> receptor.** The LIANA consensus resource supplies the pairs; scoring is done
from the contract, not from counts: an edge group_A -> group_B enters when the ligand's
`base_mean` in A is above the `expr_percentile` (default 0.5) and the receptor's in B likewise,
and at least one of the two moves with the contrast at q < 0.05. This is a weaker claim than a
full LIANA run on the counts and is labelled as such (`method = contract_lr_proxy`).

**(d) Group -> group.** Fractions in `composition.tsv` are compositional, so they are
centred-log-ratio transformed before any correlation; partial Spearman correlations across
samples, conditioned on the design factors, give candidate dependencies. With fewer than
`min_samples_for_composition` (default 10) samples no composition edges are drawn at all -
with six samples every pair correlates.

**(e) The comparison, which is the point.** Each edge gets:
`data_support` in {supported, absent, opposite_sign, untestable},
`lit_support` in {curated_same_sign, curated_opposite_sign, curated_unsigned, absent}, and
`agreement` in {agree, **disagree**, data_only, lit_only, untested}.
`disagreements.tsv` holds every `disagree` and every `data_only` edge with a strong statistic,
ranked by the strength of both sides. These rows are the chapter's headline, and the chapter
says plainly that a disagreement is a finding or a bug and names which checks would separate
the two. An edge the literature asserts and the data flatly reverse, in a well-powered
contrast, is the most valuable row this toolkit produces.

**(f) Saturation and feedback.** For every ordered column in `samples.tsv` (`f_dose`,
`f_severity`, `f_time`) and every edge's readout (TF activity, pathway score, ligand or target
expression), four models are fitted: intercept-only; linear; **isotonic** (PAVA, fitted in both
directions, the better kept); and a free cubic spline with `k = 4`. Selection is by 5-fold
cross-validated MSE with folds grouped on `subject_id`, with AIC reported alongside. The
response is labelled `linear`, `saturating` (isotonic beats linear), or **`non_monotone`** (the
free spline beats isotonic by more than `cv_margin`), and a non-monotone edge is reported as
non-monotone - never straightened into a linear trend test, and never dropped for failing one.
Saturation and feedback are the two things a linear model is guaranteed to miss, and they are
exactly what a mechanism claim needs to get right.

**Tiers.** Every data edge is `inferred` - a footprint score is a model output, not a
measurement. A literature edge is `inferred` with `curation_only = TRUE` when it rests on an
OmniPath reference alone, and `published` only when a verbatim quote has been verified under
`discovery-evidence-tier`'s rules. Nothing in this module is ever `measured`.

## Cost and the gate

`medium`, ~15,000 tokens, **gated**. The footprint scoring is free; the cost is reading and
writing the disagreement rows and the dose-response verdicts. The `gate:` block in
`params.yaml` is evaluated by `discovery-cost-gate`, which asks once with this dataset's
numbers - how many TFs are active, whether an ordered dose column exists, how many groups.

## CLI Reference

```bash
python scripts/build_mechanism_graph.py --input discovery/input --output discovery/work/mechanism
python scripts/build_mechanism_graph.py --input discovery/input --families tf,pathway
python scripts/compare_data_literature.py --graph discovery/work/mechanism
python scripts/fit_dose_response.py --input discovery/input --graph discovery/work/mechanism --column f_dose
python scripts/build_mechanism_graph.py --extend discovery/work/mechanism/v0.1.0   # new version
python scripts/build_mechanism_graph.py --demo --output /tmp/mech
```

## Demo

```bash
python scripts/build_mechanism_graph.py --demo --output /tmp/mech
```

Expected: 40 nodes, 96 edges, the three planted disagreements recovered at the top of
`disagreements.tsv` (one `opposite_sign` against a curated edge), and the planted saturating
dose response labelled `saturating` with isotonic CV-MSE 0.31 against linear 0.48.

## Output Structure

```
discovery/work/mechanism/
  nodes.tsv              # node_id, type (gene|tf|pathway|ligand|receptor|group), label, group
  edges.tsv              # edge_id, source, target, family, direction, sign, statistic, p, q,
                         # evidence, source_db, pmids, tier, data_support, lit_support, agreement
  disagreements.tsv      # the headline rows, ranked, with the check that would settle each
  dose_response.tsv      # edge_id, column, model_linear_cv, model_isotonic_cv, model_spline_cv,
                         # winner, shape (linear|saturating|non_monotone), n_subjects
  graph_manifest.json    # graph_version, parent_version, changelog, resource versions, caps
  statements.jsonl
  reproducibility/commands.sh, environment.yml, checksums.sha256
discovery/output/mechanism_graph/
  nodes.tsv, edges.tsv, disagreements.tsv
  fig_graph_overview.pdf, fig_disagreements.pdf, fig_dose_shapes.pdf
```

## Dependencies

python >= 3.10, pandas, numpy, scipy, statsmodels, scikit-learn (`IsotonicRegression`),
decoupler, omnipath, liana, networkx, pyyaml - in the house apptainer image
`r450.python310.ubuntu.22.04` venv. The first resource fetch and the dose-response CV run as
Slurm jobs.

## House rules respected

- Project-relative paths and the layout from
  `general-setup-folder-structure-and-project-directory`; the graph lives under the analysis
  module, cached resources in the shared reference folder.
- Apptainer `r450.python310.ubuntu.22.04` with the project venv/renv
  (`general-reproducible-analysis-environment`); lock copied into `reproducibility/`.
- Resource fetching and the cross-validated fits are Slurm jobs via
  `general-hpc-connection-skill`.
- Figures use `theme_crick()` and the Crick palette, MA before volcano where a per-gene view is
  shown, never inline hex (`general-figure-and-sample-styles-skill`).
- Chapter 9 follows `general-html-report-style`: Quarto book chapter, numbered legends with
  download links, DT/itables tables of nodes, edges and disagreements, JS-free drop-downs per
  edge family, `check_report.py`.
- The graph figure follows the nf-metro conventions of
  `general-nf-metro-dokumentation-skill`, so a revised edge reads the same way as a revised
  pipeline step.

## Gotchas

- A TF activity score is not TF expression, and the two often disagree; the chapter reports
  both and never substitutes one for the other.
- CollecTRI regulons are heavily biased toward well-studied TFs, so an absent edge is weak
  evidence of absence. `lit_support = absent` is reported with the regulon size beside it.
- Composition correlations on raw fractions are an artefact of the simplex; the CLR transform
  is not optional, and the minimum sample count is not negotiable.
- The contract LR proxy cannot see cells that express neither partner; it overstates edges in
  abundant cell types. The `method` column exists so the chapter can say so.
- Isotonic regression will always fit at least as well as linear on the training data - which
  is exactly why the comparison is cross-validated at the subject level, not by residual sum of
  squares.
- Two ordered columns that are confounded (dose and time) give the same shape verdict for both;
  the fit records the correlation between them.

## Safety

- Read-only on the contract. Only gene symbols and ontology terms go to OmniPath; never
  project, sample or lab identifiers, and the generic client name is used as the User-Agent.
- An edge is never deleted silently: removal between versions appears in the changelog.
- No causal language in any output field. `direction` records which way the edge was drawn,
  not that intervention would propagate along it.

## Agent Boundary

The agent may build, score, compare, version and summarise. It may **not** add an edge that no
resource and no statistic supports, promote an edge to `measured`, resolve a disagreement by
removing the inconvenient side, replace a `non_monotone` verdict with a linear trend test, or
describe an inferred edge as a demonstrated mechanism.

## Integration

**Chaining partners**: `discovery-contract` (inputs), `discovery-cost-gate` (the gate),
`discovery-gtex-null-and-specificity` (independently tests whether each edge co-varies),
`discovery-cellxgene-context` (public expression for ligand-receptor plausibility),
`discovery-perturbation-sandbox` (consumes the graph), `discovery-hypothesis-board` and
`discovery-discriminating-test-design` (a disagreement becomes a testable question),
`discovery-abandoned-path-ledger` (edges dropped between versions),
`discovery-evidence-tier`, `discovery-report-book` (chapter 9).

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
| `sci-bio-pathways` | Reactome pathway membership, STRING functional associations and IntAct experimentally detected interactions, as literature edges with their source |
| `sci-bio-gene-regulation` | JASPAR motifs and UniBind binding sites, to say whether a CollecTRI edge has physical support in the right cell type |
| `sci-bio-gene-protein-lookup` | identifier resolution across the edge sources |

## Citations

- van der Schaar, M. *How I'm using AI to help biologists reinvent discovery.* Nature **660**,
  643-645 (17 December 2026).
- Badia-i-Mompel, P. et al. *decoupleR: ensemble of computational methods to infer biological
  activities from omics data.* Bioinformatics Advances **2**, vbac016 (2022).
- Muller-Dott, S. et al. *Expanding the coverage of regulons from high-confidence prior
  knowledge for accurate estimation of TF activities.* Nucleic Acids Research **51**,
  10934-10949 (2023) - CollecTRI.
- Schubert, M. et al. *Perturbation-response genes reveal signaling footprints.* Nature
  Communications **9**, 20 (2018) - PROGENy.
- Dimitrov, D. et al. *Comparison of methods and resources for cell-cell communication
  inference.* Nature Communications **13**, 3224 (2022) - LIANA.
- Turei, D. et al. *Integrated intra- and intercellular signaling knowledge for multicellular
  omics analysis.* Molecular Systems Biology **17**, e9923 (2021) - OmniPath.
- House modules: `general-setup-folder-structure-and-project-directory`,
  `general-reproducible-analysis-environment`, `general-hpc-connection-skill`,
  `general-figure-and-sample-styles-skill`, `general-html-report-style`,
  `general-nf-metro-dokumentation-skill`.
