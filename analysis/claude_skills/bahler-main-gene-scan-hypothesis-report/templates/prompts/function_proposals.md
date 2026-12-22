# Drafting step 1: gene-specific function hypotheses (bounded)

Input (read only): `<workdir>/evidence_pack.json` (one entry per board gene: hits, UniProt function, fission-yeast
PomBase summary, co-expression themes with padj, top co-expression partners) and `<workdir>/coexpression_summary.json`
(random-gene annotation rate). Use nothing else: no memory of the literature, no other files.

Task: for each gene, at most TWO function hypotheses that would explain its measured hits in this tissue, each:
- `gene`, `text` (one or two sentences, a mechanism, not a restatement of the hit), `context` (cell type),
- `supports`: >= 1 pointer to evidence-pack items, written as `pack:<gene>:<field>[:<item>]`
  (e.g. `pack:GFOD1:yeast:quiescence_G0_examples`, `pack:GFOD1:coexpression_themes:HALLMARK_HYPOXIA`),
- `checks`: 1-3 items from this vocabulary only, with params where needed:
  g0_tertile, cycle_not_up, senmayo_tertile, g0_adjusted, senmayo_adjusted, disease_axis_tertile, fine_label_persists, transitional_up,
  ambient_dge_persists, ambient_celltype_persists, lodo_stable, no_condition_effect_home,
  coexpression_theme {theme: <substring of a gene-set name>}, yeast_phenotype {theme: <PomBase theme>};
  each with `if_passes: supports|contradicts`,
- `tier: speculative`, `drafted_by: <model name>`.

Rules: a co-expression theme counts only if its padj < 0.05 AND the summary shows candidate genes are annotated more
often than random genes, or if it matches the gene's own hit context. Do not propose a hypothesis whose only support
is the gene name. If the pack gives nothing beyond the hits, write no proposal for that gene.
Output: a YAML list written to `<workdir>/function_proposals.yaml`.
