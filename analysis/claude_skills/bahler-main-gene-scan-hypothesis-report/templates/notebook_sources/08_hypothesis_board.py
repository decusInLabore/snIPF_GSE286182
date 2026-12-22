# title: Hypothesis board: competing explanations
# %% [markdown]
# # Hypothesis board: competing explanations for each highlighted gene
#
# A significant hit says *that* a gene behaves differently, not *why*. For each of the top-ranked genes (chapter 06), the board lists the **competing explanations** for its hits and keeps them alive side by side. Each explanation names a **prediction that can be checked in the data already at hand**. The checks run in chapter 09; their outcome, not judgement, moves an explanation to *favoured* or *weakened*.
# This follows van der Schaar's call for tools that "keep competing explanations alive as evidence shifts" and identify "what existing observations cannot establish" (*Nature* 660, 643-645, 2026).
#
# | explanation | says | key check |
# |---|---|---|
# | quiescence | part of a quiescence / G0 programme (the Bähler-lab working hypothesis) | higher in G0-arrest-high nuclei, not up in S/G2M; yeast deletion loses G0 survival |
# | senescence | part of a senescence programme | higher in SenMayo-high nuclei |
# | disease state | regulated cell-intrinsically in a disease state | effect persists within the dominant fine label, follows the disease axis, survives leaving any donor out |
# | composition | a sub-state mixed into the label | effect vanishes within the fine label; higher in the transitional state |
# | ambient | ambient RNA (snRNA-seq soup) | effect vanishes on decontX-corrected counts |
# | identity | a stable identity marker | no disease effect in its own cell type |
# | single donor | one donor drives it | sign flips when one donor is left out, or one donor carries > 50 % |
# | function | gene-specific mechanism from yeast, co-expression and literature evidence | its own stated check |
#
# **Function hypotheses** are drafted from an evidence pack (cross-species phenotypes, co-expression themes, UniProt function, the gene's hits). The drafting step may use a language model, recorded per explanation in `drafted_by`. A drafted explanation enters as *speculative* and needs at least one evidence link. It is promoted to *proposed* only when a check on measured data supports it.
#
# Libraries: `bahler-function-hypotheses/scripts/board.py`, `coexpression.py`.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("08_hypothesis_board.ipynb")
import matplotlib.pyplot as plt, seaborn as sns, json, yaml
SK = Path.cwd().parent / "claude_skills"
sys.path.insert(0, str(SK / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
bp.add_module_paths(SK)
import orphan_scan as osc, harvest as hv, board as bd, coexpression as cx
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
sys.path.insert(0, str(Path.cwd().parent / "claude_skills" / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
_added = bp.add_obs_inputs(adata, bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, "geosketch" if use_gs else "full"))
if _added: print("columns joined from the module's full-object inputs (chapter 00b):", _added)
MODE = "geosketch" if use_gs else "full"
P = bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, MODE)
OUT, C = P["output"]["workdir"], P["columns"]
rk = pd.read_csv(OUT / "gene_ranking.tsv", sep="\t"); ev = pd.read_csv(OUT / "evidence_long.tsv", sep="\t")
det = pd.read_csv(OUT / "detection_overall.tsv", sep="\t")
TOP = P["hypotheses"]["top_n_genes"]
print(NOTE, f"| {int((rk.n_hits > 0).sum())} genes with >= 1 significant hit; board for the top {TOP}")

# %% [markdown]
# ## Co-expression themes (guilt by association), calibrated
#
# All genes, donor pseudobulks per cell type (≥ 10 nuclei), log2 CPM, genes with mean log2 CPM ≥ 1, centred within cell type. For each gene with a hit: its 100 most correlated genes, tested against Hallmark, pathway and GO-BP sets (15-500 genes; hypergeometric; BH within gene).
# **Calibration first**: the same is done for 200 random expressed genes. If random genes also get annotations at a similar rate, an annotation alone is not evidence; it counts only where it agrees with the gene's own hits.

# %%
allg = adata.var_names[np.asarray((adata.layers[P["layers"]["counts"]] > 0).sum(0)).ravel() >= 50].tolist()
pba = osc.PB(adata, allg, counts_layer=P["layers"]["counts"])
keys = [f"{c}||{d}" for c, d in zip(adata.obs[C["celltype"]].astype(str), adata.obs[C["donor"]].astype(str))]
M, n = pba.aggregate(keys, min_cells=10)
M = M.loc[:, M.mean() >= 1]
ctk = pd.Series([k.split("||")[0] for k in M.index], index=M.index)
M = M[ctk.map(ctk.value_counts()).values >= 4]; ctk = ctk[M.index]
Mc = M - M.groupby(ctk.values).transform("mean")
cand = rk[rk.n_hits > 0].gene.tolist()
PT, ORA, S = cx.run(Mc, cand, P["gene_sets"], n_null=200, seed=P["hypotheses"]["seed"])
PT.to_csv(OUT / "coexpression_partners.tsv", sep="\t", index=False); ORA.to_csv(OUT / "coexpression_ora.tsv", sep="\t", index=False)
(OUT / "coexpression_summary.json").write_text(json.dumps(S, indent=1))
table_show(pd.DataFrame([S]).T.reset_index().rename(columns={"index": "item", 0: "value"}), "coexpression_summary",
           f"Co-expression run summary and calibration: fraction of candidate genes and of 200 random genes with any partner-set enrichment at padj < 0.05 ({NOTE}).", init=True)
best = ORA[ORA.padj < 0.05].sort_values("p").groupby("gene").head(3).merge(rk[["gene", "rank", "top_hit"]], how="left").sort_values(["rank", "p"])
table_show(best[["rank", "gene", "top_hit", "gene_set", "overlap", "set_size", "padj", "genes"]], "coexpression_themes",
           f"Top three partner-set themes per gene (padj < 0.05), next to the gene's strongest hit. Read against the random-gene rate in the summary table ({NOTE}).")

# %% [markdown]
# ## The board
#
# Explanations are generated from the gene's hits by fixed rules (module docstring of `board.py`). Function hypotheses are added from `function_proposals.yaml` if present. That file is written by the drafting step from the evidence pack below, and its provenance is recorded.

# %%
B = bd.build(rk, ev, top_n=TOP, dataset=P["dataset"]["id"])
# evidence pack for the drafting step (inputs only; what the drafter may cite)
ys = pd.read_csv(OUT / "pombase_gene_summary.tsv", sep="\t"); gm = pd.read_csv(OUT / "gene_map.tsv", sep="\t", dtype=str, keep_default_na=False)
ann = pd.read_csv(SK / "bahler-gene-scan-core" / "data" / "gene_annotation_human_orthologs.tsv", sep="\t", dtype=str, keep_default_na=False).drop_duplicates("human_symbol")
pack = []
for e in B:
    g = e["gene"]; y = gm[gm.dataset_symbol == g].yeast_systematic_id.unique().tolist()
    pack.append(dict(gene=g, rank=e["rank"], hits=e["hits"],
                     uniprot_function=ann.set_index("human_symbol").uniprot_function.get(g, "") if "uniprot_function" in ann else "",
                     yeast=ys[ys.yeast_systematic_id.isin(y)].to_dict("records"),
                     coexpression_themes=ORA[(ORA.gene == g) & (ORA.padj < 0.05)].sort_values("p").head(5)[["gene_set", "padj", "genes"]].to_dict("records"),
                     top_partners=PT[(PT.gene == g) & (PT.rank_partner <= 15)].partner.tolist()))
def _clean(x):   # NaN -> null, so the pack is valid JSON for any reader
    if isinstance(x, dict): return {k: _clean(v) for k, v in x.items()}
    if isinstance(x, list): return [_clean(v) for v in x]
    return None if isinstance(x, float) and x != x else x
(OUT / "evidence_pack.json").write_text(json.dumps(_clean(pack), indent=1, default=str, allow_nan=False))
fp = OUT / "function_proposals.yaml"
if fp.exists():
    props = yaml.safe_load(fp.read_text()) or []
    acc, rej = bd.validate_proposals(props, json.loads((OUT / "evidence_pack.json").read_text()))
    B = bd.add_function_hypotheses(B, acc)
    pd.DataFrame(rej, columns=["gene", "text", "reason"]).to_csv(OUT / "function_proposals_rejected.tsv", sep="\t", index=False)
    print(f"function proposals: {len(props)} read from {fp.name} (drafted_by: {sorted({p.get('drafted_by', '') for p in props})}) | "
          f"{len(acc)} accepted, {len(rej)} rejected by the pointer / context / vocabulary check, "
          f"{sum(len(p['dropped_pointers']) for p in acc)} unresolvable pointers dropped")
    if acc:
        table_show(pd.DataFrame([dict(gene=p["gene"], context=p.get("context", ""), text=p["text"], supports="; ".join(p["supports"]),
                                      checks="; ".join(f"{c['check']} ({c.get('if_passes', 'supports')})" for c in p.get("checks", [])),
                                      drafted_by=p.get("drafted_by", "")) for p in acc]),
                   "function_proposals", "Drafted function hypotheses accepted onto the board (tier speculative): text, evidence-pack pointers that resolved, and the checks that will test them. Drafted by a language model from the evidence pack only; rejected drafts are listed in the ledger.")
else:
    pd.DataFrame(columns=["gene", "text", "reason"]).to_csv(OUT / "function_proposals_rejected.tsv", sep="\t", index=False)
    print("no function_proposals.yaml yet: board without gene-specific function hypotheses")
bd.save(B, OUT / "board_initial.yaml")
bt = bd.to_table(B)
bt.to_csv(OUT / "board_initial.tsv", sep="\t", index=False)
print(f"{len(B)} genes, {len(bt)} explanations ({bt.kind.value_counts().to_dict()}), {int(bt.checks_total.sum())} checks to run")
table_show(bt[["rank", "gene", "explanation", "kind", "tier", "status", "text", "checks_total"]], "board_initial",
           f"Initial hypothesis board: competing explanations per gene, all 'alive' before any check (tier proposed; drafted function hypotheses speculative) ({NOTE}).")
