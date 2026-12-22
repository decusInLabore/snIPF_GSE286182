# title: Checks run in the existing data
# %% [markdown]
# # Which explanations survive? Checks run in the data already at hand
#
# Every prediction on the board that needs no new data is tested here, on this object and the project's existing result tables. A check is **one pre-specified test** for one gene in one context, so its rule is nominal:
#
# - **pass**: the predicted direction with p < 0.05, or the stated condition holds;
# - **fail**: the opposite direction with p < 0.05, or the condition is clearly violated;
# - **inconclusive**: anything else (too few donors, p ≥ 0.05);
# - **not testable**: the data cannot answer it.
#
# These are tests of predictions, not discoveries. The genome-wide calls of chapters 02-04 are unchanged.
# A pass or fail becomes *supports* or *contradicts* for each explanation that named the check. For example, an effect that persists after decontX **contradicts** the ambient explanation and **supports** a cell-intrinsic one. Status follows by rule, not by judgement:
#
# - *favoured*: at least one supporting check that can **decide** the explanation, and nothing contradicting it;
# - *weakened*: contradicted and never supported;
# - *alive*: everything else.
#
# Checks come in three classes. **State** checks test a biological prediction in this dataset (G0-arrest, cycling, SenMayo and disease-axis contrasts; transitional cells; no condition effect in the home cell type; and a **joint model** that separates quiescence from senescence: within each donor, expression is regressed on both the G0-arrest and the SenMayo score, so each coefficient measures one programme with the other held fixed; it must also reach a minimum size, 0.1 log expression per SD of the score, because with many nuclei negligible coefficients become significant). **Artefact** checks test the technical rivals (ambient RNA, composition, one donor). **Prior** checks read evidence from outside this dataset (yeast deletion phenotypes, co-expression annotation). Only a state check can decide a biological explanation (quiescence, senescence, disease state, identity, gene function), and only an artefact check can decide a technical rival. The reason: almost every real hit passes the artefact checks, and about half of the list has a yeast G0 phenotype. Such support is recorded on the board but leaves the explanation *alive*.
#
# **Effect-present rule.** A check that asks whether an effect *persists* (after decontX, within the dominant fine label, when one donor is left out) first requires the effect to be there; otherwise it is *inconclusive: no effect to test*. The identity check (no condition effect in the home cell type) passes only if the donors could have shown a 2-fold difference and did not; a missing significant row alone is not evidence.
#
# Nothing is deleted. Every status change is logged with this run.
#
# Two checks use data that book 07 did not have:
#
# - **ambient RNA**: the raw-count and the decontX-corrected genome-wide DGE, gene by gene;
# - **composition**: an IPF-vs-Control replica on donor pseudobulks within the dominant fine (HLCA) label of the cell type.
#
# Library: `bahler-discriminating-tests/scripts/tier1_checks.py`.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("09_tier1_checks.ipynb")
import matplotlib.pyplot as plt, seaborn as sns
SK = Path.cwd().parent / "claude_skills"
sys.path.insert(0, str(SK / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
bp.add_module_paths(SK)
import orphan_scan as osc, board as bd, tier1_checks as t1
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
sys.path.insert(0, str(Path.cwd().parent / "claude_skills" / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
_added = bp.add_obs_inputs(adata, bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, "geosketch" if use_gs else "full"))
if _added: print("columns joined from the module's full-object inputs (chapter 00b):", _added)
MODE = "geosketch" if use_gs else "full"
P = bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, MODE)
t1.JOINT_MIN = float(P.get("joint_min_coef", t1.JOINT_MIN))   # minimum effect size of the joint state model
OUT, C, L = P["output"]["workdir"], P["columns"], P["layers"]
B = bd.load(OUT / "board_initial.yaml"); CH = bd.checks_table(B)
rd = lambda f: pd.read_csv(OUT / f, sep="\t")
def dge(path):
    d = pd.read_csv(path)
    d["celltype"] = d.contrast.str.replace(r"^DGE_", "", regex=True).str.replace(r"_IPF_vs_.*$", "", regex=True)
    return d
ctrl = rd("matched_controls.tsv")
G = sorted(set(CH.gene))
ctrl_b = ctrl[ctrl.orphan_gene.isin(G)]
genes_pb = G + ctrl_b.control_gene.tolist()
obs = adata.obs
ctx = dict(obs=obs, cols=dict(C, ambient_layer=L.get("ambient_corrected")), levels=C["condition_levels"],
           cond_of_donor=obs.drop_duplicates(C["donor"]).set_index(C["donor"])[C["condition"]].astype(str).rename(index=str),
           pb_counts=osc.PB(adata, genes_pb, counts_layer=L["counts"]),
           pb_ambient=osc.PB(adata, genes_pb, counts_layer=L["ambient_corrected"]) if L.get("ambient_corrected") in adata.layers else None,
           dge=dge(P["genome_wide_results"]["dge"]),
           dge_raw=dge(P["genome_wide_results"]["dge_raw_counts"]) if Path(P["genome_wide_results"]["dge_raw_counts"]).exists() else None,
           evidence=rd("evidence_long.tsv"), states=rd("cell_state_results.tsv"),
           gene_map=pd.read_csv(OUT / "gene_map.tsv", sep="\t", dtype=str, keep_default_na=False),
           pombase_themes=rd("pombase_phenotype_themes.tsv"), coexp_ora=rd("coexpression_ora.tsv"), ctrl=ctrl_b)
# joint state model (quiescence vs senescence): per-nucleus scores of chapter 03 and log-normalised expression of the board genes and their controls
ss = pd.read_csv(OUT / "state_scores_per_nucleus.tsv.gz", sep="\t", index_col=0).reindex(obs.index.astype(str))
_LN = adata.layers[L["lognorm"]]; _VI = pd.Index(adata.var_names)
def _expr(genes, mask, _LN=_LN, _VI=_VI):
    X = _LN[np.where(mask)[0]][:, _VI.get_indexer(genes)]
    return X.toarray() if hasattr(X, "toarray") else np.asarray(X)
ctx["joint"] = dict(genes=set(_VI), expr=_expr, g0=ss.g0_arrest_score.values, sen=ss.senmayo_score.values) if ss.notna().all().all() else None
print(NOTE, f"| {len(G)} board genes | {len(CH)} checks | ambient layer: {ctx['pb_ambient'] is not None} | raw-count DGE: {ctx['dge_raw'] is not None}")

# %%
R = t1.run_checks(CH, ctx)
R.to_csv(OUT / "tier1_check_results.tsv", sep="\t", index=False)
B = bd.apply_checks(B, R, run_label=f"tier-1 {MODE}")
bd.save(B, OUT / "board.yaml"); bt = bd.to_table(B); bt.to_csv(OUT / "board.tsv", sep="\t", index=False)
bd.save(B, OUT / "board_tier1.yaml")   # starting point of chapter 09b (re-tests in independent cohorts)
print("check outcomes:", R.outcome.value_counts().to_dict())
table_show(R.merge(CH[["check_id", "explanation", "kind", "predicts"]], how="left")[["gene", "explanation", "kind", "check", "context", "predicts", "outcome", "value"]],
           "tier1_checks", f"All tier-1 checks with their outcome and the numbers behind it (one pre-specified test each; nominal alpha 0.05; {NOTE}).", init=True)

# %% [markdown]
# ## The board after the checks

# %%
pal = {"favoured": "#1B7837", "alive": "#BBBBBB", "weakened": "#B2182B"}
mat = bt.pivot_table(index="gene", columns="kind", values="status", aggfunc="first")
order = bt.drop_duplicates("gene").sort_values("rank").gene
mat = mat.reindex(order)
num = mat.replace({"favoured": 1, "alive": 0, "weakened": -1})
fig, ax = plt.subplots(figsize=(1.0 * mat.shape[1] + 2, 0.38 * mat.shape[0] + 1.5))
sns.heatmap(num.astype(float), cmap=sns.color_palette([pal["weakened"], pal["alive"], pal["favoured"]], as_cmap=True), vmin=-1, vmax=1,
            cbar=False, linewidths=0.5, linecolor="white", ax=ax, mask=num.isna())
ax.set_xlabel(""); ax.set_ylabel(""); ax.set_title("Explanation status after tier-1 checks (green favoured, grey alive, red weakened)")
fig_show(fig, "board_status", f"Status of each explanation kind per board gene after the tier-1 checks (blank: explanation not applicable to the gene's hits; {NOTE}).")
table_show(bt[["rank", "gene", "explanation", "kind", "status", "tier", "context", "text", "deciding_support", "supports", "contradicts", "history"]], "board_after_checks",
           f"Hypothesis board after the tier-1 checks: status, evidence links (check ids) and the logged status changes ({NOTE}).")
s = bt.groupby("kind").status.value_counts().unstack(fill_value=0)
table_show(s.reset_index(), "board_status_summary", "Explanation status counts per kind after the tier-1 checks.")
