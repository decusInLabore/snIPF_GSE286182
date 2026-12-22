# title: Cell-type over-representation
# %% [markdown]
# # In which cell types are the orphan genes over-represented?
#
# Three complementary views, all with the **donor (subject) as the unit of replication**:
#
# | analysis | question | statistic |
# |---|---|---|
# | **one-vs-rest per cell type** | Is the gene higher in cell type X than in the rest of the same donor's lung core nuclei? | Per donor: log2 CPM of the pseudobulk of X minus the pseudobulk of all other nuclei (raw counts summed; CPM on all genes). log2FC = mean over donors; Wilcoxon signed-rank test over donors; **empirical p** = rank of the gene's log2FC among the same statistic for its 100 expression-matched control genes |
# | **specificity (tau)** | Is the gene restricted to few cell types? | tau (Yanai et al. 2005; the most robust index in Kryuchkova-Mostacci & Robinson-Rechavi 2017) on donor-averaged CPM per cell type; empirical percentile among the matched controls |
# | **gene-set score** | Is the orphan set *as a whole* enriched in a cell type? | scDRS-style per-nucleus score (orphan genes vs 100 matched control sets), averaged per donor × cell type and tested one-vs-rest over donors |
#
# A gene is called **over-represented** in a cell type when FDR (Wilcoxon, BH over all genes × cell types) < 0.05, empirical p < 0.05 **and** log2FC ≥ 1 (two-fold). Pseudobulks need ≥ 10 nuclei and a cell type needs ≥ 4 donors.
# Genes of the *low* detection tier are tested but flagged; genes not detected are skipped.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Compute specificity on donor-level pseudobulks, so donors with many nuclei do not dominate.
# - Calibrate each gene against expression-matched controls; a two-fold enrichment of a lowly expressed gene is common by chance.
#
# Further reading: [Annotation](https://www.sc-best-practices.org/cellular_structure/annotation.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("02_celltype_enrichment.ipynb")
import matplotlib.pyplot as plt, seaborn as sns
from scipy import stats
SKILL = Path.cwd().parent / "claude_skills" / "bahler-gene-scan-core"
sys.path.insert(0, str(SKILL / "scripts")); import orphan_scan as osc
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
sys.path.insert(0, str(Path.cwd().parent / "claude_skills" / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
_added = bp.add_obs_inputs(adata, bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, "geosketch" if use_gs else "full"))
if _added: print("columns joined from the module's full-object inputs (chapter 00b):", _added)
OUT = WORK / "10_bahler_hypothesis_scan" / ("geosketch" if use_gs else "full")
det = pd.read_csv(OUT / "detection_overall.tsv", sep="\t"); ctrl = pd.read_csv(OUT / "matched_controls.tsv", sep="\t")
GENES = det.loc[det.tier != "not_detected", "gene"].tolist(); TIER = det.set_index("gene").tier
ctrl = ctrl[ctrl.orphan_gene.isin(GENES)]
pb = osc.PB(adata, GENES + ctrl.control_gene.tolist(), counts_layer="counts")
CT, DON = adata.obs.clusterName.astype(str).values, adata.obs.meta_Subject.astype(str).values
CTCOL = adata.obs.drop_duplicates("clusterName").set_index("clusterName").clusterColor.astype(str).to_dict()
print(NOTE, f"| {len(GENES)} orphan genes tested, {ctrl.control_gene.nunique():,} control genes")

# %% [markdown]
# ## One-vs-rest per cell type

# %%
res = osc.celltype_one_vs_rest(pb, CT, DON, GENES, ctrl, min_cells=10, min_donors=4)
res = osc.finalize(res, by=None, lfc_cut=1.0)
res["over_represented"] = res.significant & (res.direction == "up")
res["tier"] = res.gene.map(TIER)
res.to_csv(OUT / "celltype_one_vs_rest.tsv", sep="\t", index=False)
hits = res[res.over_represented].sort_values(["log2FC"], ascending=False)
print(f"{res.celltype.nunique()} cell types tested; {len(hits)} over-represented gene x cell type pairs in {hits.gene.nunique()} genes "
      f"({hits[hits.tier == 'testable'].gene.nunique()} testable-tier genes)")
table_show(hits, "celltype_over_represented", f"Over-represented orphan gene x cell type pairs ({NOTE}): FDR < 0.05, empirical p < 0.05 against 100 matched controls and log2FC ≥ 1 (cell type vs the rest of the donor's nuclei, paired over donors).", init=True)

# %%
if len(hits):
    G = hits.gene.unique().tolist()
    M = res[res.gene.isin(G)].pivot(index="gene", columns="celltype", values="log2FC")
    S = res[res.gene.isin(G)].pivot(index="gene", columns="celltype", values="over_represented").reindex_like(M).fillna(False)
    gg = sns.clustermap(M.fillna(0), cmap=sns.blend_palette(HEATMAP_DIVERGING, as_cmap=True), center=0, vmin=-3, vmax=3,
                        figsize=(14, max(5, 0.28 * len(M) + 3)), yticklabels=True, xticklabels=True, cbar_kws=dict(label="log2FC vs rest"),
                        dendrogram_ratio=(0.08, 0.08), cbar_pos=(1.01, 0.35, 0.012, 0.25), col_colors=pd.Series(M.columns, index=M.columns).map(CTCOL).rename("cell type"))
    hm = gg.ax_heatmap; ro = gg.dendrogram_row.reordered_ind; co = gg.dendrogram_col.reordered_ind
    for i, r_ in enumerate(ro):
        for j, c_ in enumerate(co):
            if S.values[r_, c_]: hm.scatter(j + 0.5, i + 0.5, s=10, color="black")
    hm.tick_params(axis="x", labelsize=7); hm.tick_params(axis="y", labelsize=7)
    gg.fig.suptitle(f"Cell-type enrichment of orphan genes with ≥ 1 over-represented cell type\n{NOTE}; dot = FDR < 0.05, empirical p < 0.05, log2FC ≥ 1", x=0.02, ha="left", y=1.06)
    fig_show(gg.fig, "celltype_lfc_heatmap", f"log2 fold change of each orphan gene in each cell type against the rest of the donor's nuclei (mean over donors; clipped at ±3), for the {len(G)} genes with at least one over-represented cell type. Black dots mark over-represented pairs. Column colours: manuscript cell-type colours ({NOTE}).")

# %% [markdown]
# ## Specificity (tau)

# %%
tau_all, mean_cpm = osc.tau_spm(pb, CT, DON, pb.genes, min_cells=10, min_donors=3)
tau_all = tau_all.set_index("gene")
emp = osc._empirical(tau_all.tau, ctrl, GENES)
tau = tau_all.loc[GENES].reset_index()
tau["tau_ctrl_percentile"] = [np.mean(tau_all.tau.reindex(ctrl.loc[ctrl.orphan_gene == g, "control_gene"]).dropna() < t) * 100 for g, t in zip(tau.gene, tau.tau)]
tau["p_empirical"] = [emp[g][0] for g in tau.gene]; tau["tier"] = tau.gene.map(TIER)
tau.to_csv(OUT / "celltype_tau.tsv", sep="\t", index=False); mean_cpm.to_csv(OUT / "celltype_mean_cpm_donor_averaged.tsv", sep="\t")
table_show(tau.sort_values("tau", ascending=False), "celltype_tau",
           f"Cell-type specificity of the orphan genes: tau on log2 donor-averaged CPM over {int(tau.n_celltypes.iloc[0])} cell types (0 = uniform, 1 = one cell type), the top cell type, and the percentile of tau among the gene's 100 matched controls ({NOTE}).")

# %%
fig, ax = plt.subplots(figsize=(7, 4.5))
ctrl_tau = tau_all.tau.reindex(ctrl.control_gene.unique()).dropna()
sns.kdeplot(ctrl_tau, ax=ax, color=NS_GREY, fill=True, label="matched control genes")
sns.kdeplot(tau[tau.tier == "testable"].tau, ax=ax, color=GROUP_BASE[0], label="orphan genes (testable)")
sns.kdeplot(tau[tau.tier == "low"].tau, ax=ax, color=GROUP_BASE[1], label="orphan genes (low)")
ks = stats.mannwhitneyu(tau.tau, ctrl_tau)
ax.set_xlabel("tau (cell-type specificity)"); ax.legend(frameon=False)
ax.set_title(f"Specificity of orphan genes vs matched controls\nMann-Whitney p = {ks.pvalue:.2g}; {NOTE}", loc="left")
fig_show(fig, "tau_distribution", f"Distribution of tau for the orphan genes (by detection tier) and their matched control genes ({NOTE}). A shift to the right would mean the orphan set is more cell-type restricted than genes of the same expression level.")

# %% [markdown]
# ## Gene-set score: is the orphan set as a whole enriched in a cell type?

# %%
TESTABLE = det.loc[det.tier == "testable", "gene"].tolist()
adata.obs["bahler_orphan_score"] = osc.geneset_score(adata, TESTABLE, ctrl, lognorm_layer="lognorm", n_rep=100)
sc_ = pd.DataFrame(dict(score=adata.obs.bahler_orphan_score.values, ct=CT, don=DON))
rows = []
for c in sorted(sc_.ct.unique()):
    m = sc_.ct == c
    a_ = sc_[m].groupby("don").score.agg(["mean", "size"]); b_ = sc_[~m].groupby("don").score.mean()
    a_ = a_[a_["size"] >= 10]; d = a_.index.intersection(b_.index)
    if len(d) < 4: continue
    diff = a_.loc[d, "mean"] - b_.loc[d]
    rows.append(dict(celltype=c, n_donors=len(d), mean_score=a_.loc[d, "mean"].mean(), diff_vs_rest=diff.mean(), p_wilcoxon=stats.wilcoxon(diff).pvalue))
setres = pd.DataFrame(rows); setres["fdr"] = osc.bh(setres.p_wilcoxon.values); setres = setres.sort_values("diff_vs_rest", ascending=False)
setres.to_csv(OUT / "celltype_geneset_score.tsv", sep="\t", index=False)
table_show(setres, "celltype_geneset_score", f"Orphan gene-set score ({len(TESTABLE)} testable genes against 100 matched control sets) per cell type: donor-mean score, difference to the donor's other nuclei and Wilcoxon test over donors, BH FDR ({NOTE}).")

# %%
fig, axs = plt.subplots(1, 2, figsize=(14, 5.5), gridspec_kw=dict(width_ratios=[1, 1.2]))
embedding_plot(adata, "X_umap", "bahler_orphan_score", "Orphan gene-set score", NOTE, ax=axs[0])
o = setres.sort_values("diff_vs_rest")
axs[1].barh(o.celltype, o.diff_vs_rest, color=[CTCOL.get(c, NS_GREY) if f < 0.05 else NS_GREY for c, f in zip(o.celltype, o.fdr)])
axs[1].axvline(0, color="black", lw=0.8); axs[1].tick_params(axis="y", labelsize=6); axs[1].set_xlabel("score difference vs rest (donor mean)")
axs[1].set_title("Gene-set score per cell type (grey: FDR ≥ 0.05)", loc="left")
fig_show(fig, "geneset_score_celltype", f"Left: per-nucleus orphan gene-set score on the UMAP (positive = orphan genes higher than expression-matched control sets). Right: difference of the donor-mean score between each cell type and the donor's other nuclei; coloured bars FDR < 0.05 ({NOTE}).")

# %% [markdown]
# ## Genes with the strongest cell-type enrichment
#
# The genes with the largest over-representation (top 12 by log2FC among the over-represented pairs) are shown individually: the expression on the UMAP and the donor-level pseudobulk across cell types.

# %%
top = hits.drop_duplicates("gene").head(12).gene.tolist()
keys = np.char.add(np.char.add(CT.astype(str), "||"), DON.astype(str))
L, _ = pb.aggregate(keys, min_cells=10)
L["ct"] = [k.split("||")[0] for k in L.index]
items = []
for g in top:
    fig, axs = plt.subplots(1, 2, figsize=(15, 5.2), gridspec_kw=dict(width_ratios=[1, 1.6]))
    adata.obs["_g"] = np.asarray(adata[:, g].layers["lognorm"].todense()).ravel()
    embedding_plot(adata, "X_umap", "_g", f"{g}", "log-normalised expression", ax=axs[0])
    d = L[["ct", g]]; ordr = d.groupby("ct")[g].median().sort_values(ascending=False).index
    sns.boxplot(d, x="ct", y=g, hue="ct", order=ordr, ax=axs[1], palette=CTCOL, fliersize=0, linewidth=0.6, legend=False)
    sns.stripplot(d, x="ct", y=g, order=ordr, ax=axs[1], color="black", size=1.5)
    axs[1].tick_params(axis="x", rotation=90, labelsize=6); axs[1].set_xlabel(""); axs[1].set_ylabel("log2 CPM (donor pseudobulk)")
    h = hits[hits.gene == g]
    axs[1].set_title(f"{g}: over-represented in {', '.join(h.celltype)}", loc="left")
    base = f"celltype_gene_{safe(g)}"; rn_save_fig(fig, base); plt.close(fig)
    items.append(dict(label=g, base=base, text=f"{g}: expression on the UMAP (left) and donor-level pseudobulk log2 CPM per cell type (right; one dot per donor, ≥ 10 nuclei). Over-represented in {', '.join(f'{c} (log2FC {l:.2f})' for c, l in zip(h.celltype, h.log2FC))} ({NOTE})."))
adata.obs.drop(columns="_g", inplace=True, errors="ignore")
if items: show(rn_dropdown_figures("celltype_top_genes", items, prompt="Select gene:"))
