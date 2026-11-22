# title: Normalisation, variable genes, PCA and geosketch
# %% [markdown]
# # Normalisation, variable genes, cell cycle, PCA and geosketch
#
# * **Normalisation**: shifted logarithm of the DecontX counts (size factors = total counts / median), the default of the
#   [best-practices normalisation chapter](https://www.sc-best-practices.org/preprocessing_visualization/normalization.html).
# * **Variable genes**: `seurat_v3` on the DecontX counts, batch-aware on `sampleName` (one core = one batch), 3,000 genes.
# * **Cell cycle**: S and G2/M scores (Tirosh genes), `CC_difference = S_score - G2M_score` and `Phase`. Whether to regress them out (none / partial / full)
#   is evaluated in the cell-cycle sweep on the geosketch; the PCA here is computed without regression and is used for the geosketch.
# * **PCA**: 30 components on the variable genes.
# * **Unintegrated UMAP** of all nuclei and the default annotation `clusterName` = manuscript cell types (GEO `renamedFinal`, 47 types) with the
#   manuscript colours (`design/manuscript_celltype_colors.csv`), plus `cta_author_lineage` (GEO `cellTypeCat`) with its colour column, so that the full
#   object meets the house conventions. The author UMAP stays in `obsm['X_umap_author']`.
# * **Geosketch**: 50,000 nuclei sampled geometrically on the PCA (seed 42; `SNIPF632_geosketch.h5ad`), used for all following
#   chapters until the full run is approved.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - The shifted logarithm is a robust default for dimensionality reduction and clustering; analytic Pearson residuals are an alternative for rare populations.
# - Select variable genes batch-aware so that genes variable only in one dataset do not dominate.
#
# Further reading: [Normalisation](https://www.sc-best-practices.org/preprocessing_visualization/normalization.html){target="_blank"} · [Feature selection](https://www.sc-best-practices.org/preprocessing_visualization/feature_selection.html){target="_blank"} · [Dimensionality reduction](https://www.sc-best-practices.org/preprocessing_visualization/dimensionality_reduction.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = False    # builds the full object and then the geosketch
design, samples = setup_chapter("05_normalise_pca_sketch.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, matplotlib.pyplot as plt, seaborn as sns
A_ = design["analysis"]
adata = ad.read_h5ad(V2WORK / "04_clean.h5ad"); print(adata)
N_STEPS = json.loads(adata.uns["preprocessing_counts"])

# %%
adata.X = adata.layers["decontX_counts"].copy()
sc.pp.normalize_total(adata, target_sum=None); sc.pp.log1p(adata)
adata.layers["lognorm"] = adata.X.copy()
try:
    sc.pp.highly_variable_genes(adata, layer="decontX_counts", flavor="seurat_v3", n_top_genes=int(A_["n_integration_features"]),
                                batch_key=A_["integration_batch_key"], span=0.5)
    hvg_batch = A_["integration_batch_key"]
except Exception as e:                       # very small cores can break the per-batch loess fit; never fall back to disease
    print("seurat_v3 per core failed:", e, "-> batch_key meta_Subject")
    sc.pp.highly_variable_genes(adata, layer="decontX_counts", flavor="seurat_v3", n_top_genes=int(A_["n_integration_features"]),
                                batch_key="meta_Subject", span=0.5)
    hvg_batch = "meta_Subject"
print("HVG:", adata.var.highly_variable.sum(), "batch key", hvg_batch)

# %%
show(rn_tables_init())
v = adata.var
fig, ax = plt.subplots(figsize=(7, 5))
ax.scatter(np.log10(v.means + 1e-4), np.log10(v.variances + 1e-4), s=2, c=np.where(v.highly_variable, "#3264B9", "#BEBEBE"), rasterized=True)
top = v[v.highly_variable].sort_values("highly_variable_rank").head(20)
for g, r in top.iterrows(): ax.annotate(g, (np.log10(r.means + 1e-4), np.log10(r.variances + 1e-4)), fontsize=6)
ax.set_xlabel("log10 mean (DecontX counts)"); ax.set_ylabel("log10 variance")
ax.set_title(f"Variable genes (seurat_v3, batch = {hvg_batch})\n{int(v.highly_variable.sum()):,} genes in blue; top 20 labelled", loc="left")
fig_show(fig, "hvg_mean_variance", f"Mean-variance relation of all genes; the {int(v.highly_variable.sum()):,} variable genes used for PCA and "
         f"integration are blue (seurat_v3 on DecontX counts, batch-aware on {hvg_batch}).")

hv = v[v.highly_variable].sort_values("highly_variable_rank").reset_index(names="gene")[["gene", "highly_variable_rank", "means", "variances", "variances_norm", "highly_variable_nbatches"]]
table_show(hv, "hvg_table", "Variable genes used for PCA and integration, ordered by rank.")

# %%
cc = pd.read_csv(V2WORK / "genesets" / "cell_cycle_genes_tirosh2019.csv")
s_g = [g for g in cc[cc.phase == "S"].gene if g in adata.var_names]; g2m = [g for g in cc[cc.phase == "G2M"].gene if g in adata.var_names]
sc.tl.score_genes_cell_cycle(adata, s_genes=s_g, g2m_genes=g2m)
adata.obs.rename(columns={"phase": "Phase"}, inplace=True)
adata.obs["CC_difference"] = adata.obs["S_score"] - adata.obs["G2M_score"]
print(adata.obs.Phase.value_counts())

# %%
sc.pp.pca(adata, n_comps=int(A_["n_pcs"]), mask_var="highly_variable", random_state=0)
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(np.arange(1, int(A_["n_pcs"]) + 1), 100 * adata.uns["pca"]["variance_ratio"], "o-", color="#3264B9", ms=4)
ax.set_xlabel("principal component"); ax.set_ylabel("% variance explained"); ax.set_title("PCA variance (elbow plot)", loc="left")
fig_show(fig, "pca_elbow", f"Variance explained by the {A_['n_pcs']} principal components computed on the variable genes (all cells).")

# %%
# default annotation: clusterName = manuscript cell types (GEO renamedFinal); colours from the manuscript colour sheet if present
col_csv = REPO / "design" / "manuscript_celltype_colors.csv"
adata.obs["clusterName"] = pd.Categorical(adata.obs["renamedFinal"].astype(str))
adata.obs["cta_author_lineage"] = pd.Categorical(adata.obs["cellTypeCat"].astype(str))
if col_csv.exists():
    cs_ = pd.read_csv(col_csv); pal_c = cs_.drop_duplicates("clusterName").set_index("clusterName").clusterColor.to_dict()
    pal_l = cs_.drop_duplicates("cta_author_lineage").set_index("cta_author_lineage").lineage_color.to_dict()
    lv = list(adata.obs.clusterName.cat.categories)
    if not set(lv) <= set(pal_c): print("clusterName levels without a manuscript colour:", sorted(set(lv) - set(pal_c))); pal_c = None
    if not set(adata.obs.cta_author_lineage.cat.categories) <= set(pal_l): pal_l = None
else:
    pal_c = pal_l = None
print("cluster colours:", "manuscript colour sheet" if pal_c else "provisional tab20 palette (manuscript colours to be added)")
add_cluster_colors(adata, palette=pal_c)
if pal_l is None: pal_l = categorical_colors(list(adata.obs.cta_author_lineage.cat.categories))
adata.obs["cta_author_lineage_color"] = adata.obs.cta_author_lineage.astype(str).map(pal_l).values
adata.uns["cta_author_lineage_colors"] = [pal_l[c] for c in adata.obs.cta_author_lineage.cat.categories]
print(adata.obs.clusterName.value_counts().head(10))

# %%
sc.pp.neighbors(adata, n_pcs=int(A_["n_pcs"]), random_state=0)
sc.tl.umap(adata, random_state=0)
adata.obsm["X_umap_unintegrated"] = adata.obsm["X_umap"].copy()
set_default_reduction(adata, "X_umap_unintegrated", note="unintegrated PCA UMAP of all nuclei (chapter 05)")
check_conventions(adata, strict=True)
items = []
for col, t in (("sample_group", "sample group"), ("sampleName", "core"), ("Phase", "cell-cycle phase"), ("clusterName", "manuscript cell type (clusterName)")):
    if col == "clusterName": pal = dict(zip(adata.obs.clusterName.cat.categories, adata.uns["clusterName_colors"]))
    elif col == "sampleName": pal = adata.obs.drop_duplicates("sampleName").set_index("sampleName").sampleColor.astype(str).to_dict()
    elif col == "sample_group": pal = adata.obs.drop_duplicates("sample_group").set_index("sample_group").groupColor.astype(str).to_dict()
    else: pal = categorical_colors(sorted(adata.obs[col].astype(str).unique()))
    fig = embedding_plot(adata, "X_umap", col, f"Unintegrated UMAP, all nuclei: {t}", f"{adata.n_obs:,} nuclei", palette=pal)
    # file names distinct from chapter 06 (umap_<method>_<variant>_*)
    base = f"allcells_umap_unintegrated_{safe(col)}"; rn_save_fig(fig, base); plt.close(fig)
    items.append(dict(label=t, base=base, text=f"UMAP of the unintegrated PCA (full object, {adata.n_obs:,} nuclei) coloured by {t}."))
show(rn_dropdown_figures("umap_unintegrated_full", items, prompt="Colour by:"))

# %% [markdown]
# ## Save the full object and create the geosketch

# %%
adata.uns["sections_run"] = json.dumps(["03_load_qc", "04_ambient_doublets", "05_normalise_pca_sketch"])
N_STEPS.append(dict(step="full object saved (SNIPF632_full.h5ad)", nuclei=int(adata.n_obs), genes=int(adata.n_vars)))
adata.uns["preprocessing_counts"] = json.dumps(N_STEPS)
adata.uns["hvg_batch_key"] = hvg_batch
adata.obsp = {}  # neighbour graph of the unintegrated PCA is not kept
sk = make_geosketch(adata, n=int(design["objects"]["geosketch_n"]), basis=design["objects"]["geosketch_basis"],
                    seed=int(design["objects"]["geosketch_seed"]))
save_latest(adata, design, ROOT, "full", "05_normalise_pca_sketch.ipynb")
save_latest(sk, design, ROOT, "geosketch", "05_normalise_pca_sketch.ipynb")
N_STEPS.append(dict(step="geosketch saved (SNIPF632_geosketch.h5ad)", nuclei=int(sk.n_obs), genes=int(sk.n_vars)))
steps_tab = pd.DataFrame(N_STEPS); print(steps_tab)

# %%
comp = pd.concat([adata.obs.groupby(c, observed=True).size().rename("full").to_frame().join(
                  sk.obs.groupby(c, observed=True).size().rename("geosketch")).assign(variable=c).reset_index(names="level")
                  for c in ["sample_group", "cta_author_lineage", "clusterName"]])
comp["pct_full"] = 100 * comp.full / comp.groupby("variable").full.transform("sum")
comp["pct_geosketch"] = 100 * comp.geosketch / comp.groupby("variable").geosketch.transform("sum")
fig, axes = plt.subplots(1, 3, figsize=(15, 5), gridspec_kw=dict(width_ratios=[1, 1, 4]))
for ax, (var, d) in zip(axes, comp.groupby("variable", sort=False)):
    d = d.sort_values("pct_full", ascending=False); x = np.arange(len(d))
    ax.bar(x - 0.2, d.pct_full, 0.4, color="#BEBEBE", label="full"); ax.bar(x + 0.2, d.pct_geosketch, 0.4, color="#3264B9", label="geosketch")
    ax.set_xticks(x); ax.set_xticklabels(d.level, rotation=90, fontsize=7); ax.set_title(var, loc="left"); ax.set_ylabel("% of cells")
axes[0].legend(frameon=False)
fig_show(fig, "geosketch_composition", f"Composition of the full object ({adata.n_obs:,} nuclei, grey) and the geosketch "
         f"({sk.n_obs:,} nuclei, blue) by sample group, author lineage and manuscript cell type. Geometric sketching keeps rare "
         "populations over-represented relative to random sampling.")
table_show(comp.round(2), "geosketch_composition_table", "Values of the geosketch composition figure.")
table_show(steps_tab, "nuclei_counts_per_step", "Nuclei and genes at each pre-processing step (chapters 03 - 05).")
