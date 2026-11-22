# title: Clustering and cell-type annotation
# %% [markdown]
# # Clustering and cell-type annotation
#
# * **Leiden clustering** on the selected integration (resolution 0.2 as in the legacy design, `cta_leiden`, plus a
#   resolution sweep, `cta_leiden_r*`).
# * **`clusterName`**: cell types transferred with **scANVI** from the harmonised author labels (GSE136831 nomenclature,
#   see `design/author_label_harmonisation.csv`) to every cell, including GSE128033 and the cells whose author label was
#   too coarse to map (`cta_scanvi`, with the prediction probability `cta_scanvi_prob`). This matches the cell-type
#   resolution of the legacy DGE analysis.
# * **CellTypist** with the Human Lung Cell Atlas model (`Human_Lung_Atlas.pkl`) as an independent check
#   (`cta_celltypist_HLCA`, majority voting over the Leiden clusters `cta_celltypist_HLCA_mv`), following the
#   [best-practices annotation chapter](https://www.sc-best-practices.org/cellular_structure/annotation.html).

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Leiden clustering at several resolutions shows how stable the partition is; the resolution is a choice, not a ground truth.
# - Reference-based label transfer is fast and consistent, but should be checked against marker genes and an independent classifier.
#
# Further reading: [Clustering](https://www.sc-best-practices.org/cellular_structure/clustering.html){target="_blank"} · [Annotation](https://www.sc-best-practices.org/cellular_structure/annotation.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("07_clustering_annotation.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, matplotlib.pyplot as plt, seaborn as sns
NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "8")); sc.settings.n_jobs = NCPU
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
choice = json.loads(adata.uns["integration_benchmark"]); print("integration:", choice["method"], choice["rep"])
RES0 = float(design["analysis"]["cluster_resolution"])

# %%
if choice["graph"] == "bbknn":
    adata.obsp["connectivities"] = adata.obsp["bbknn_connectivities"]; adata.obsp["distances"] = adata.obsp["bbknn_distances"]
    adata.uns["neighbors"] = {"connectivities_key": "connectivities", "distances_key": "distances", "params": {"method": "umap"}}
else:
    sc.pp.neighbors(adata, use_rep=choice["rep"], random_state=0)
RES = sorted(set([0.1, RES0, 0.4, 0.6, 0.8, 1.0]))
for r in RES:
    sc.tl.leiden(adata, resolution=r, key_added=f"cta_leiden_r{safe(r)}", flavor="igraph", n_iterations=2, random_state=0)
adata.obs["cta_leiden"] = adata.obs[f"cta_leiden_r{safe(RES0)}"]
sweep = pd.DataFrame([dict(resolution=r, clusters=adata.obs[f"cta_leiden_r{safe(r)}"].nunique()) for r in RES]); sweep

# %%
items = []
for r in RES:
    k = f"cta_leiden_r{safe(r)}"
    fig = embedding_plot(adata, "X_umap", k, f"Leiden resolution {r}: {adata.obs[k].nunique()} clusters", NOTE)
    base = f"umap_leiden_{safe(r)}"; rn_save_fig(fig, base); plt.close(fig)
    items.append(dict(label=f"resolution {r}", base=base, text=f"Leiden clusters at resolution {r} on the {choice['method']} integration ({NOTE})."))
show(rn_dropdown_figures("leiden_sweep", items, prompt="Resolution:"))

# %% [markdown]
# ## Cell types (scANVI label transfer) = clusterName

# %%
adata.obs["clusterName"] = adata.obs["cta_scanvi"].astype(str)
order = adata.obs.clusterName.value_counts().index.tolist()
adata.obs["clusterName"] = pd.Categorical(adata.obs["clusterName"], categories=sorted(order))
add_cluster_colors(adata)
pal = dict(zip(adata.obs.clusterName.cat.categories, adata.uns["clusterName_colors"]))
fig = embedding_plot(adata, "X_umap", "clusterName", "Cell types (scANVI label transfer)", NOTE, palette=pal)
ax = fig.axes[0]; xy = pd.DataFrame(adata.obsm["X_umap"][:, :2], index=adata.obs_names).groupby(adata.obs.clusterName.values, observed=True).median()
for n, r in xy.iterrows(): ax.text(r[0], r[1], n, fontsize=6, ha="center", va="center", weight="bold")
show(rn_tables_init())
fig_show(fig, "umap_clusterName", f"UMAP ({choice['method']}) coloured by cell type (clusterName, scANVI label transfer from the "
         f"harmonised author labels; {NOTE}).")
conf = adata.obs.groupby("clusterName", observed=True).agg(cells=("cta_scanvi_prob", "size"), median_prob=("cta_scanvi_prob", "median"),
        pct_prob_below_0_5=("cta_scanvi_prob", lambda x: 100 * (x < 0.5).mean())).reset_index()
fig, ax = plt.subplots(figsize=(12, 4))
sns.boxplot(data=adata.obs, x="clusterName", y="cta_scanvi_prob", hue="clusterName", palette=pal, fliersize=0, linewidth=0.5, ax=ax, legend=False)
ax.tick_params(axis="x", rotation=90, labelsize=7); ax.set_xlabel(""); ax.set_ylabel("scANVI prediction probability")
ax.set_title("Label-transfer confidence per cell type", loc="left")
fig_show(fig, "scanvi_confidence", f"scANVI prediction probability per transferred cell type ({NOTE}).")
table_show(conf.round(3), "cluster_sizes_confidence", "Cells per cell type and scANVI confidence.")

# %% [markdown]
# ## CellTypist (Human Lung Cell Atlas)

# %%
import celltypist
from celltypist import models
models.download_models(model=["Human_Lung_Atlas.pkl"], force_update=False)
ct_in = ad.AnnData(X=adata.layers["decontX_counts"].copy(), obs=pd.DataFrame(index=adata.obs_names), var=pd.DataFrame(index=adata.var_names))
sc.pp.normalize_total(ct_in, target_sum=1e4); sc.pp.log1p(ct_in)
pred = celltypist.annotate(ct_in, model="Human_Lung_Atlas.pkl", majority_voting=True, over_clustering=adata.obs["cta_leiden"].astype(str).values)
adata.obs["cta_celltypist_HLCA"] = pd.Categorical(pred.predicted_labels["predicted_labels"].values)
adata.obs["cta_celltypist_HLCA_mv"] = pd.Categorical(pred.predicted_labels["majority_voting"].values)
adata.obs["cta_celltypist_HLCA_conf"] = pred.probability_matrix.max(axis=1).values
print(adata.obs.cta_celltypist_HLCA_mv.value_counts().head(15))

# %%
def ct_heatmap(a, b, base, text, title):
    tab = pd.crosstab(adata.obs[a], adata.obs[b]); frac = tab.div(tab.sum(1), axis=0)
    frac = frac.loc[:, frac.max(0) >= 0.05]
    fig, ax = plt.subplots(figsize=(max(6, 0.3 * frac.shape[1] + 3), max(5, 0.28 * frac.shape[0] + 2)))
    sns.heatmap(frac, cmap="Blues", vmin=0, vmax=1, ax=ax, cbar_kws={"label": f"fraction of {a}"}, linewidths=0)
    ax.set_title(title, loc="left"); ax.tick_params(labelsize=7)
    rn_save_fig(fig, base); plt.close(fig); return dict(label=title, base=base, text=text), tab
it, tabs = [], {}
for b, t in (("cta_celltypist_HLCA_mv", "CellTypist HLCA (majority voting)"), ("cta_leiden", f"Leiden resolution {RES0}"),
             ("cta_author_harmonised", "harmonised author label")):
    i_, tabs[b] = ct_heatmap("clusterName", b, f"crosstab_clusterName_{safe(b)}",
                             f"Fraction of each cell type (rows, scANVI clusterName) assigned to {t} (columns with at least 5% in one row; {NOTE}).",
                             f"clusterName vs {t}")
    it.append(i_)
for ds, col in (("GSE135893", "cta_author_GSE135893"), ("GSE136831", "cta_author_GSE136831")):
    m = (adata.obs.meta_Dataset == ds).values
    if m.sum() and col in adata.obs:
        sub = adata.obs[m]; tab = pd.crosstab(sub[col].astype(str), sub.clusterName.astype(str)); frac = tab.div(tab.sum(1), axis=0)
        fig, ax = plt.subplots(figsize=(max(6, 0.3 * frac.shape[1] + 3), max(5, 0.28 * frac.shape[0] + 2)))
        sns.heatmap(frac, cmap="Blues", vmin=0, vmax=1, ax=ax, linewidths=0); ax.tick_params(labelsize=7)
        ax.set_title(f"{ds} author labels vs clusterName", loc="left"); base = f"crosstab_author_{ds}"; rn_save_fig(fig, base); plt.close(fig)
        it.append(dict(label=f"{ds} author labels vs clusterName", base=base, text=f"Fraction of each {ds} author cell type (rows) assigned to each clusterName (columns; {NOTE})."))
show(rn_dropdown_figures("annotation_crosstabs", it, prompt="Comparison:"))
fig = embedding_plot(adata, "X_umap", "cta_celltypist_HLCA_mv", "CellTypist HLCA (majority voting)", NOTE)
fig_show(fig, "umap_celltypist", f"UMAP coloured by the CellTypist Human Lung Cell Atlas prediction (majority voting over Leiden clusters; {NOTE}).")
table_show(pd.crosstab(adata.obs.clusterName, adata.obs.cta_celltypist_HLCA_mv).reset_index(), "crosstab_celltypist_table",
           "Cell counts: clusterName (rows) vs CellTypist HLCA majority-voting labels (columns).")

# %%
check_conventions(adata, strict=True)
sec = json.loads(adata.uns.get("sections_run", "[]")); adata.uns["sections_run"] = json.dumps(sec + ["07_clustering_annotation"])
save_latest(adata, design, ROOT, "geosketch" if use_gs else "full", "07_clustering_annotation.ipynb")
