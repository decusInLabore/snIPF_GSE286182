# title: UMAP, PCA and tSNE plots
# %% [markdown]
# # Dimensionality reduction plots
#
# UMAP by sample, by patient / sample metadata and by cell type, tSNE and PCA. The UMAP is the one selected in the UMAP parameter sweep (`obsm['X_umap']`). A static check of how faithfully the 2-D UMAP
# represents the integrated latent space replaces an interactive distance viewer: the fraction of each nucleus' 30 nearest neighbours in the latent space that are also among its 30 nearest
# neighbours in the UMAP (kNN preservation), and the silhouette width of each cell type in the latent space. All figures show the geosketch (50,000 nuclei).

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - UMAP and tSNE are for visualisation only: distances between clusters and cluster sizes in the 2-D plot are not interpretable.
#
# Further reading: [Dimensionality reduction](https://www.sc-best-practices.org/preprocessing_visualization/dimensionality_reduction.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("08_dimred_plots.ipynb")
import scanpy as sc, anndata as ad, matplotlib.pyplot as plt, seaborn as sns
NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "8")); sc.settings.n_jobs = NCPU
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
choice = json.loads(adata.uns["integration_benchmark"]); REP = choice["rep"]
cl_pal = dict(zip(adata.obs.clusterName.cat.categories, adata.uns["clusterName_colors"]))
s_pal = adata.obs.drop_duplicates("sampleName").set_index("sampleName").sampleColor.astype(str).to_dict()
g_pal = adata.obs.drop_duplicates("sample_group").set_index("sample_group").groupColor.astype(str).to_dict()

# %% [markdown]
# ## UMAP by sample

# %%
xy = np.asarray(adata.obsm["X_umap"]); items = []
for s in [x for x in samples.sampleName if x in set(adata.obs.sampleName)]:
    m = (adata.obs.sampleName == s).values
    fig, ax = plt.subplots(figsize=(5.5, 5))
    ax.scatter(xy[~m, 0], xy[~m, 1], s=0.3, c="#BEBEBE", linewidths=0, rasterized=True)
    ax.scatter(xy[m, 0], xy[m, 1], s=2, c=s_pal[s], linewidths=0, rasterized=True)
    ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
    r = samples.set_index("sampleName").loc[s]
    ax.set_title(f"{s} ({r.sample_group}, subject {r.meta_Subject})\n{int(m.sum()):,} nuclei", loc="left", fontsize=10)
    base = f"umap_sample_{safe(s)}"; rn_save_fig(fig, base, dpi=100); plt.close(fig)
    items.append(dict(label=s, base=base, text=f"UMAP ({choice['method']}): cells of sample {s} in the sample colour, all other cells grey ({NOTE})."))
show(rn_dropdown_figures("umap_per_sample", items, prompt="Sample:"))

# %%
meta_cols = [("sampleName", "sample"), ("sample_group", "sample group"), ("meta_Subject", "subject"), ("meta_Sex", "sex"), ("meta_Age", "age"),
             ("meta_SurfaceDensity", "microCT surface density"), ("meta_PercentTissue", "percent tissue (microCT)"), ("meta_Libraries", "library"),
             ("decontX_contamination", "DecontX contamination"), ("total_counts", "UMI per nucleus"), ("pct_counts_mt", "% mitochondrial"), ("scDblFinder_score", "scDblFinder score")]
NUMERIC = {"meta_Age", "meta_SurfaceDensity", "meta_PercentTissue"}
items = []
for col, t in meta_cols:
    if col not in adata.obs: continue
    a_ = adata
    if col in NUMERIC: a_ = adata.copy(); a_.obs[col] = pd.to_numeric(a_.obs[col].astype(str), errors="coerce")
    fig = embedding_plot(a_, "X_umap", col, f"UMAP: {t}", NOTE, palette=(s_pal if col == "sampleName" else (g_pal if col == "sample_group" else None)), legend=(col not in ("sampleName", "meta_Subject", "meta_Libraries")))
    base = f"umap_meta_{safe(col)}"; rn_save_fig(fig, base); plt.close(fig)
    items.append(dict(label=t, base=base, text=f"UMAP ({choice['method']}) coloured by {t} ({NOTE})."))
show(rn_dropdown_figures("umap_metadata", items, prompt="Colour by:"))

# %% [markdown]
# ## UMAP and tSNE by cell type

# %%
fig, axes = plt.subplots(1, 2, figsize=(15, 6.5))
for ax, g in zip(axes, ["Control", "IPF"]):
    sub = adata[adata.obs.sample_group == g]
    embedding_plot(sub, "X_umap", "clusterName", f"{g}", f"{sub.n_obs:,} nuclei", palette=cl_pal, legend=(g == "IPF"), ax=ax)
fig_show(fig, "umap_clusterName_by_group", f"UMAP coloured by cell type, split by sample group ({NOTE}).")
sc.tl.tsne(adata, use_rep=REP, n_jobs=NCPU, random_state=0)
fig = embedding_plot(adata, "X_tsne", "clusterName", "tSNE: cell types", f"{NOTE}; tSNE on {REP}", palette=cl_pal)
fig_show(fig, "tsne_clusterName", f"tSNE of the integrated latent space ({REP}) coloured by cell type ({NOTE}).")

# %% [markdown]
# ## PCA

# %%
items = []
for col, t in (("sampleName", "core"), ("sample_group", "sample group"), ("clusterName", "cell type")):
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))
    for ax, (i, j) in zip(axes, [(0, 1), (2, 3)]):
        a_ = adata.copy(); a_.obsm["X_pcs"] = adata.obsm["X_pca"][:, [i, j]]
        embedding_plot(a_, "X_pcs", col, f"PC{i+1} vs PC{j+1}: {t}", NOTE, palette=(cl_pal if col == "clusterName" else (s_pal if col == "sampleName" else g_pal)), legend=(j == 3 and col != "sampleName"), ax=ax)
        ax.set_xlabel(f"PC{i+1}"); ax.set_ylabel(f"PC{j+1}")
    base = f"pca_{safe(col)}"; rn_save_fig(fig, base); plt.close(fig)
    items.append(dict(label=t, base=base, text=f"Unintegrated principal components 1-4 coloured by {t} ({NOTE})."))
show(rn_dropdown_figures("pca_plots", items, prompt="Colour by:"))

# %% [markdown]
# ## Accuracy of the UMAP (replaces the sleepwalk distance check)

# %%
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import silhouette_samples
K = 30; L = np.asarray(adata.obsm[REP]); U = np.asarray(adata.obsm["X_umap"])
il = NearestNeighbors(n_neighbors=K + 1, n_jobs=NCPU).fit(L).kneighbors(L, return_distance=False)[:, 1:]
iu = NearestNeighbors(n_neighbors=K + 1, n_jobs=NCPU).fit(U).kneighbors(U, return_distance=False)[:, 1:]
adata.obs["umap_knn_preservation"] = [len(set(a) & set(b)) / K for a, b in zip(il, iu)]
rng = np.random.default_rng(0); sub = rng.choice(adata.n_obs, min(20000, adata.n_obs), replace=False)
sil = pd.Series(silhouette_samples(L[sub], adata.obs.clusterName.values[sub]), index=adata.obs_names[sub])
acc = (adata.obs.groupby("clusterName", observed=True).umap_knn_preservation.median().rename("median_knn_preservation").to_frame()
       .join(sil.groupby(adata.obs.clusterName.reindex(sil.index).values).median().rename("median_silhouette_latent")).reset_index())
fig, axes = plt.subplots(1, 2, figsize=(15, 4.5))
sns.boxplot(data=adata.obs, x="clusterName", y="umap_knn_preservation", hue="clusterName", palette=cl_pal, fliersize=0, linewidth=0.5, ax=axes[0], legend=False)
axes[0].set_ylabel(f"fraction of {K} latent neighbours kept in UMAP"); axes[0].set_title("kNN preservation latent -> UMAP", loc="left")
sns.barplot(data=acc, x="clusterName", y="median_silhouette_latent", hue="clusterName", palette=cl_pal, ax=axes[1], legend=False)
axes[1].set_ylabel("median silhouette (latent space)"); axes[1].set_title("Cell-type separation in the latent space", loc="left")
for ax in axes: ax.tick_params(axis="x", rotation=90, labelsize=7); ax.set_xlabel("")
show(rn_tables_init())
fig_show(fig, "umap_accuracy", f"Left: per cell, the fraction of its {K} nearest neighbours in the integrated latent space ({REP}) that are "
         f"also among its {K} nearest neighbours in the UMAP. Right: median silhouette width per cell type in the latent space "
         f"(20,000 random nuclei). Low values mark cell types whose UMAP position should be read with care ({NOTE}).")
table_show(acc.round(3), "umap_accuracy_table", "Median kNN preservation and latent-space silhouette per cell type.")

# %%
sec = json.loads(adata.uns.get("sections_run", "[]")); adata.uns["sections_run"] = json.dumps(sec + ["08_dimred_plots"])
check_conventions(adata, strict=True)
save_latest(adata, design, ROOT, "geosketch" if use_gs else "full", "08_dimred_plots.ipynb")
