# title: UMAP parameter sweep (geosketch)
# %% [markdown]
# # UMAP parameter sweep (geosketch)
#
# UMAP is a visualisation; its two main parameters change how much local against global structure is drawn. On the recommended integrated embedding
# (chapter *Integration*) the grid `n_neighbors` in {15, 30, 50, 100} x `min_dist` in {0.1, 0.3, 0.5} is computed on the geosketch (50,000 nuclei), together with the
# **authors' setting as a reference** (`n_neighbors` = 25, `min_dist` = 1.0, 500 epochs; Seurat `RunUMAP` on the RPCA-integrated object, read from the `@commands` slot of the GEO
# object, `workdir/geo_rds_slots.txt`). The grid uses the scanpy default number of epochs (200 for more than 10,000 nuclei).
#
# **Metric**: *kNN preservation*, i.e. the mean fraction of each nucleus' 30 nearest neighbours in the integrated latent space that are also among its 30 nearest neighbours in
# the 2-D UMAP (as `umap_knn_preservation` in the UMAP-accuracy section of chapter *UMAP, PCA and tSNE plots*). Supporting metrics: trustworthiness (15 neighbours, 5,000 nuclei),
# the silhouette of the manuscript cell types in the UMAP (20,000 nuclei) and the rank correlation of cell-type centroid distances in latent space and UMAP (global structure).
#
# **Selection rule**: highest mean kNN preservation within the grid; the authors' setting is shown for comparison and is not eligible. kNN preservation favours small `n_neighbors` and
# `min_dist`, i.e. a faithful local picture; the panels show the consequence for cluster separation, so the choice is a recommendation pending analyst confirmation. The selected UMAP is copied to
# `obsm['X_umap']` (`set_default_reduction`); all variants stay in `obsm['X_umap_nn<k>_md<d>']` and the authors' own embedding in `obsm['X_umap_author']`.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - UMAP is for visualisation only: distances between clusters and cluster sizes are not interpretable. Check several parameter settings and never base conclusions on one picture.
#
# Further reading: [Dimensionality reduction](https://www.sc-best-practices.org/preprocessing_visualization/dimensionality_reduction.html){target="_blank"}
# :::

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("06c_umap_parameter_sweep.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, matplotlib.pyplot as plt, seaborn as sns, time
from scipy.stats import spearmanr
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import silhouette_samples
from sklearn.manifold import trustworthiness
NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "8")); sc.settings.n_jobs = NCPU
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH, force="geosketch"); NOTE = object_note(adata, use_gs)
choice = json.loads(adata.uns["integration_benchmark"]); REP = choice["rep"]; print("embedding:", choice["method"], REP)
SW = design["analysis"]["umap_sweep"]; NNS, MDS = SW["n_neighbors"], SW["min_dist"]; AUTH = dict(n_neighbors=25, min_dist=1.0, maxiter=500)
cl_pal = dict(zip(adata.obs.clusterName.cat.categories, adata.uns["clusterName_colors"]))
g_pal = adata.obs.drop_duplicates("sample_group").set_index("sample_group").groupColor.astype(str).to_dict()
K = 30; L = np.asarray(adata.obsm[REP]); timings = {}
il = NearestNeighbors(n_neighbors=K + 1, n_jobs=NCPU).fit(L).kneighbors(L, return_distance=False)[:, 1:]
show(rn_tables_init())

# %% [markdown]
# ## UMAP per parameter combination

# %%
def key_of(nn, md): return f"X_umap_nn{nn}_md{md}"
runs = [(nn, md, None) for nn in NNS for md in MDS] + [(AUTH["n_neighbors"], AUTH["min_dist"], AUTH["maxiter"])]
for nn in sorted({r[0] for r in runs}):
    t0 = time.time(); sc.pp.neighbors(adata, n_neighbors=nn, use_rep=REP, key_added=f"nn_sw{nn}", random_state=0); timings[f"neighbors_{nn}"] = time.time() - t0
    for _, md, mi in [r for r in runs if r[0] == nn]:
        t0 = time.time(); sc.tl.umap(adata, min_dist=md, neighbors_key=f"nn_sw{nn}", random_state=0, **({"maxiter": mi} if mi else {}))
        adata.obsm[key_of(nn, md) if mi is None else "X_umap_authorparams"] = adata.obsm["X_umap"].copy(); timings[f"umap_nn{nn}_md{md}{'_auth' if mi else ''}"] = time.time() - t0
    del adata.uns[f"nn_sw{nn}"]; adata.obsp.pop(f"nn_sw{nn}_connectivities", None); adata.obsp.pop(f"nn_sw{nn}_distances", None)
print({k: round(v) for k, v in timings.items()})

# %% [markdown]
# ## kNN preservation and supporting metrics

# %%
rng = np.random.default_rng(0)
sub5 = rng.choice(adata.n_obs, min(5000, adata.n_obs), replace=False); sub20 = rng.choice(adata.n_obs, min(20000, adata.n_obs), replace=False)
lab = adata.obs.clusterName.astype(str).values
cent_l = pd.DataFrame(L).groupby(lab).mean(); from scipy.spatial.distance import pdist
rows = []
for nn, md, mi in runs:
    k = key_of(nn, md) if mi is None else "X_umap_authorparams"; U = np.asarray(adata.obsm[k])
    iu = NearestNeighbors(n_neighbors=K + 1, n_jobs=NCPU).fit(U).kneighbors(U, return_distance=False)[:, 1:]
    kp = np.array([len(set(a) & set(b)) / K for a, b in zip(il, iu)])
    cent_u = pd.DataFrame(U).groupby(lab).mean().loc[cent_l.index]
    rows.append(dict(setting="authors (reference)" if mi else "grid", n_neighbors=nn, min_dist=md, key=k, knn_preservation_mean=kp.mean(), knn_preservation_median=np.median(kp),
                     trustworthiness=trustworthiness(L[sub5], U[sub5], n_neighbors=15), silhouette_umap_clusterName=silhouette_samples(U[sub20], lab[sub20]).mean(),
                     centroid_distance_spearman=spearmanr(pdist(cent_l.values), pdist(cent_u.values))[0]))
met = pd.DataFrame(rows); print(met.drop(columns="key").round(4).to_string())
grid = met[met.setting == "grid"]; best = grid.sort_values("knn_preservation_mean", ascending=False).iloc[0]
BEST_KEY, BEST_NN, BEST_MD = best.key, int(best.n_neighbors), float(best.min_dist)
auth = met[met.setting != "grid"].iloc[0]

# %%
fig, axes = plt.subplots(1, 3, figsize=(17, 4.3))
for ax, col, t in zip(axes, ("knn_preservation_mean", "trustworthiness", "centroid_distance_spearman"), ("kNN preservation (30 neighbours; primary)", "Trustworthiness (15 neighbours)", "Cell-type centroid distances: Spearman rho")):
    piv = grid.pivot(index="n_neighbors", columns="min_dist", values=col)
    sns.heatmap(piv, annot=True, fmt=".3f", cmap="Blues", ax=ax, cbar=False, linewidths=0); ax.set_title(t, loc="left", fontsize=10); ax.set_xlabel("min_dist"); ax.set_ylabel("n_neighbors")
    ax.text(0.0, -0.22, f"authors (25 / 1.0): {auth[col]:.3f}", transform=ax.transAxes, fontsize=8)
show(rn_tables_init())
fig_show(fig, "umap_sweep_metrics", f"UMAP parameter sweep on the {choice['method']} embedding ({NOTE}): kNN preservation (primary metric), trustworthiness and rank correlation of cell-type centroid distances for "
         f"each n_neighbors (rows) x min_dist (columns); the authors' setting (n_neighbors 25, min_dist 1.0) is given under each panel as a reference.")
table_show(met.drop(columns="key").round(4), "umap_sweep_table", f"Metrics per UMAP setting ({NOTE}); 'authors (reference)' = n_neighbors 25, min_dist 1.0, 500 epochs.")

# %% [markdown]
# ## Panel grids

# %%
def panel_grid(color, base, text, pal, legend=False):
    fig, axes = plt.subplots(len(NNS), len(MDS), figsize=(4.2 * len(MDS), 4.0 * len(NNS)))
    for i, nn in enumerate(NNS):
        for j, md in enumerate(MDS):
            ax = axes[i, j]; xy = np.asarray(adata.obsm[key_of(nn, md)]); o = np.random.default_rng(0).permutation(adata.n_obs)
            ax.scatter(xy[o, 0], xy[o, 1], c=adata.obs[color].astype(str).iloc[o].map(pal), s=0.25, linewidths=0, rasterized=True)
            ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
            r = grid[(grid.n_neighbors == nn) & (grid.min_dist == md)].iloc[0]; star = " *" if key_of(nn, md) == BEST_KEY else ""
            ax.set_title(f"n_neighbors {nn}, min_dist {md}{star}\nkNN preservation {r.knn_preservation_mean:.3f}", loc="left", fontsize=9)
    fig.suptitle(f"{text} ({NOTE}); * = selected", x=0.01, ha="left", fontsize=11); fig.tight_layout()
    return fig
fig = panel_grid("clusterName", "umap_sweep_grid_clusterName", "", cl_pal); rn_save_fig(fig, "umap_sweep_grid_clusterName", dpi=90); plt.close(fig)
fig = panel_grid("sample_group", "umap_sweep_grid_group", "", g_pal); rn_save_fig(fig, "umap_sweep_grid_group", dpi=90); plt.close(fig)
xy = np.asarray(adata.obsm["X_umap_authorparams"]); fig, ax = plt.subplots(figsize=(7.5, 6)); o = np.random.default_rng(0).permutation(adata.n_obs)
ax.scatter(xy[o, 0], xy[o, 1], c=adata.obs.clusterName.astype(str).iloc[o].map(cl_pal), s=0.5, linewidths=0, rasterized=True); ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
ax.set_title(f"Authors' setting (n_neighbors 25, min_dist 1.0)\nkNN preservation {auth.knn_preservation_mean:.3f}; {NOTE}", loc="left", fontsize=10)
rn_save_fig(fig, "umap_sweep_author_setting", dpi=110); plt.close(fig)
xy = np.asarray(adata.obsm["X_umap_author"]); fig, ax = plt.subplots(figsize=(7.5, 6))
ax.scatter(xy[o, 0], xy[o, 1], c=adata.obs.clusterName.astype(str).iloc[o].map(cl_pal), s=0.5, linewidths=0, rasterized=True); ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
ax.set_title(f"Authors' published UMAP (Seurat RPCA integration, GEO object)\n{NOTE}", loc="left", fontsize=10); rn_save_fig(fig, "umap_sweep_author_published", dpi=110); plt.close(fig)
show(rn_dropdown_figures("umap_sweep_panels", [
    dict(label="grid: manuscript cell types", base="umap_sweep_grid_clusterName", text=f"UMAP of the {choice['method']} embedding for n_neighbors (rows) x min_dist (columns), coloured by manuscript cell type; the selected setting is marked * ({NOTE})."),
    dict(label="grid: sample group", base="umap_sweep_grid_group", text=f"The same UMAPs coloured by sample group (Control, IPF) to check that no setting separates the groups ({NOTE})."),
    dict(label="authors' setting on this embedding", base="umap_sweep_author_setting", text=f"UMAP of the {choice['method']} embedding with the authors' parameters (n_neighbors 25, min_dist 1.0, 500 epochs), coloured by manuscript cell type ({NOTE})."),
    dict(label="authors' published UMAP", base="umap_sweep_author_published", text=f"The UMAP published with the GEO object (obsm['X_umap_author']; Seurat RPCA integration), coloured by manuscript cell type ({NOTE}).")], prompt="Panel:"))

# %% [markdown]
# ## Selected UMAP

# %%
rule = (f"highest mean kNN preservation in the grid ({best.knn_preservation_mean:.3f}; authors' setting {auth.knn_preservation_mean:.3f}): "
        f"n_neighbors {BEST_NN}, min_dist {BEST_MD}")
set_default_reduction(adata, BEST_KEY, note=f"UMAP parameter sweep (chapter 06c): {rule}")
adata.uns["umap_sweep"] = json.dumps(dict(selected_key=BEST_KEY, n_neighbors=BEST_NN, min_dist=BEST_MD, rule=rule, embedding=REP, status="pending analyst confirmation",
                                          table=met.round(5).to_dict("records"), date=datetime.date.today().isoformat()))
choice.update(umap=BEST_KEY, umap_rule=rule, umap_n_neighbors=BEST_NN, umap_min_dist=BEST_MD); adata.uns["integration_benchmark"] = json.dumps(choice)
(V2WORK / "integration_choice_geosketch.json").write_text(json.dumps(choice, indent=1)); (V2WORK / "integration_choice.json").write_text(json.dumps(choice, indent=1))
met.to_csv(V2WORK / "umap_sweep_metrics_geosketch.csv", index=False)
cl_fig = embedding_plot(adata, "X_umap", "clusterName", f"Selected UMAP: n_neighbors {BEST_NN}, min_dist {BEST_MD}", NOTE, palette=cl_pal)
fig_show(cl_fig, "umap_selected_clusterName", f"Selected UMAP ({rule}) coloured by manuscript cell type ({NOTE}). Recommendation, pending analyst confirmation.")
show(f"**Selected UMAP: n_neighbors {BEST_NN}, min_dist {BEST_MD}** ({rule}). Copied to `obsm['X_umap']`.")
print({k: v for k, v in adata.obsm.items() if k.startswith("X_umap")}.keys())

# %%
check_conventions(adata, strict=True)
sec = json.loads(adata.uns.get("sections_run", "[]")); adata.uns["sections_run"] = json.dumps(sec + ["06c_umap_parameter_sweep"])
save_latest(adata, design, ROOT, "geosketch" if use_gs else "full", "06c_umap_parameter_sweep.ipynb")
