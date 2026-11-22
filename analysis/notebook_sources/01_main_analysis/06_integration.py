# title: Integration (geosketch)
# %% [markdown]
# # Integration (geosketch)
#
# The cell-cycle treatment and the integration method recommended in the two sweep chapters (**QC: cell-cycle regression and counts-source scan** and
# **QC: integration method scan**) are applied to the analysed object, here the **geosketch** (`USE_GEOSKETCH = True`, 50,000 nuclei; the full-object
# run follows after analyst approval). **The choice is a recommendation, pending analyst confirmation**, and is recorded in
# `design/SNIPF632.design.yaml` (section `analysis`). Only the selected method is computed; the models trained in the sweep are reused (never overwritten).
#
# * PCA of the log-normalised variable genes with the selected cell-cycle treatment;
# * the selected integration (unintegrated PCA, Harmony, BBKNN, or scVI / scANVI latent space from the sweep; batch key `sampleName`);
# * a first UMAP on the integrated space with scanpy defaults (`X_umap_<method>_<variant>`); the UMAP parameters are chosen in the next chapter
#   (*UMAP parameter sweep*), which then sets the default `X_umap`;
# * for scANVI, the cell-type predictions of every nucleus (`cta_scanvi`, `cta_scanvi_prob`) and their agreement with the manuscript label they were trained on.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("06_integration.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, matplotlib.pyplot as plt, seaborn as sns, time, subprocess
A_ = design["analysis"]; BATCH = A_["integration_batch_key"]; LABEL = A_["integration_bio_label"]; NPC = int(A_["n_pcs"])
NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "8")); sc.settings.n_jobs = NCPU
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH, force="geosketch")
NOTE = object_note(adata, use_gs); MODE = "geosketch" if use_gs else "full"; timings = {}
SCAN = V2WORK / "integration_scan_geosketch"
scan = json.load(open(SCAN / "integration_choice.json")); method, variant = scan["method"], scan["cc_variant"]
VARIANTS = {"none": [], "partial": ["CC_difference"], "full": ["S_score", "G2M_score"]}; keys = VARIANTS[variant]
adata.obs["CC_difference"] = adata.obs["S_score"] - adata.obs["G2M_score"]
print(f"{MODE}: {adata.n_obs:,} nuclei | selected in the sweep: {method}, cell-cycle variant '{variant}' ({scan['date']})")
show(rn_tables_init())

# %% [markdown]
# ## PCA (selected cell-cycle treatment)

# %%
t0 = time.time()
hvg = adata.var_names[adata.var.highly_variable]
x = ad.AnnData(X=adata[:, hvg].layers["lognorm"].copy(), obs=adata.obs[["S_score", "G2M_score", "CC_difference"]].copy())
if keys: sc.pp.regress_out(x, keys, n_jobs=NCPU)
sc.pp.pca(x, n_comps=NPC, random_state=0)
adata.obsm[f"X_pca_{variant}"] = x.obsm["X_pca"]; del x; timings[f"pca_{variant}"] = time.time() - t0
print(f"PCA ({len(hvg)} variable genes, {NPC} components): {timings[f'pca_{variant}']:.0f} s")

# %% [markdown]
# ## Integration

# %%
MODELS = V2WORK / "models" / MODE; MODELS.mkdir(parents=True, exist_ok=True)
t0 = time.time(); hist = None; graph = None
if method in ("scVI", "scANVI"):
    lat_f = MODELS / variant / "latent.npz"; assert lat_f.exists(), f"{lat_f} missing: run chapter 06a first"
    lat = np.load(lat_f, allow_pickle=True); assert (lat["obs_names"] == np.asarray(adata.obs_names)).all()
    print("models of the sweep reused (never overwritten):", lat_f.parent)
    adata.obsm[f"X_scVI_{variant}"] = lat["X_scVI"]; adata.obsm[f"X_scANVI_{variant}"] = lat["X_scANVI"]
    pr = pd.read_csv(MODELS / variant / "scanvi_predictions.csv").set_index("cell_id").reindex(adata.obs_names)
    adata.obs[f"cta_scanvi_{variant}"] = pd.Categorical(pr["label"].values); adata.obs[f"cta_scanvi_prob_{variant}"] = pr["prob"].values
    tj = json.loads((MODELS / variant / "timing.json").read_text()); timings["scVI"] = tj["scVI_s"]; timings["scANVI"] = tj["scANVI_s"]
    hist = pd.read_csv(MODELS / variant / "history.csv")
elif method == "harmony":
    import harmonypy
    ho = harmonypy.run_harmony(np.asarray(adata.obsm[f"X_pca_{variant}"]), adata.obs, [BATCH], max_iter_harmony=20, random_state=0)
    Z = np.asarray(ho.Z_corr); adata.obsm[f"X_harmony_{variant}"] = Z.T if Z.shape[0] == NPC else Z; timings["harmony"] = time.time() - t0
elif method == "bbknn":
    import bbknn
    bb = ad.AnnData(obs=adata.obs[[BATCH]].copy(), obsm={"X_pca": adata.obsm[f"X_pca_{variant}"]})
    bbknn.bbknn(bb, batch_key=BATCH, use_rep="X_pca", n_pcs=NPC, neighbors_within_batch=3)
    adata.obsp["bbknn_connectivities"] = bb.obsp["connectivities"]; adata.obsp["bbknn_distances"] = bb.obsp["distances"]; graph = "bbknn"; timings["bbknn"] = time.time() - t0
elif method == "unintegrated":
    pass
else:
    raise NotImplementedError(method)
rep = {"unintegrated": f"X_pca_{variant}", "bbknn": f"X_pca_{variant}"}.get(method, f"X_{method}_{variant}")
print(f"integration {method}: latent space / graph basis {rep} {adata.obsm[rep].shape}")

# %% [markdown]
# ## First UMAP (scanpy defaults)

# %%
t0 = time.time()
if graph == "bbknn":
    adata.obsp["connectivities"] = adata.obsp["bbknn_connectivities"]; adata.obsp["distances"] = adata.obsp["bbknn_distances"]
    adata.uns["neighbors"] = {"connectivities_key": "connectivities", "distances_key": "distances", "params": {"method": "umap", "n_neighbors": 15}}
else:
    sc.pp.neighbors(adata, use_rep=rep, random_state=0)
sc.tl.umap(adata, random_state=0); adata.obsm[f"X_umap_{method}_{variant}"] = adata.obsm["X_umap"].copy(); timings["umap"] = time.time() - t0
cl_pal = dict(zip(adata.obs.clusterName.cat.categories, adata.uns["clusterName_colors"]))
if f"cta_scanvi_{variant}" in adata.obs:                   # scANVI labels = manuscript cell types: same colours
    for c in (f"cta_scanvi_{variant}",):
        adata.obs[c] = pd.Categorical(adata.obs[c].astype(str)); add_cta_colors(adata, c, cl_pal)
    adata.obs["cta_scanvi"] = adata.obs[f"cta_scanvi_{variant}"]; adata.obs["cta_scanvi_prob"] = adata.obs[f"cta_scanvi_prob_{variant}"]
    add_cta_colors(adata, "cta_scanvi", cl_pal)
choice = dict(scan, rep=rep, umap=f"X_umap_{method}_{variant}", graph=graph, object=MODE, n_cells=int(adata.n_obs),
              date=datetime.date.today().isoformat(), timings_s={k: round(t, 1) for k, t in timings.items()},
              selected_on="geosketch sweep (chapters 06a / 06b)", status="pending analyst confirmation")
(V2WORK / f"integration_choice_{MODE}.json").write_text(json.dumps(choice, indent=1))
(V2WORK / "integration_choice.json").write_text(json.dumps(choice, indent=1))      # read by the process map
set_default_reduction(adata, choice["umap"], note=f"{method} on {MODE} ({adata.n_obs:,} nuclei); chosen in the geosketch sweep: {scan['rule']}; UMAP parameters: next chapter")
adata.uns["integration_benchmark"] = json.dumps(choice)
PH = {"G1": "#BEBEBE", "S": "#3264B9", "G2M": "#C669FF"}
s_pal = adata.obs.drop_duplicates("sampleName").set_index("sampleName").sampleColor.astype(str).to_dict()
g_pal = adata.obs.drop_duplicates("sample_group").set_index("sample_group").groupColor.astype(str).to_dict()
items = []
for col, t, pal in (("clusterName", "manuscript cell type", cl_pal), ("sample_group", "sample group", g_pal), ("sampleName", "core (batch)", s_pal), ("Phase", "cell-cycle phase", PH)):
    fig = embedding_plot(adata, "X_umap", col, f"{method}: {t}", NOTE, palette=pal)
    base = f"umap_integrated_{safe(col)}"; rn_save_fig(fig, base, dpi=110); plt.close(fig)
    items.append(dict(label=t, base=base, text=f"UMAP (scanpy defaults) of the {method} integration (cell-cycle variant '{variant}') coloured by {t} ({NOTE})."))
show(rn_dropdown_figures("umap_integrated", items, prompt="Colour by:"))

# %%
if hist is not None:
    fig, ax = plt.subplots(figsize=(7.5, 4))
    for n, d in hist.groupby("model"):
        ax.plot(d.epoch, d.elbo_train, label=f"{n} train", lw=1)
        if "elbo_validation" in d: ax.plot(d.epoch, d.elbo_validation, ls="--", lw=1, label=f"{n} validation")
    ax.set_xlabel("epoch"); ax.set_ylabel("ELBO"); ax.legend(frameon=False, fontsize=7); ax.set_title(f"{method} training ({NOTE})", loc="left")
    fig_show(fig, "integration_training", f"Training curves of scVI (early stopping) and scANVI on {adata.n_obs:,} nuclei.")
table_show(pd.DataFrame([dict(step=k, seconds=round(t, 1)) for k, t in timings.items()]), "integration_timings_full", f"Run time per step ({NOTE}).")

# %% [markdown]
# ## scANVI prediction vs manuscript cell type
#
# scANVI was trained with the manuscript label (`renamedFinal`), so the agreement is a re-substitution accuracy (training labels), not an independent validation.

# %%
if "cta_scanvi" in adata.obs:
    a1 = adata.obs["clusterName"].astype(str); a2 = adata.obs["cta_scanvi"].astype(str); agree = (a1 == a2).mean()
    tab = pd.crosstab(a1.rename("manuscript clusterName"), a2.rename("scANVI")); frac = tab.div(tab.sum(1), axis=0)
    fig, ax = plt.subplots(figsize=(11, 9))
    sns.heatmap(frac, cmap="Blues", vmin=0, vmax=1, ax=ax, linewidths=0, cbar_kws={"label": "fraction of manuscript type"}); ax.tick_params(labelsize=7)
    ax.set_title(f"Manuscript cell type vs scANVI prediction ({100 * agree:.1f}% identical)", loc="left")
    fig_show(fig, "scanvi_vs_manuscript", f"scANVI-predicted cell type (columns) against the manuscript cell type used for training (rows) for the {NOTE}; {100 * agree:.1f}% identical.")
    per = pd.DataFrame({"nuclei": a1.value_counts(), "identical_pct": (a1 == a2).groupby(a1).mean().mul(100).round(1)}).sort_values("nuclei", ascending=False)
    table_show(per.reset_index().rename(columns={"index": "manuscript cell type"}), "scanvi_vs_manuscript_table", "Per manuscript cell type: nuclei and percent with the same scANVI prediction.")
    print(f"identical cell type for {100 * agree:.1f}% of {len(a1):,} nuclei")

# %%
check_conventions(adata, strict=True)
sec = json.loads(adata.uns.get("sections_run", "[]")); adata.uns["sections_run"] = json.dumps(sec + ["06_integration"])
save_latest(adata, design, ROOT, MODE, "06_integration.ipynb")
