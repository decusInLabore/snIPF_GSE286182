# title: Integration (all cells)
# %% [markdown]
# # Integration (all cells)
#
# The cell-cycle treatment and the integration method chosen in the two scouting chapters on the geosketch (**QC:
# cell-cycle regression scan** and **QC: integration method scan**) are applied to the analysed object: with the
# full-data switch (`objects.use_geosketch: false` or `SNIPF632_USE_GEOSKETCH=0`) to **all cells**. Only the selected
# method is trained (analyst decision 2026-11-22); the benchmark is not repeated.
#
# * PCA of the log-normalised variable genes with the selected cell-cycle treatment;
# * the selected integration (scANVI: scVI pre-training, then scANVI with the harmonised author labels as seeds and
#   `Unknown` for unlabelled cells), trained in a clean python process (`lib/train_scvi.py`);
# * UMAP on the integrated latent space (`X_umap` default), and the scANVI cell-type predictions for every cell
#   (`cta_scanvi`, `cta_scanvi_prob`; used as `clusterName` in the next chapter);
# * concordance of the transferred cell types with the geosketch scouting run on the cells shared by both objects.

# %%
design, samples = setup_chapter("06_integration.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, matplotlib.pyplot as plt, seaborn as sns, time, subprocess
A_ = design["analysis"]; BATCH = A_["integration_batch_key"]; LABEL = A_["integration_bio_label"]; NPC = int(A_["n_pcs"])
NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "8")); sc.settings.n_jobs = NCPU
adata, use_gs = load_input(design, ROOT)
NOTE = object_note(adata, use_gs); MODE = "geosketch" if use_gs else "full"; timings = {}
SCAN = V2WORK / "integration_scan_geosketch"
scan = json.load(open(SCAN / "integration_choice.json")); method, variant = scan["method"], scan["cc_variant"]
VARIANTS = {"none": [], "partial": ["CC_difference"], "full": ["S_score", "G2M_score"]}; keys = VARIANTS[variant]
adata.obs["CC_difference"] = adata.obs["S_score"] - adata.obs["G2M_score"]
print(f"{MODE}: {adata.n_obs:,} cells | selected in the scan: {method}, cell-cycle variant '{variant}' ({scan['date']})")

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
t0 = time.time(); hist = None
if method in ("scVI", "scANVI"):
    hv = adata[:, hvg].copy()
    hv.layers["counts_int"] = hv.layers["decontX_counts"].copy(); hv.layers["counts_int"].data = np.round(hv.layers["counts_int"].data)
    hv.layers["counts_int"].eliminate_zeros()
    hv.obs = hv.obs[[BATCH, "meta_Dataset", LABEL] + keys].copy()
    for k_ in list(hv.layers):
        if k_ != "counts_int": del hv.layers[k_]
    hv.obsm = {}; hv.varm = {}; hv.obsp = {}; hv.uns = {}
    max_ep = 20 if DEV else min(400, int(np.round(20000 / hv.n_obs * 400)) + 50)
    lat_f = MODELS / variant / "latent.npz"
    if use_gs and lat_f.exists() and (np.load(lat_f, allow_pickle=True)["obs_names"] == np.asarray(adata.obs_names)).all():
        print("geosketch mode: models of the scouting run reused (never overwritten)"); del hv
    else:
        inp = MODELS / f"input_{variant}.h5ad"; hv.write_h5ad(inp); del hv
        r = subprocess.run([sys.executable, str(Path.cwd().parent / "lib" / "train_scvi.py"), str(inp), str(MODELS / variant), BATCH, LABEL,
                            str(max_ep), str(5 if DEV else 30), ",".join(keys)], capture_output=True, text=True)
        print(r.stdout[-500:]); assert r.returncode == 0 and "TRAIN_OK" in r.stdout, r.stderr[-3000:]; inp.unlink()
    lat = np.load(MODELS / variant / "latent.npz", allow_pickle=True); assert (lat["obs_names"] == np.asarray(adata.obs_names)).all()
    adata.obsm[f"X_scVI_{variant}"] = lat["X_scVI"]; adata.obsm[f"X_scANVI_{variant}"] = lat["X_scANVI"]
    pr = pd.read_csv(MODELS / variant / "scanvi_predictions.csv").set_index("cell_id").reindex(adata.obs_names)
    adata.obs[f"cta_scanvi_{variant}"] = pd.Categorical(pr["label"].values); adata.obs[f"cta_scanvi_prob_{variant}"] = pr["prob"].values
    tj = json.loads((MODELS / variant / "timing.json").read_text()); timings["scVI"] = tj["scVI_s"]; timings["scANVI"] = tj["scANVI_s"]
    hist = pd.read_csv(MODELS / variant / "history.csv")
elif method == "harmony":
    import harmonypy
    ho = harmonypy.run_harmony(np.asarray(adata.obsm[f"X_pca_{variant}"]), adata.obs, [BATCH], max_iter_harmony=20, random_state=0)
    Z = np.asarray(ho.Z_corr); adata.obsm[f"X_harmony_{variant}"] = Z.T if Z.shape[0] == NPC else Z; timings["harmony"] = time.time() - t0
else:
    raise NotImplementedError(f"method {method}: add it here (the scan selected it)")
rep = f"X_{method}_{variant}"
print(f"integration {method}: {sum(v for k, v in timings.items() if not k.startswith('pca')):.0f} s; latent space {rep} {adata.obsm[rep].shape}")

# %% [markdown]
# ## UMAP

# %%
t0 = time.time()
sc.pp.neighbors(adata, use_rep=rep, random_state=0)
sc.tl.umap(adata, random_state=0); adata.obsm[f"X_umap_{method}_{variant}"] = adata.obsm["X_umap"].copy(); timings["umap"] = time.time() - t0
if "cta_scanvi_" + variant in adata.obs:
    adata.obs["cta_scanvi"] = adata.obs[f"cta_scanvi_{variant}"]; adata.obs["cta_scanvi_prob"] = adata.obs[f"cta_scanvi_prob_{variant}"]
choice = dict(scan, rep=rep, umap=f"X_umap_{method}_{variant}", object=MODE, n_cells=int(adata.n_obs),
              date=datetime.date.today().isoformat(), timings_s={k: round(t, 1) for k, t in timings.items()},
              selected_on="geosketch scouting run (chapters 06a / 06b)")
(V2WORK / f"integration_choice_{MODE}.json").write_text(json.dumps(choice, indent=1))
set_default_reduction(adata, choice["umap"], note=f"{method} on {MODE} ({adata.n_obs:,} cells); selected in the geosketch scan: {scan['rule']}")
adata.uns["integration_benchmark"] = json.dumps(choice)
cl_pal = dict(zip(adata.obs.clusterName.cat.categories, adata.uns["clusterName_colors"])) if "clusterName_colors" in adata.uns else None
PH = {"G1": "#BEBEBE", "S": "#3264B9", "G2M": "#C669FF"}
items = []
for col, t, pal in (("cta_scanvi", "scANVI cell type", None), ("cta_author_harmonised", "harmonised author label", None),
                    ("meta_Dataset", "dataset", None), ("meta_Diagnosis", "diagnosis", None), ("Phase", "cell-cycle phase", PH)):
    if col not in adata.obs: continue
    fig = embedding_plot(adata, "X_umap", col, f"{method}: {t}", NOTE, palette=pal)
    base = f"umap_integrated_{safe(col)}"; rn_save_fig(fig, base, dpi=110); plt.close(fig)
    items.append(dict(label=t, base=base, text=f"UMAP of the {method} integration (cell-cycle variant '{variant}') coloured by {t} ({NOTE})."))
show(rn_tables_init())
show(rn_dropdown_figures("umap_integrated", items, prompt="Colour by:"))

# %%
if hist is not None:
    fig, ax = plt.subplots(figsize=(7.5, 4))
    for n, d in hist.groupby("model"):
        ax.plot(d.epoch, d.elbo_train, label=f"{n} train", lw=1)
        if "elbo_validation" in d: ax.plot(d.epoch, d.elbo_validation, ls="--", lw=1, label=f"{n} validation")
    ax.set_xlabel("epoch"); ax.set_ylabel("ELBO"); ax.legend(frameon=False, fontsize=7); ax.set_title(f"{method} training ({NOTE})", loc="left")
    fig_show(fig, "integration_training", f"Training curves of scVI (early stopping) and scANVI on {adata.n_obs:,} cells.")
table_show(pd.DataFrame([dict(step=k, seconds=round(t, 1)) for k, t in timings.items()]), "integration_timings_full", f"Run time per step ({NOTE}).")

# %% [markdown]
# ## Concordance with the geosketch scouting run
#
# The geosketch cells are a subset of this object; their transferred cell types from the scouting run are compared with
# the ones from this model.

# %%
if not use_gs and "cta_scanvi" in adata.obs:
    _, sk_path = object_paths(design, ROOT)
    sk = ad.read_h5ad(sk_path, backed="r"); shared = adata.obs_names.intersection(sk.obs_names)
    a1 = sk.obs.loc[shared, "cta_scanvi"].astype(str); a2 = adata.obs.loc[shared, "cta_scanvi"].astype(str)
    agree = (a1 == a2).mean()
    tab = pd.crosstab(a1.rename("geosketch"), a2.rename("all cells")); frac = tab.div(tab.sum(1), axis=0)
    fig, ax = plt.subplots(figsize=(11, 9))
    sns.heatmap(frac, cmap="Blues", vmin=0, vmax=1, ax=ax, linewidths=0, cbar_kws={"label": "fraction of geosketch label"}); ax.tick_params(labelsize=7)
    ax.set_title(f"Cell types: geosketch scouting run vs all cells ({len(shared):,} shared cells, {100 * agree:.1f}% identical)", loc="left")
    fig_show(fig, "celltype_concordance_geosketch_full", f"Transferred cell types (scANVI) of the {len(shared):,} geosketch cells: scouting "
             f"run (rows) vs the model trained on all cells (columns); {100 * agree:.1f}% identical.")
    per = pd.DataFrame({"cells": a1.value_counts(), "identical_pct": (a1 == a2).groupby(a1).mean().mul(100).round(1)}).sort_values("cells", ascending=False)
    table_show(per.reset_index().rename(columns={"index": "geosketch cell type"}), "celltype_concordance_table",
               "Per geosketch cell type: cells and percent with the same cell type in the all-cell model.")
    print(f"identical cell type for {100 * agree:.1f}% of {len(shared):,} shared cells")
else:
    print("geosketch mode: concordance not applicable")

# %%
for c in [c for c in adata.obs.columns if c.startswith("cta_scanvi")]:
    if adata.obs[c].dtype == object: adata.obs[c] = adata.obs[c].astype("category")
check_conventions(adata, strict=True)
sec = json.loads(adata.uns.get("sections_run", "[]")); adata.uns["sections_run"] = json.dumps(sec + ["06_integration"])
save_latest(adata, design, ROOT, MODE, "06_integration.ipynb")
