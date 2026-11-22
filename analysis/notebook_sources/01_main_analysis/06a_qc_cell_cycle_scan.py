# title: QC: cell-cycle regression scan (geosketch)
# %% [markdown]
# # QC: cell-cycle regression scan (geosketch)
#
# **Scouting run on the 50,000-cell geometric sketch.** Before the full-data analysis, the cell-cycle treatment and the
# integration method were chosen on the geosketch (analyst review 2026-11-21/22). This chapter and the next document
# these two scans; they always use the geosketch object (also in the full-data report) and change no object. The
# selected settings are applied to all cells in chapter *Integration (all cells)*.
#
# Three **cell-cycle treatments** are compared, each with four integration strategies (batch key `sampleName`; the
# diagnosis is never used as a batch variable):
#
# | cell-cycle variant | PCA-based methods (unintegrated, Harmony, BBKNN) | scVI / scANVI |
# |---|---|---|
# | `none` | PCA of the log-normalised variable genes | no covariate |
# | `partial` | regress out `S_score - G2M_score` before PCA (keeps the cycling vs non-cycling difference) | `S_score - G2M_score` as continuous covariate |
# | `full` (legacy) | regress out `S_score` and `G2M_score` before PCA | both scores as continuous covariates |
#
# **Cell-cycle metrics**: variance of the latent space explained by the S/G2M scores, separation by phase within cell
# types (phase silhouette), and co-localisation of the GSE135893 proliferating cells with their lineage, together with
# the scib-metrics total score of the best method per variant (methods: next chapter).
#
# **Selection rule** (analyst decision 2026-11-21): a variant is a **clear front-runner** if its best method's scib total
# score exceeds every other variant's best by at least 0.02 and its bio-conservation score is not lower. Without a clear
# front-runner the best-practices default is used: **no regression** (scores are computed and shown, not regressed).
#
# The scVI / scANVI models trained in the scouting run (`workdir/analysis/models/geosketch/<variant>/`) are reused;
# all other steps are recomputed with fixed seeds. Results are stored in `workdir/analysis/integration_scan_geosketch/`.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Regressing out cell-cycle scores can remove biology (proliferating cell states); compare treatments before choosing one.
# - Never use the biological condition (here IPF vs Control) as the batch variable - it would remove the signal of interest.
#
# Further reading: [Data integration](https://www.sc-best-practices.org/cellular_structure/integration.html){target="_blank"}
# :::

# %%
design, samples = setup_chapter("06a_qc_cell_cycle_scan.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, matplotlib.pyplot as plt, seaborn as sns, time, torch
A_ = design["analysis"]; BATCH = A_["integration_batch_key"]; LABEL = A_["integration_bio_label"]; NPC = int(A_["n_pcs"])
NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "8")); torch.set_num_threads(NCPU); sc.settings.n_jobs = NCPU
adata, use_gs = load_input(design, ROOT, force="geosketch")      # always the geosketch (scouting run)
NOTE = object_note(adata, use_gs) + ", scouting run"; timings = {}
adata.obs["CC_difference"] = adata.obs["S_score"] - adata.obs["G2M_score"]
VARIANTS = {"none": [], "partial": ["CC_difference"], "full": ["S_score", "G2M_score"]}
MARGIN = 0.02
PH = {"G1": "#BEBEBE", "S": "#3264B9", "G2M": "#C669FF"}
SCAN = V2WORK / "integration_scan_geosketch"; SCAN.mkdir(parents=True, exist_ok=True)


# %% [markdown]
# ## PCA per cell-cycle variant

# %%
hvg = adata.var_names[adata.var.highly_variable]
for v, keys in VARIANTS.items():
    t0 = time.time()
    x = ad.AnnData(X=adata[:, hvg].layers["lognorm"].copy(), obs=adata.obs[["S_score", "G2M_score", "CC_difference"]].copy())
    if keys: sc.pp.regress_out(x, keys, n_jobs=NCPU)
    sc.pp.pca(x, n_comps=NPC, random_state=0)
    adata.obsm[f"X_pca_{v}"] = x.obsm["X_pca"]; timings[f"pca_{v}"] = time.time() - t0
del x

# %% [markdown]
# ## Harmony, BBKNN, scVI and scANVI per variant

# %%
import harmonypy, bbknn
hv = adata[:, hvg].copy()
hv.layers["counts_int"] = hv.layers["decontX_counts"].copy(); hv.layers["counts_int"].data = np.round(hv.layers["counts_int"].data)
hv.layers["counts_int"].eliminate_zeros()
max_ep = 20 if DEV else min(400, int(np.round(20000 / hv.n_obs * 400)) + 50)
MODELS = V2WORK / "models" / "geosketch"; MODELS.mkdir(parents=True, exist_ok=True)
REPS, hist, BB = {}, [], {}
for v, keys in VARIANTS.items():
    pc = f"X_pca_{v}"; REPS[("unintegrated", v)] = pc
    t0 = time.time()
    ho = harmonypy.run_harmony(np.asarray(adata.obsm[pc]), adata.obs, [BATCH], max_iter_harmony=20, random_state=0)
    Z = np.asarray(ho.Z_corr); adata.obsm[f"X_harmony_{v}"] = Z.T if Z.shape[0] == NPC else Z
    REPS[("harmony", v)] = f"X_harmony_{v}"; timings[f"harmony_{v}"] = time.time() - t0
    t0 = time.time()
    bb = ad.AnnData(obs=adata.obs[[BATCH]].copy(), obsm={"X_pca": adata.obsm[pc]})
    bbknn.bbknn(bb, batch_key=BATCH, use_rep="X_pca", n_pcs=NPC, neighbors_within_batch=3)
    sc.tl.umap(bb, random_state=0); adata.obsm[f"X_umap_bbknn_{v}"] = bb.obsm["X_umap"]
    BB[v] = (bb.obsp["connectivities"], bb.obsp["distances"]); timings[f"bbknn_{v}"] = time.time() - t0
    # scVI / scANVI in a clean python process (the rpy2 libR pre-load slows PyTorch ~15x; see lib/train_scvi.py)
    t0 = time.time()
    hvv = hv.copy(); hvv.obs = hvv.obs[[BATCH, "meta_Dataset", LABEL] + keys].copy()
    for k_ in list(hvv.layers):
        if k_ != "counts_int": del hvv.layers[k_]
    hvv.obsm = {}; hvv.varm = {}; hvv.obsp = {}; hvv.uns = {}
    lat_f = MODELS / v / "latent.npz"
    reuse = lat_f.exists() and (np.load(lat_f, allow_pickle=True)["obs_names"] == np.asarray(adata.obs_names)).all()
    if reuse:
        print(f"{v}: scVI / scANVI of the scouting run reused ({lat_f.parent})"); del hvv
    else:
        inp = MODELS / f"input_{v}.h5ad"; hvv.write_h5ad(inp); del hvv
        import subprocess
        r = subprocess.run([sys.executable, str(Path.cwd().parent / "lib" / "train_scvi.py"), str(inp), str(MODELS / v), BATCH, LABEL,
                            str(max_ep), str(5 if DEV else 30), ",".join(keys)], capture_output=True, text=True)
        print(r.stdout[-500:]); assert r.returncode == 0 and "TRAIN_OK" in r.stdout, r.stderr[-3000:]; inp.unlink()
    lat = np.load(lat_f, allow_pickle=True)
    assert (lat["obs_names"] == np.asarray(adata.obs_names)).all()
    adata.obsm[f"X_scVI_{v}"] = lat["X_scVI"]; adata.obsm[f"X_scANVI_{v}"] = lat["X_scANVI"]
    REPS[("scVI", v)] = f"X_scVI_{v}"; REPS[("scANVI", v)] = f"X_scANVI_{v}"
    pr = pd.read_csv(MODELS / v / "scanvi_predictions.csv").set_index("cell_id").reindex(adata.obs_names)
    adata.obs[f"cta_scanvi_{v}"] = pd.Categorical(pr["label"].values); adata.obs[f"cta_scanvi_prob_{v}"] = pr["prob"].values
    tj = json.loads((MODELS / v / "timing.json").read_text()); timings[f"scVI_{v}"] = tj["scVI_s"]; timings[f"scANVI_{v}"] = tj["scANVI_s"]
    hist.append(pd.read_csv(MODELS / v / "history.csv").assign(variant=v))
hist = pd.concat(hist)

# %% [markdown]
# ## UMAPs

# %%
# UMAP of every method / variant (shown in the next chapter)
for (m, v), rep in REPS.items():
    sc.pp.neighbors(adata, use_rep=rep, key_added="nn_tmp", random_state=0)
    sc.tl.umap(adata, neighbors_key="nn_tmp", random_state=0); adata.obsm[f"X_umap_{m}_{v}"] = adata.obsm["X_umap"].copy()
del adata.uns["nn_tmp"]; adata.obsp.pop("nn_tmp_connectivities", None); adata.obsp.pop("nn_tmp_distances", None)
COMBOS = [(m, v) for v in VARIANTS for m in ["unintegrated", "harmony", "bbknn", "scVI", "scANVI"]]

# %% [markdown]
# ## scib-metrics (embedding methods)

# %%
from scib_metrics.benchmark import Benchmarker
patch_scib_umap()   # umap-learn 0.6 / scib-metrics 0.5.6 compatibility (see lib/snipf632.py)
labd = adata[adata.obs[LABEL] != "Unknown"].copy()
labd.obs[LABEL] = labd.obs[LABEL].astype(str).astype("category")
t0 = time.time()
bm = Benchmarker(labd, batch_key=BATCH, label_key=LABEL, embedding_obsm_keys=list(REPS.values()),
                 pre_integrated_embedding_obsm_key="X_pca_none", n_jobs=NCPU)
bm.benchmark(); res = bm.get_results(min_max_scale=False); timings["scib"] = time.time() - t0
mtype = res.loc["Metric Type"]; scores = res.drop(index="Metric Type").astype(float)
inv = {rep: k for k, rep in REPS.items()}
scores.index = pd.MultiIndex.from_tuples([inv[i] for i in scores.index], names=["method", "variant"])
scores = scores.sort_values("Total", ascending=False); print(scores.round(3).to_string())

# %% [markdown]
# ## Graph-based metrics (all methods including BBKNN)

# %%
from scib_metrics.nearest_neighbors import NeighborsResults
import scib_metrics
from sklearn.neighbors import NearestNeighbors
K = 30
m_lab = (adata.obs[LABEL] != "Unknown").values; keep = np.where(m_lab)[0]
lab_codes = adata.obs[LABEL].astype(str).values[keep]; bat = adata.obs[BATCH].astype(str).values[keep]
def nn_emb(X):
    d, i = NearestNeighbors(n_neighbors=K, n_jobs=NCPU).fit(X).kneighbors(X); return NeighborsResults(indices=i, distances=d.astype(np.float32))
def nn_graph(D):
    D = D.tocsr(); idx = np.zeros((D.shape[0], K), dtype=np.int64); dist = np.zeros((D.shape[0], K), dtype=np.float32)
    for i in range(D.shape[0]):
        s, e = D.indptr[i], D.indptr[i + 1]; c, v_ = D.indices[s:e], D.data[s:e]; o = np.argsort(v_)[: K - 1]
        c = np.concatenate([[i], c[o]]); v_ = np.concatenate([[0.0], v_[o]])
        if len(c) < K: c = np.pad(c, (0, K - len(c)), mode="edge"); v_ = np.pad(v_, (0, K - len(v_)), mode="edge")
        idx[i], dist[i] = c, v_
    return NeighborsResults(indices=idx, distances=dist)
grows = []
for m, v in COMBOS:
    if m == "bbknn":
        Dl = BB[v][1][keep][:, keep]; nl = nn_graph(Dl)
    else:
        nl = nn_emb(np.asarray(adata.obsm[REPS[(m, v)]])[keep])
    def safe_metric(f, *a, **k):     # a metric that fails (e.g. kBET diffusion not converging on a tiny label) is NaN, not fatal
        try: return f(*a, **k)
        except Exception as e: print(f"{m}/{v}: {getattr(f, '__name__', f)} failed: {type(e).__name__}"); return np.nan
    r = dict(method=m, variant=v, iLISI=float(safe_metric(scib_metrics.ilisi_knn, nl, bat)),
             cLISI=float(safe_metric(scib_metrics.clisi_knn, nl, lab_codes)),
             graph_connectivity=float(safe_metric(scib_metrics.graph_connectivity, nl, lab_codes)),
             kBET=float(safe_metric(scib_metrics.kbet_per_label, nl, bat, lab_codes)))
    na = safe_metric(scib_metrics.nmi_ari_cluster_labels_leiden, nl, lab_codes, optimize_resolution=True, n_jobs=NCPU)
    r.update(NMI=float(na["nmi"]) if isinstance(na, dict) else np.nan, ARI=float(na["ari"]) if isinstance(na, dict) else np.nan); grows.append(r)
gm = pd.DataFrame(grows).set_index(["method", "variant"])
gm["bio_graph"] = gm[["cLISI", "NMI", "ARI"]].mean(1, skipna=True); gm["batch_graph"] = gm[["iLISI", "graph_connectivity", "kBET"]].mean(1, skipna=True)
gm["total_graph"] = 0.6 * gm.bio_graph + 0.4 * gm.batch_graph; gm = gm.sort_values("total_graph", ascending=False)

# %% [markdown]
# ## Cell-cycle metrics

# %%
from sklearn.linear_model import LinearRegression
from sklearn.metrics import silhouette_samples
cc = adata.obs[["S_score", "G2M_score"]].values; phase = adata.obs.Phase.astype(str).values
ct = adata.obs[LABEL].astype(str).values
prolif = adata.obs.get("cta_author_GSE135893", pd.Series(index=adata.obs_names, dtype=object)).astype(str)
lineage = {"Proliferating Macrophages": "Myeloid", "Proliferating T Cells": "Lymphoid", "Proliferating Epithelial Cells": "Epithelial"}
# per-cell lineage: GSE136831 author category; GSE135893 "Immune" split into lymphoid / myeloid by author cell type; GSE128033: none
cat = adata.obs.get("cta_author_category", pd.Series(index=adata.obs_names, dtype=object)).astype(str).values.copy()
lymph135 = {"T Cells", "NK Cells", "B Cells", "Plasma Cells", "Proliferating T Cells"}
is135 = (adata.obs.meta_Dataset == "GSE135893").values
cat[is135 & (cat == "Immune")] = np.where(np.isin(prolif.values[is135 & (cat == "Immune")], list(lymph135)), "Lymphoid", "Myeloid")
rng = np.random.default_rng(0)
def cc_metrics(X):
    X = np.asarray(X); var = X.var(0)
    r2 = np.array([LinearRegression().fit(cc, X[:, j]).score(cc, X[:, j]) for j in range(X.shape[1])])
    cc_var = float((r2 * var).sum() / var.sum())
    sils = []
    for c in np.unique(ct[ct != "Unknown"]):
        idx = np.where((ct == c))[0]
        if len(set(phase[idx])) < 2 or len(idx) < 50: continue
        idx = rng.choice(idx, min(len(idx), 2000), replace=False)
        sils.append(silhouette_samples(X[idx], phase[idx]).mean())
    pidx = np.where(prolif.isin(lineage).values)[0]; coloc = np.nan
    if len(pidx) >= 10:
        nn = NearestNeighbors(n_neighbors=16, n_jobs=NCPU).fit(X).kneighbors(X[pidx], return_distance=False)[:, 1:]
        want = prolif.values[pidx]
        known = np.isin(cat, ["Myeloid", "Lymphoid", "Epithelial", "Endothelial", "Stromal", "Mesenchymal"])
        coloc = float(np.nanmean([np.mean(cat[nn[i]][known[nn[i]]] == lineage[want[i]]) if known[nn[i]].any() else np.nan
                                  for i in range(len(pidx))]))
    return dict(cc_variance_explained=cc_var, phase_silhouette_within_celltype=float(np.mean(sils)) if sils else np.nan,
                proliferating_lineage_colocalisation=coloc)
ccm = pd.DataFrame([dict(method=m, variant=v, **cc_metrics(adata.obsm[REPS[(m, v)]] if m != "bbknn" else adata.obsm[f"X_pca_{v}"]))
                    for m, v in COMBOS]).set_index(["method", "variant"])
ccm.loc[ccm.index.get_level_values("method") == "bbknn", ["cc_variance_explained", "phase_silhouette_within_celltype"]] = np.nan
print(ccm.round(3).to_string())

# %% [markdown]
# ## Cell-cycle metrics per variant

# %%
show(rn_tables_init())
fig, axes = plt.subplots(1, 3, figsize=(16, 4.5))
cm = ccm.reset_index()
for ax, col in zip(axes, ccm.columns):
    sns.barplot(data=cm, x="method", y=col, hue="variant", palette={"none": "#BEBEBE", "partial": "#7DD2FF", "full": "#3264B9"}, ax=ax)
    ax.set_title(col.replace("_", " "), loc="left", fontsize=10); ax.set_xlabel(""); ax.tick_params(axis="x", rotation=45); ax.legend(frameon=False, fontsize=7)
fig_show(fig, "cell_cycle_metrics", f"Cell-cycle metrics per integration method and cell-cycle variant ({NOTE}).")
table_show(ccm.reset_index().round(4), "cell_cycle_metrics_table", "Cell-cycle metrics per method and variant: share of latent variance "
           "explained by the S/G2M scores (lower = less cell-cycle signal), mean phase silhouette within cell types (lower = cells of one type "
           "separate less by phase), and the fraction of the 15 nearest neighbours of GSE135893 proliferating macrophages / T cells / "
           "epithelial cells that belong to their lineage (higher = cycling cells stay with their cell type). BBKNN: graph only, not computed.")
items = []
for v in VARIANTS:
    fig = embedding_plot(adata, f"X_umap_unintegrated_{v}", "Phase", f"PCA, cell cycle {v}: phase", NOTE, palette=PH)
    base = f"umap_unintegrated_{v}_phase_scan"; rn_save_fig(fig, base, dpi=110); plt.close(fig)
    items.append(dict(label=f"unintegrated / {v}", base=base, text=f"UMAP of the PCA with cell-cycle variant '{v}', coloured by cell-cycle phase ({NOTE})."))
show(rn_dropdown_figures("umap_phase_by_variant", items, prompt="Cell-cycle variant:"))

# %% [markdown]
# ## Decision: cell-cycle treatment

# %%
best_per_var = scores.reset_index().sort_values("Total", ascending=False).groupby("variant").head(1).set_index("variant")
ranked = best_per_var.sort_values("Total", ascending=False)
top_v, second = ranked.index[0], ranked.iloc[1]
bio_col = [c for c in scores.columns if c.lower().startswith("bio")][0]
clear = (ranked.Total.iloc[0] - second.Total >= MARGIN) and (ranked[bio_col].iloc[0] >= ranked[bio_col].iloc[1:].max())
variant = top_v if clear else "none"
v_rule = (f"clear front-runner: '{top_v}' total {ranked.Total.iloc[0]:.3f} vs next {second.Total:.3f} (margin >= {MARGIN}) with no lower bio-conservation"
          if clear else f"no clear front-runner (best '{top_v}' {ranked.Total.iloc[0]:.3f}, next {second.Total:.3f}; margin < {MARGIN} or lower "
          "bio-conservation): best-practices default, no regression")
table_show(ranked.reset_index()[["variant", "method", "Total", bio_col] + [c for c in ranked.columns if c.lower().startswith("batch")]].round(4),
           "cell_cycle_variant_best", f"Best integration method per cell-cycle variant (scib total = 0.6 x bio-conservation + 0.4 x batch "
           f"correction; {NOTE}).")
show(f"**Cell-cycle treatment: {variant}** ({v_rule}).")

# %%
# store the scan for the next chapter and for the full-data integration
scores.reset_index().to_csv(SCAN / "scib_scores.csv", index=False); mtype.to_csv(SCAN / "scib_metric_types.csv")
gm.reset_index().to_csv(SCAN / "graph_metrics.csv", index=False); ccm.reset_index().to_csv(SCAN / "cell_cycle_metrics.csv", index=False)
hist.to_csv(SCAN / "training_history.csv", index=False)
np.savez_compressed(SCAN / "umaps.npz", obs_names=np.asarray(adata.obs_names), **{f"{m}__{v}": adata.obsm[f"X_umap_{m}_{v}"] for m, v in COMBOS})
json.dump(dict(cc_variant=variant, cc_rule=v_rule, best_total_per_variant=ranked.Total.round(4).to_dict(), margin=MARGIN,
               n_cells=int(adata.n_obs), n_labelled=int(labd.n_obs), max_epochs_scvi=int(max_ep),
               timings_s={k: round(t, 1) for k, t in timings.items()}, date=datetime.date.today().isoformat()),
          open(SCAN / "cell_cycle_choice.json", "w"), indent=1)
print("scan results stored in", SCAN)
