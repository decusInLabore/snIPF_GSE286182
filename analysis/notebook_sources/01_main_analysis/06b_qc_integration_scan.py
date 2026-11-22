# title: QC: integration method scan (geosketch)
# %% [markdown]
# # QC: integration method scan (geosketch)
#
# **Sketch pilot on the 50,000-nucleus geometric sketch** (continued from the cell-cycle scan). Five integration strategies were compared
# under each of the three cell-cycle treatments: unintegrated PCA, Harmony, BBKNN, scVI and scANVI (batch key `sampleName`, 54 cores). Results come from the
# previous chapter (`workdir/analysis/integration_scan_geosketch/`); this chapter changes no object.
#
# **Scoring** ([best-practices integration chapter](https://www.sc-best-practices.org/cellular_structure/integration.html)):
# scib-metrics bio-conservation and batch-correction metrics with the manuscript cell types (`renamedFinal`, 47 types; labels with fewer than 20 nuclei excluded)
# as biological label, and graph-based metrics for all methods including BBKNN (which produces a graph, not an embedding).
#
# **Selection rule** (analyst decision 2026-11-21): within the chosen cell-cycle variant, the embedding method with the
# highest scib total score; BBKNN only if it ranks first on the graph-based metrics. scANVI is trained with the same
# labels that score bio-conservation, which favours it; scVI is its label-free counterpart and is reported as the label-free reference.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - No integration method is best for every dataset: benchmark candidates with scib metrics that balance batch removal against conservation of biology.
#
# Further reading: [Data integration](https://www.sc-best-practices.org/cellular_structure/integration.html){target="_blank"}
# :::

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("06b_qc_integration_scan.ipynb")
import anndata as ad, matplotlib.pyplot as plt, seaborn as sns
A_ = design["analysis"]; BATCH = A_["integration_batch_key"]; LABEL = A_["integration_bio_label"]
SCAN = V2WORK / "integration_scan_geosketch"
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH, force="geosketch", backed="r")   # metadata and colours only
NOTE = object_note(adata, use_gs)
scores = pd.read_csv(SCAN / "scib_scores.csv").set_index(["method", "variant"])
mtype = pd.read_csv(SCAN / "scib_metric_types.csv", index_col=0).iloc[:, 0]
gm = pd.read_csv(SCAN / "graph_metrics.csv").set_index(["method", "variant"])
hist = pd.read_csv(SCAN / "training_history.csv")
ccj = json.load(open(SCAN / "cell_cycle_choice.json")); variant = ccj["cc_variant"]
U = np.load(SCAN / "umaps.npz", allow_pickle=True); assert (U["obs_names"] == np.asarray(adata.obs_names)).all()
obs = adata.obs.copy(); uns_col = list(adata.uns["clusterName_colors"]); cats = list(adata.obs.clusterName.cat.categories)
VARIANTS = ["none", "partial", "full"]; COMBOS = [(m, v) for v in VARIANTS for m in ["unintegrated", "harmony", "bbknn", "scVI", "scANVI"]]
print("cell-cycle variant from the previous chapter:", variant)

# %% [markdown]
# ## UMAPs per method and cell-cycle variant

# %%
view = ad.AnnData(obs=obs, obsm={f"X_umap_{m}_{v}": U[f"{m}__{v}"] for m, v in COMBOS})
cl_pal = dict(zip(cats, uns_col)); PH = {"G1": "#BEBEBE", "S": "#3264B9", "G2M": "#C669FF"}
items = []
s_pal = obs.drop_duplicates("sampleName").set_index("sampleName").sampleColor.astype(str).to_dict()
for col, t, pal in (("Phase", "cell-cycle phase", PH), ("clusterName", "manuscript cell type", cl_pal), ("sampleName", "core (batch)", s_pal)):
    for m, v in COMBOS:
        fig = embedding_plot(view, f"X_umap_{m}_{v}", col, f"{m}, cell cycle {v}: {t}", NOTE, palette=pal)
        base = f"umap_{m}_{v}_{safe(col)}"; rn_save_fig(fig, base, dpi=110); plt.close(fig)
        items.append(dict(label=f"{t}: {m} / {v}", base=base, text=f"UMAP after {m} integration with cell-cycle variant '{v}', coloured by {t} ({NOTE})."))
show(rn_dropdown_figures("umap_integration_variants", items, prompt="Colour: method / cell-cycle variant:"))

# %% [markdown]
# ## scib-metrics and graph-based metrics

# %%
show(rn_tables_init())
sc_plot = scores.copy(); sc_plot.index = [f"{m} / {v}" for m, v in sc_plot.index]
fig, ax = plt.subplots(figsize=(14, 0.35 * len(sc_plot) + 2))
sns.heatmap(sc_plot, annot=True, fmt=".2f", cmap="Blues", vmin=0, vmax=1, cbar=False, ax=ax, linewidths=0, annot_kws={"fontsize": 7})
ax.set_xticklabels([f"{c}\n({mtype.get(c, '')})" for c in sc_plot.columns], rotation=90, fontsize=7); ax.set_ylabel("")
ax.set_title(f"scib-metrics on {ccj['n_labelled']:,} labelled nuclei ({ccj['n_labels']} cell types) (batch = {BATCH}, label = {LABEL})", loc="left")
fig_show(fig, "scib_metrics_heatmap", f"scib-metrics (0-1, higher is better) per integration method and cell-cycle variant, ordered by the "
         f"total score (0.6 x bio-conservation + 0.4 x batch correction); nuclei of the {NOTE} with a manuscript cell type of at least 20 nuclei.")
table_show(scores.reset_index().round(4), "scib_metrics_table", "scib-metrics scores per method and cell-cycle variant (unscaled).")
table_show(gm.reset_index().round(4), "graph_metrics_table", "Graph-based metrics on the 30-nearest-neighbour graph of every method and variant "
           "(BBKNN: its batch-balanced graph); bio_graph = mean(cLISI, NMI, ARI), batch_graph = mean(iLISI, graph connectivity, kBET), "
           "total_graph = 0.6 x bio + 0.4 x batch.")

# %% [markdown]
# ## Decision: integration method

# %%
sv = scores.xs(variant, level="variant").sort_values("Total", ascending=False); gv = gm.xs(variant, level="variant").sort_values("total_graph", ascending=False)
best_emb = sv.index[0]; method = "bbknn" if gv.index[0] == "bbknn" else best_emb
m_rule = ("BBKNN ranks first on the graph-based metrics" if method == "bbknn" else
          f"{best_emb} has the highest scib total score within variant '{variant}'; BBKNN does not rank first on the graph-based metrics")
choice = dict(method=method, cc_variant=variant, rep=(f"X_pca_{variant}" if method == "bbknn" else f"X_{method}_{variant}"),
              umap=f"X_umap_{method}_{variant}", graph=("bbknn" if method == "bbknn" else None), rule=m_rule, cc_rule=ccj["cc_rule"],
              best_total_per_variant=ccj["best_total_per_variant"], scib_total={f"{m}/{v}": round(t, 4) for (m, v), t in scores.Total.items()},
              graph_total={f"{m}/{v}": round(t, 4) for (m, v), t in gm.total_graph.items()}, object="geosketch", n_cells=ccj["n_cells"],
              date=ccj["date"], timings_s=ccj["timings_s"])
lf = sv[sv.index.isin(["unintegrated", "harmony", "scVI"])]
choice.update(label_free_best=lf.index[0], label_free_best_total=round(float(lf.Total.iloc[0]), 4), scanvi_total=round(float(sv.Total.get("scANVI", np.nan)), 4),
              counts_source_recommended=ccj.get("counts_source_recommended"), label_note="scANVI is trained with the labels used for bio-conservation scoring")
json.dump(choice, open(SCAN / "integration_choice.json", "w"), indent=1)
table_show(pd.concat([sv.reset_index().assign(variant=variant)[["variant", "method", "Total"] + [c for c in sv.columns if c.lower().startswith(("bio", "batch"))]]]).round(4),
           "integration_ranking_selected_variant", f"Ranking of the embedding methods within the selected cell-cycle variant '{variant}' (scib total score; BBKNN is judged on the graph metrics).")
show(f"**Integration: {method}** ({m_rule}); cell-cycle treatment **{variant}**; best label-free method **{lf.index[0]}** (total {lf.Total.iloc[0]:.3f}). Recommendation, pending analyst confirmation; applied to the geosketch in the next chapter.")

# %%
fig, ax = plt.subplots(figsize=(8, 4.5))
for (n, v), d in hist.groupby(["model", "variant"]):
    ax.plot(d.epoch, d.elbo_train, label=f"{n} {v}", lw=1)
ax.set_xlabel("epoch"); ax.set_ylabel("ELBO (train)"); ax.legend(frameon=False, fontsize=7, ncol=2); ax.set_title("scVI / scANVI training", loc="left")
fig_show(fig, "scvi_training", f"Training curves of scVI (max {ccj['max_epochs_scvi']} epochs, early stopping) and scANVI per cell-cycle variant ({NOTE}).")
table_show(pd.DataFrame([dict(step=k, seconds=t) for k, t in ccj["timings_s"].items()]), "integration_timings",
           "Run time per step of the scan (seconds; scVI / scANVI: training times).")
