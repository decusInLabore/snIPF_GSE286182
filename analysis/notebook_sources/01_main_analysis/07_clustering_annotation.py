# title: Clustering and cell-type annotation
# %% [markdown]
# # Clustering and cell-type annotation
#
# * **`clusterName`** stays the manuscript cell types (GEO `renamedFinal`, 47 types) with the manuscript colours (`design/manuscript_celltype_colors.csv`; the column `color_source` of that sheet
#   states which colours are taken from the manuscript figure and which are derived from the lineage colour). `cta_author_lineage` (GEO `cellTypeCat`) is the lineage level.
# * **Leiden clustering** on the neighbour graph of the selected integration with the `n_neighbors` of the selected UMAP: resolution sweep `cta_leiden_r0_1` ... `cta_leiden_r1_0`
#   (every column with a `_color` column) and `cta_leiden` = the design resolution (0.2).
# * **CellTypist** with three references, each checked against the manuscript cell types: (i) the project model trained on the project 578 geosketch (`analysis/models/IPF578_geosketch_clusterName.pkl`, 38 types, single-cell
#   reference; `cta_celltypist_IPF578` per-cell label = primary, `_mv` majority voting over the Leiden clusters, `_conf` probability of the best label), (ii) the Human Lung Cell Atlas model (`Human_Lung_Atlas.pkl`,
#   `cta_celltypist_HLCA`, `_mv`, `_conf`), and (iii) the earlier GSE135893 CellTypist prediction imported from `data/celltypist.annotation.csv` (`cta_celltypist_GSE135893`). Input for (i) and (ii): raw counts,
#   `normalize_total(1e4)` + `log1p`. All references are single-cell atlases applied to single nuclei (domain shift).
# * Concordance of every annotation with the manuscript cell types: heatmaps and agreement numbers.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Leiden clustering at several resolutions shows how stable the partition is; the resolution is a choice, not a ground truth.
# - Reference-based label transfer is fast and consistent, but should be checked against marker genes and an independent classifier; a classifier trained on cells can mislabel nuclei.
#
# Further reading: [Clustering](https://www.sc-best-practices.org/cellular_structure/clustering.html){target="_blank"} · [Annotation](https://www.sc-best-practices.org/cellular_structure/annotation.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("07_clustering_annotation.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, matplotlib.pyplot as plt, seaborn as sns
from sklearn.metrics import adjusted_rand_score as ARI, normalized_mutual_info_score as NMI
NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "8")); sc.settings.n_jobs = NCPU
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH, force="geosketch"); NOTE = object_note(adata, use_gs)
choice = json.loads(adata.uns["integration_benchmark"]); print("integration:", choice["method"], choice["rep"], "| UMAP:", choice["umap"])
RES0 = float(design["analysis"]["cluster_resolution"]); NN = int(choice.get("umap_n_neighbors", 15))
show(rn_tables_init())
cl_pal = dict(zip(adata.obs.clusterName.cat.categories, adata.uns["clusterName_colors"]))

# %% [markdown]
# ## clusterName: manuscript cell types

# %%
cs = pd.read_csv(REPO / "design" / "manuscript_celltype_colors.csv")
ct = (adata.obs.groupby("clusterName", observed=True).agg(nuclei=("clusterName", "size"), clusterColor=("clusterColor", "first"), lineage=("cta_author_lineage", "first")).reset_index()
      .merge(cs[["clusterName", "color_source"]].drop_duplicates("clusterName"), on="clusterName", how="left"))
fig = embedding_plot(adata, "X_umap", "clusterName", "Manuscript cell types (clusterName)", NOTE, palette=cl_pal)
ax = fig.axes[0]; xy = pd.DataFrame(adata.obsm["X_umap"][:, :2], index=adata.obs_names).groupby(adata.obs.clusterName.values, observed=True).median()
for n, r in xy.iterrows(): ax.text(r[0], r[1], n, fontsize=6, ha="center", va="center", weight="bold")
fig_show(fig, "umap_clusterName", f"UMAP coloured by manuscript cell type (clusterName = GEO renamedFinal; manuscript colours; {NOTE}).")
table_show(ct, "clusterName_colours", f"Manuscript cell types in the {NOTE} with colour and colour source (manuscript_Fig1B_bioRxiv = taken from the manuscript figure; derived_from_manuscript_lineage_colour = shade of the manuscript lineage colour).")

# %% [markdown]
# ## Leiden resolution sweep

# %%
if choice.get("graph") == "bbknn":
    adata.obsp["connectivities"] = adata.obsp["bbknn_connectivities"]; adata.obsp["distances"] = adata.obsp["bbknn_distances"]
    adata.uns["neighbors"] = {"connectivities_key": "connectivities", "distances_key": "distances", "params": {"method": "umap"}}
else:
    sc.pp.neighbors(adata, n_neighbors=NN, use_rep=choice["rep"], random_state=0)
RES = [round(0.1 * i, 1) for i in range(1, 11)]
for r in RES:
    k = f"cta_leiden_r{safe(r)}"
    sc.tl.leiden(adata, resolution=r, key_added=k, flavor="igraph", n_iterations=2, random_state=0)
    lv = sorted(adata.obs[k].unique(), key=int); adata.obs[k] = pd.Categorical(adata.obs[k].astype(str), categories=[str(x) for x in lv])
    add_cta_colors(adata, k, categorical_colors([str(x) for x in lv]))
adata.obs["cta_leiden"] = adata.obs[f"cta_leiden_r{safe(RES0)}"]; add_cta_colors(adata, "cta_leiden", dict(zip(adata.obs.cta_leiden.cat.categories, adata.uns[f"cta_leiden_r{safe(RES0)}_colors"])))
sweep = pd.DataFrame([dict(resolution=r, column=f"cta_leiden_r{safe(r)}", clusters=adata.obs[f"cta_leiden_r{safe(r)}"].nunique(),
                           ARI_vs_clusterName=ARI(adata.obs.clusterName, adata.obs[f"cta_leiden_r{safe(r)}"]), NMI_vs_clusterName=NMI(adata.obs.clusterName, adata.obs[f"cta_leiden_r{safe(r)}"])) for r in RES])
table_show(sweep.round(4), "leiden_sweep_table", f"Leiden resolution sweep on the {choice['method']} neighbour graph (n_neighbors {NN}; {NOTE}): clusters and agreement with the manuscript cell types.")
items = []
for r in RES:
    k = f"cta_leiden_r{safe(r)}"
    fig = embedding_plot(adata, "X_umap", k, f"Leiden resolution {r}: {adata.obs[k].nunique()} clusters", NOTE, palette=dict(zip(adata.obs[k].cat.categories, adata.uns[f"{k}_colors"])))
    base = f"umap_leiden_{safe(r)}"; rn_save_fig(fig, base, dpi=110); plt.close(fig)
    items.append(dict(label=f"resolution {r}", base=base, text=f"Leiden clusters at resolution {r} on the {choice['method']} integration ({NOTE})."))
show(rn_dropdown_figures("leiden_sweep", items, prompt="Resolution:"))

# %% [markdown]
# ## CellTypist: project model trained on the 578 geosketch

# %%
import celltypist, celltypist.models as cmodels
print("celltypist", celltypist.__version__)
ct_in = ad.AnnData(X=adata.layers["counts"].astype(np.float32).copy(), obs=pd.DataFrame(index=adata.obs_names), var=pd.DataFrame(index=adata.var_names))
sc.pp.normalize_total(ct_in, target_sum=1e4); sc.pp.log1p(ct_in)
over = adata.obs["cta_leiden"].astype(str).values
def run_celltypist(model, name, pal=None):
    pred = celltypist.annotate(ct_in, model=model, majority_voting=True, over_clustering=over)
    pl = pred.predicted_labels; assert (pl.index == adata.obs_names).all()
    adata.obs[name] = pd.Categorical(pl["predicted_labels"].astype(str).values)
    adata.obs[f"{name}_mv"] = pd.Categorical(pl["majority_voting"].astype(str).values)
    adata.obs[f"{name}_conf"] = pred.probability_matrix.max(axis=1).values.astype(float)
    levels = sorted(set(adata.obs[name].astype(str)) | set(adata.obs[f"{name}_mv"].astype(str)))
    p = add_cta_colors(adata, name, {l: pal[l] for l in levels if pal and l in pal}); add_cta_colors(adata, f"{name}_mv", p)
    return pred
MODEL578 = REPO / "analysis" / "models" / "IPF578_geosketch_clusterName.pkl"
col578 = pd.read_csv(REPO / "analysis" / "models" / "IPF578_clusterName_colors.csv").set_index("clusterName").clusterColor.to_dict()
pred578 = run_celltypist(str(MODEL578), "cta_celltypist_IPF578", col578)
print(adata.obs.cta_celltypist_IPF578.value_counts().head(12)); print("median conf:", adata.obs.cta_celltypist_IPF578_conf.median())

# %% [markdown]
# ## CellTypist: Human Lung Cell Atlas

# %%
cache = os.environ.get("CELLTYPIST_FOLDER", str(WORK / "analysis_cache" / "celltypist_models")); Path(cache).mkdir(parents=True, exist_ok=True)
cmodels.models_path = cache
cmodels.download_models(model=["Human_Lung_Atlas.pkl"], force_update=False)
hl = cmodels.Model.load(str(Path(cache) / "Human_Lung_Atlas.pkl"))
hlca_info = dict(celltypist_version=celltypist.__version__, model="Human_Lung_Atlas.pkl", description=str(hl.description), n_celltypes=len(hl.cell_types), n_genes=len(hl.features), cache=cache)
print(hlca_info)
predH = run_celltypist(str(Path(cache) / "Human_Lung_Atlas.pkl"), "cta_celltypist_HLCA")
(V2WORK / "celltypist_hlca_model_info.json").write_text(json.dumps(hlca_info, indent=1, default=str)); adata.uns["celltypist_HLCA_model"] = json.dumps(hlca_info, default=str)
print(adata.obs.cta_celltypist_HLCA.value_counts().head(12))

# %% [markdown]
# ## CellTypist: earlier GSE135893 prediction (imported)

# %%
prev = pd.read_csv(ROOT / design["inputs"]["celltypist_csv_previous"]).drop_duplicates("cellID").set_index("cellID").reindex(adata.obs_names)
print(f"imported from {design['inputs']['celltypist_csv_previous']}: {prev.predicted_labels_GSE135893.notna().sum():,} of {adata.n_obs:,} nuclei matched")
adata.obs["cta_celltypist_GSE135893"] = pd.Categorical(prev["predicted_labels_GSE135893"].astype(str).values)
adata.obs["cta_celltypist_GSE135893_conf"] = prev["conf_score_GSE135893"].astype(float).values
prev_pal = prev.dropna(subset=["clusterColor"]).drop_duplicates("clusterName").set_index("clusterName").clusterColor.str.upper().to_dict()   # colour where the label equals an author name in that file
lv = list(adata.obs.cta_celltypist_GSE135893.cat.categories)
pal135 = add_cta_colors(adata, "cta_celltypist_GSE135893", {l: prev_pal[l] for l in lv if l in prev_pal})
print("labels with a colour from the file:", sorted(l for l in lv if l in prev_pal), "| generated for", sorted(l for l in lv if l not in prev_pal))

# %% [markdown]
# ## Concordance with the manuscript cell types

# %%
ANN = [("cta_celltypist_IPF578", "CellTypist IPF578 (per cell, primary)"), ("cta_celltypist_IPF578_mv", "CellTypist IPF578 (majority voting)"),
       ("cta_celltypist_HLCA", "CellTypist HLCA (per cell)"), ("cta_celltypist_HLCA_mv", "CellTypist HLCA (majority voting)"),
       ("cta_celltypist_GSE135893", "CellTypist GSE135893 (imported)"), ("cta_leiden", f"Leiden resolution {RES0}")]
man = adata.obs.clusterName.astype(str)
def purity(a):    # many-to-one: each manuscript type is mapped to its most frequent label; share of nuclei carrying that label
    t = pd.crosstab(man, adata.obs[a].astype(str)); return float(t.max(1).sum() / t.values.sum())
conc = []
for a, t in ANN:
    v = adata.obs[a].astype(str)
    conc.append(dict(annotation=a, description=t, n_labels=int(v.nunique()), labels_shared_with_manuscript=int(len(set(v) & set(man))),
                     pct_same_label_name=100 * float((v == man).mean()), pct_same_name_within_shared=100 * float((v == man)[v.isin(set(man))].mean()) if v.isin(set(man)).any() else np.nan,
                     purity_many_to_one=purity(a), ARI=ARI(man, v), NMI=NMI(man, v)))
conc = pd.DataFrame(conc); conc.to_csv(V2WORK / "annotation_concordance_geosketch.csv", index=False)
table_show(conc.round(4), "annotation_concordance_table", f"Agreement of each annotation with the manuscript cell types ({NOTE}): labels shared by name, percent of nuclei with an identical label name, "
           "many-to-one purity (each manuscript type mapped to its most frequent label; share of nuclei carrying it), adjusted Rand index and normalised mutual information. Exact-name agreement is a lower bound because label vocabularies differ.")
def ct_heatmap(a, base, text, title, cutoff=0.05):
    tab = pd.crosstab(adata.obs.clusterName, adata.obs[a]); frac = tab.div(tab.sum(1), axis=0)
    frac = frac.loc[:, frac.max(0) >= cutoff]
    fig, ax = plt.subplots(figsize=(max(7, 0.32 * frac.shape[1] + 4), max(7, 0.25 * frac.shape[0] + 2)))
    sns.heatmap(frac, cmap="Blues", vmin=0, vmax=1, ax=ax, cbar_kws={"label": "fraction of manuscript type"}, linewidths=0)
    ax.set_title(title, loc="left"); ax.tick_params(labelsize=7); ax.set_ylabel("manuscript clusterName"); ax.set_xlabel(a)
    rn_save_fig(fig, base); plt.close(fig); return dict(label=title, base=base, text=text)
it = [ct_heatmap(a, f"crosstab_clusterName_{safe(a)}", f"Fraction of each manuscript cell type (rows, clusterName) assigned to each {t} label (columns with at least 5% in one row; {NOTE}).", f"clusterName vs {t}") for a, t in ANN]
show(rn_dropdown_figures("annotation_crosstabs", it, prompt="Comparison:"))

# %%
items = []
for a, t in ANN[:5]:
    pal = dict(zip(adata.obs[a].cat.categories, adata.uns[f"{a}_colors"]))
    fig = embedding_plot(adata, "X_umap", a, t, NOTE, palette=pal); base = f"umap_{safe(a)}"; rn_save_fig(fig, base, dpi=110); plt.close(fig)
    items.append(dict(label=t, base=base, text=f"UMAP coloured by {t} ({NOTE})."))
fig, ax = plt.subplots(figsize=(7, 4)); sns.histplot(adata.obs[["cta_celltypist_IPF578_conf"]].assign(model="IPF578").rename(columns={"cta_celltypist_IPF578_conf": "conf"}).pipe(
    lambda d: pd.concat([d, pd.DataFrame({"conf": adata.obs.cta_celltypist_HLCA_conf, "model": "HLCA"})])), x="conf", hue="model", bins=50, element="step", ax=ax, palette={"IPF578": "#3264B9", "HLCA": "#C669FF"})
ax.set_xlabel("CellTypist probability of the best label"); ax.set_title("Prediction confidence", loc="left")
base = "celltypist_confidence"; rn_save_fig(fig, base); plt.close(fig); items.append(dict(label="CellTypist confidence", base=base, text=f"Distribution of the CellTypist probability of the best label per nucleus ({NOTE})."))
show(rn_dropdown_figures("umap_annotations", items, prompt="Annotation:"))
per = (adata.obs.groupby("clusterName", observed=True).apply(lambda d: pd.Series({"nuclei": len(d), "pct_IPF578_same_name": 100 * (d.cta_celltypist_IPF578.astype(str) == d.name).mean(),
        "top_IPF578_label": d.cta_celltypist_IPF578.astype(str).value_counts().index[0], "top_HLCA_label": d.cta_celltypist_HLCA.astype(str).value_counts().index[0],
        "median_IPF578_conf": d.cta_celltypist_IPF578_conf.median()}), include_groups=False).reset_index())
table_show(per.round(3), "celltypist_per_celltype", f"Per manuscript cell type: share of nuclei with the same IPF578 label name, most frequent IPF578 and HLCA labels, median IPF578 confidence ({NOTE}).")

# %%
check_conventions(adata, strict=True)
sec = json.loads(adata.uns.get("sections_run", "[]")); adata.uns["sections_run"] = json.dumps(sec + ["07_clustering_annotation"])
save_latest(adata, design, ROOT, "geosketch" if use_gs else "full", "07_clustering_annotation.ipynb")
