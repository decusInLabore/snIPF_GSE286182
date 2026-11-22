# title: Heatmaps, dotplots and violin plots
# %% [markdown]
# # Heatmaps, dotplots and violin plots
#
# Re-creates the legacy chapters 14A-C. The heatmap shows the top five markers per cell type (chapter 12) as row
# z-scores of the mean expression per cell type and sample group (blue-white-red); the dotplot shows canonical lung
# markers split by sample group; violin plots show canonical markers per cell type and sample group.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("13_heatmaps_dotplots_violins.ipynb")
import scanpy as sc, matplotlib.pyplot as plt, seaborn as sns
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
adata.X = adata.layers["lognorm"]
cl_pal = dict(zip(adata.obs.clusterName.cat.categories, adata.uns["clusterName_colors"]))
sig = pd.read_csv(V2WORK / f"cluster_markers_{'geosketch' if use_gs else 'full'}.csv")

# %% [markdown]
# ## Heatmap

# %%
top = sig.groupby("clusterName").head(5); genes = list(dict.fromkeys(top.gene))
grp = adata.obs.clusterName.astype(str) + " | " + adata.obs.sample_group.astype(str)
M = pd.DataFrame({k: np.asarray(adata[idx, genes].X.mean(0)).ravel() for k, idx in grp.groupby(grp.values).indices.items()}, index=genes)
cols_ = sorted(M.columns, key=lambda c: (c.split(" | ")[0], c.split(" | ")[1])); M = M[cols_]
cc = pd.DataFrame({"cell type": [cl_pal[c.split(" | ")[0]] for c in cols_],
                   "sample group": [{"Control": "#3264B9", "IPF": "#C669FF"}[c.split(" | ")[1]] for c in cols_]}, index=cols_)
g = clustermap_samples(M, col_colors=cc, row_cluster=False, col_cluster=False, figsize=(max(12, 0.22 * len(cols_)), max(10, 0.12 * len(genes))),
                       xticklabels=True, yticklabels=True)
g.ax_heatmap.tick_params(labelsize=5); g.fig.suptitle(f"Top 5 markers per cell type: row z-score of mean expression ({NOTE})", x=0.02, ha="left")
show(rn_tables_init())
fig_show(g.fig, "heatmap_top5_markers", f"Top five marker genes per cell type (rows, ordered by cell type) as row z-scores of the mean "
         f"log-normalised expression per cell type and sample group (columns; colour bars: cell type and sample group; {NOTE}).")
table_show(M.round(4).reset_index(names="gene"), "heatmap_top5_markers_values", "Mean expression values behind the heatmap.")

# %% [markdown]
# ## Dotplot of canonical lung markers

# %%
canon = ["SFTPC", "AGER", "SCGB1A1", "SCGB3A2", "FOXJ1", "KRT5", "KRT17", "MUC5B", "COL1A1", "PDGFRA", "ACTA2", "PECAM1", "CA4",
         "PROX1", "PTPRC", "CD68", "MARCO", "FCN1", "CD3E", "NKG7", "MS4A1", "JCHAIN", "TPSAB1", "SPP1", "MKI67"]
canon = [x for x in canon if x in adata.var_names]
dp = sc.pl.dotplot(adata, canon, groupby=["clusterName", "sample_group"], standard_scale="var", return_fig=True, show=False,
                   figsize=(max(10, 0.35 * len(canon)), 14))
dp.make_figure()
fig_show(dp.fig, "dotplot_canonical_markers", f"Canonical lung cell markers per cell type and sample group: dot size = fraction of "
         f"expressing cells, colour = mean expression scaled per gene ({NOTE}).")

# %% [markdown]
# ## Violin plots

# %%
items = []
for gname in canon:
    d = pd.DataFrame({"expr": adata[:, gname].X.toarray().ravel(), "clusterName": adata.obs.clusterName.values, "group": adata.obs.sample_group.values})
    fig, ax = plt.subplots(figsize=(14, 4))
    sns.violinplot(data=d, x="clusterName", y="expr", hue="group", split=True, palette={"Control": "#3264B9", "IPF": "#C669FF"},
                   inner=None, linewidth=0.3, density_norm="width", cut=0, ax=ax)
    ax.tick_params(axis="x", rotation=90, labelsize=7); ax.set_xlabel(""); ax.set_ylabel(f"{gname} (log-normalised)")
    ax.legend(frameon=False); ax.set_title(f"{gname}", loc="left")
    base = f"violin_{safe(gname)}"; rn_save_fig(fig, base, dpi=110); plt.close(fig)
    items.append(dict(label=gname, base=base, text=f"Expression of {gname} per cell type, Control (left half, blue) vs IPF (right half, purple; {NOTE})."))
show(rn_dropdown_figures("violins_canonical", items, prompt="Gene:"))
