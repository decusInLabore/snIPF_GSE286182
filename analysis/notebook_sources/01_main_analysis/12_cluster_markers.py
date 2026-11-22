# title: Cluster marker genes
# %% [markdown]
# # Cluster marker genes
#
# The legacy chapter "Cluster Markers By Linear Regression" used Seurat `FindAllMarkers`. V2 uses scanpy
# `rank_genes_groups` (Wilcoxon rank-sum test, each cell type against all other cells, log-normalised DecontX counts,
# Benjamini-Hochberg correction). Marker tables are filtered for adjusted p < 0.05, log2 fold change > 0.5 and detection
# in at least 25% of the cells of the cell type. On the geosketch, cell numbers differ from the full data and p values are
# indicative.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Marker p values are inflated because clusters were defined on the same data (double dipping); use them to rank genes, not as evidence.
#
# Further reading: [Annotation: marker genes](https://www.sc-best-practices.org/cellular_structure/annotation.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("12_cluster_markers.ipynb")
import scanpy as sc, matplotlib.pyplot as plt
NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "8")); sc.settings.n_jobs = NCPU
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
adata.X = adata.layers["lognorm"]

# %%
sc.tl.rank_genes_groups(adata, "clusterName", method="wilcoxon", pts=True, tie_correct=True)
mk = sc.get.rank_genes_groups_df(adata, group=None).rename(columns={"group": "clusterName", "names": "gene"})
mk = mk.rename(columns={"pct_nz_group": "pct_in_celltype", "pct_nz_reference": "pct_in_rest"})
sig = mk[(mk.pvals_adj < 0.05) & (mk.logfoldchanges > 0.5) & (mk.pct_in_celltype >= 0.25)].copy()
sig["specificity"] = sig.pct_in_celltype - sig.pct_in_rest
sig = sig.sort_values(["clusterName", "scores"], ascending=[True, False])
sig.to_csv(V2WORK / f"cluster_markers_{'geosketch' if use_gs else 'full'}.csv", index=False)
mk.to_csv(V2WORK / f"cluster_markers_all_{'geosketch' if use_gs else 'full'}.csv", index=False)
print(sig.groupby("clusterName").size().describe())

# %%
show(rn_tables_init())
table_show(sig, "cluster_markers_all", f"Marker genes of all cell types (Wilcoxon, adjusted p < 0.05, log2FC > 0.5, detected in >= 25% "
           f"of the cell type; {NOTE}).")
items = [dict(label=c, df=d.head(500), base=f"markers_{safe(c)}", text=f"Marker genes of {c} vs all other cells ({NOTE}; top 500 by score).")
         for c, d in sig.groupby("clusterName", observed=True)]
show(rn_dropdown_tables("markers_per_celltype", items, prompt="Cell type:"))

# %%
top = sig.groupby("clusterName").head(3)
genes = list(dict.fromkeys(top.gene))
dp = sc.pl.dotplot(adata, genes, groupby="clusterName", standard_scale="var", return_fig=True, show=False, figsize=(max(10, 0.28 * len(genes)), 8))
dp.make_figure(); fig = dp.fig
fig_show(fig, "dotplot_top3_markers", f"Top three marker genes per cell type (by Wilcoxon score): dot size = fraction of cells expressing, "
         f"colour = mean expression scaled per gene ({NOTE}).")
