# title: Average expression per cluster
# %% [markdown]
# # Average expression per cell type
#
# Re-creates the legacy chapter "Calculate Average Expression Per Cluster": mean normalised expression (log1p of the
# DecontX counts scaled to the median library size) per cell type, and per cell type and sample group. The full tables
# are available as Excel downloads; the dynamic tables show the 200 genes with the highest variance across cell types.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("11_average_expression.ipynb")
import scanpy as sc
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)

# %%
def group_mean(keys):
    g = adata.obs[keys].astype(str).agg("_".join, axis=1) if isinstance(keys, list) else adata.obs[keys].astype(str)
    out = {}
    X = adata.layers["lognorm"]
    for k, idx in g.groupby(g.values).indices.items(): out[k] = np.asarray(X[idx].mean(0)).ravel()
    return pd.DataFrame(out, index=adata.var_names)
avg = group_mean("clusterName"); avg2 = group_mean(["clusterName", "sample_group"])
avg.to_csv(V2WORK / f"average_expression_clusterName_{'geosketch' if use_gs else 'full'}.csv")
order = avg.var(1).sort_values(ascending=False).index
show(rn_tables_init())
table_show(avg.loc[order].round(4).reset_index(names="gene"), "average_expression_per_celltype",
           f"Mean log-normalised expression per cell type (all {avg.shape[0]:,} genes in the Excel file, sorted by variance across cell types; {NOTE}).")
table_show(avg2.loc[order].round(4).reset_index(names="gene"), "average_expression_per_celltype_and_group",
           f"Mean log-normalised expression per cell type and sample group ({NOTE}).")
