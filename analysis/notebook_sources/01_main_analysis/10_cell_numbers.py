# title: Cell numbers per cluster and sample
# %% [markdown]
# # Cell numbers per cell type and sample
#
# Re-creates the legacy chapter "Barchart N cells and Percent in Clusters". On the geosketch the counts reflect the
# geometric sketch (rare cell types are over-represented); proportions for biological interpretation come from the full
# object after approval.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Cell-type proportions are compositional (they sum to one): a change in one population shifts all others. Formal differential-abundance testing uses compositional models (e.g. scCODA) or neighbourhood methods (e.g. Milo) on the full data.
#
# Further reading: [Single-cell best practices: compositional analysis](https://www.sc-best-practices.org){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("10_cell_numbers.ipynb")
import matplotlib.pyplot as plt, seaborn as sns
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
cl_pal = dict(zip(adata.obs.clusterName.cat.categories, adata.uns["clusterName_colors"]))
order = [s for s in samples.sampleName if s in set(adata.obs.sampleName)]

# %%
n = pd.crosstab(adata.obs.sampleName, adata.obs.clusterName).reindex(order)
show(rn_tables_init())
table_show(n.reset_index(), "cells_per_sample_and_celltype", f"Number of cells per sample (rows) and cell type (columns; {NOTE}).")
items = []
for norm, t in ((False, "number of cells"), (True, "percent of cells")):
    d = n.div(n.sum(1), axis=0) * 100 if norm else n
    fig, ax = plt.subplots(figsize=(max(10, 0.22 * len(d)), 5))
    d.plot.bar(stacked=True, color=[cl_pal[c] for c in d.columns], ax=ax, width=0.9, edgecolor="none", legend=False)
    ax.set_ylabel(t); ax.set_xlabel(""); ax.tick_params(axis="x", labelsize=6)
    ax.legend(frameon=False, bbox_to_anchor=(1.01, 0.5), loc="center left", fontsize=6, ncol=2)
    ax.set_title(f"Cell types per sample ({t})", loc="left")
    base = f"barchart_samples_{'pct' if norm else 'n'}"; rn_save_fig(fig, base); plt.close(fig)
    items.append(dict(label=f"per sample: {t}", base=base, text=f"Cell types per sample, {t} ({NOTE})."))
g = pd.crosstab(adata.obs.clusterName, adata.obs.sample_group)
gp = g.div(g.sum(0), axis=1) * 100
fig, ax = plt.subplots(figsize=(12, 4.5))
gp.plot.bar(ax=ax, color=["#3264B9", "#C669FF"], width=0.8, edgecolor="none"); ax.set_ylabel("% of cells in sample group")
ax.set_xlabel(""); ax.legend(frameon=False); ax.set_title("Cell-type proportions per sample group", loc="left")
rn_save_fig(fig, "barchart_groups_pct"); plt.close(fig)
items.append(dict(label="per sample group: percent", base="barchart_groups_pct", text=f"Percentage of cells of each type per sample group ({NOTE})."))
# per-sample proportions as box plots per group (sample-level variation)
pp = (n.div(n.sum(1), axis=0) * 100).reset_index().melt(id_vars="sampleName", var_name="clusterName", value_name="pct")
pp["sample_group"] = pp.sampleName.map(samples.set_index("sampleName").sample_group)
fig, ax = plt.subplots(figsize=(14, 4.5))
sns.boxplot(data=pp, x="clusterName", y="pct", hue="sample_group", palette={"Control": "#3264B9", "IPF": "#C669FF"}, fliersize=1, linewidth=0.5, ax=ax)
ax.set_yscale("symlog", linthresh=1); ax.tick_params(axis="x", rotation=90, labelsize=7); ax.set_xlabel(""); ax.set_ylabel("% of cells per sample")
ax.legend(frameon=False); ax.set_title("Per-sample cell-type proportions", loc="left")
rn_save_fig(fig, "boxplot_sample_proportions"); plt.close(fig)
items.append(dict(label="per-sample proportions by group", base="boxplot_sample_proportions",
                  text=f"Percentage of each cell type per sample, by sample group (one point per sample; {NOTE})."))
show(rn_dropdown_figures("cell_number_bars", items, prompt="Chart:"))
table_show(pd.concat([g, gp.round(2).add_suffix("_pct")], axis=1).reset_index(), "cells_per_group", f"Cells per cell type and sample group ({NOTE}).")
