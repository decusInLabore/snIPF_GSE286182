# title: Cell-cycle phase
# %% [markdown]
# # Cell-cycle phase
#
# S and G2/M scores were computed on all nuclei in chapter 05 (Tirosh genes, `sc.tl.score_genes_cell_cycle`); phases are G1, S and G2M. The scores shown are the
# unregressed scores; whether they are regressed out for the integration follows the cell-cycle sweep (chapters 06a and 06b).

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Cell-cycle effects are usually scored and inspected rather than regressed out; regression is only advisable when cycling dominates the variation and is not of interest (see the cell-cycle sweep, chapter 06a).
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("09_cell_cycle.ipynb")
import scanpy as sc, matplotlib.pyplot as plt, seaborn as sns
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
PH = {"G1": "#BEBEBE", "S": "#3264B9", "G2M": "#C669FF"}

# %%
fig, axes = plt.subplots(1, 3, figsize=(19, 5.5))
embedding_plot(adata, "X_umap", "Phase", "Cell-cycle phase", NOTE, palette=PH, ax=axes[0])
embedding_plot(adata, "X_umap", "S_score", "S score", NOTE, ax=axes[1]); embedding_plot(adata, "X_umap", "G2M_score", "G2/M score", NOTE, ax=axes[2])
show(rn_tables_init())
fig_show(fig, "umap_cell_cycle", f"UMAP coloured by cell-cycle phase and by the S and G2/M scores ({NOTE}).")

# %%
items = []
for by, t in (("clusterName", "cell type"), ("sampleName", "sample")):
    tab = pd.crosstab(adata.obs[by], adata.obs.Phase, normalize="index")[["G1", "S", "G2M"]] * 100
    if by == "sampleName": tab = tab.reindex([s for s in samples.sampleName if s in tab.index])
    fig, ax = plt.subplots(figsize=(max(8, 0.22 * len(tab)), 4.5))
    tab.plot.bar(stacked=True, color=[PH[c] for c in tab.columns], ax=ax, width=0.85, edgecolor="none")
    ax.set_ylabel("% of cells"); ax.set_xlabel(""); ax.tick_params(axis="x", labelsize=6 if by == "sampleName" else 8)
    ax.legend(frameon=False, bbox_to_anchor=(1.01, 0.5), loc="center left"); ax.set_title(f"Cell-cycle phase per {t}", loc="left")
    base = f"cell_cycle_per_{safe(by)}"; rn_save_fig(fig, base); plt.close(fig)
    items.append(dict(label=t, base=base, text=f"Percentage of cells in G1, S and G2/M per {t} ({NOTE})."))
show(rn_dropdown_figures("cell_cycle_bars", items, prompt="Per:"))
tab = (adata.obs.groupby(["clusterName", "sample_group"], observed=True).Phase.value_counts(normalize=True).mul(100).round(2)
       .rename("pct").reset_index().pivot_table(index=["clusterName", "sample_group"], columns="Phase", values="pct").reset_index())
table_show(tab, "cell_cycle_table", "Percentage of cells per phase for each cell type and sample group.")
