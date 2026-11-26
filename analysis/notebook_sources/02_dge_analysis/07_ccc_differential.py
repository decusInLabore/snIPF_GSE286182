# title: Cell-cell communication: DE-based differential interactions
# %% [markdown]
# # Cell-cell communication: DE-based differential interactions
#
# The glmGamPoi pseudobulk statistics (IPF vs Control per cell type, design `~ diagnosis + dataset`) are mapped onto
# ligands of sender and receptors of receiver cell types with `liana.multi.df_to_lr`. The gene statistic is
# `sign(logFC) x sqrt(F)` (a signed, t-like value). An interaction's `interaction_stat` is the mean of its ligand and
# receptor statistics. **Up in IPF** means both partners go up in IPF and at least one is significant (padj < 0.05).
# **Down in IPF** is the same with both partners going down. Unlike the descriptive previous chapter, this approach
# accounts for samples and dataset, because it inherits the replicate-aware DGE model.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Base differential CCC on sample-level (pseudobulk) DE statistics, so that between-patient variation is respected.
# - Need expression of ligand and receptor in a minimum fraction of cells of the sender and receiver (here 10 %).
# - Read results as candidate signalling axes for follow-up, not as proof of altered signalling.
#
# Further reading: [Cell-cell communication (sc-best-practices)](https://www.sc-best-practices.org/mechanisms/cell_cell_communication.html){target="_blank"} · [LIANA+ DE-based CCC](https://liana-py.readthedocs.io/en/latest/notebooks/targeted.html){target="_blank"}
# :::

# %%
USE_GEOSKETCH = None    # central switch: design objects.use_geosketch / env SNIPF632_USE_GEOSKETCH
design, samples = setup_chapter("07_ccc_differential.ipynb")
import matplotlib.pyplot as plt, seaborn as sns, liana as li
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
DGE_DIR = V2WORK / "dge" / ("geosketch" if use_gs else "full")
CCC_DIR = V2WORK / "ccc" / ("geosketch" if use_gs else "full"); CCC_DIR.mkdir(parents=True, exist_ok=True)
P = design["ccc"]                      # parameters: SNIPF632.design.yaml, section ccc
CT, EXPR_PROP, MIN_CELLS, LAYER, RES, PADJ = P["groupby"], P["expr_prop"], P["min_cells"], P["layer"], P["resource"], P["de_padj"]
res = pd.read_csv(DGE_DIR / "dge_results_long_annotated.csv"); info = pd.read_csv(DGE_DIR / "dge_contrast_info.csv")
contr = pd.read_csv(DGE_DIR / "contrasts.csv").merge(info[["contrast", "status"]], on="contrast")
dxc = contr[(contr.type == "diagnosis") & (contr.celltype_col == CT) & (contr.status == "ok")]
dea = []
for _, r in dxc.iterrows():
    d = res[res.contrast == r.contrast][["gene", "logFC", "padj", "pval", "f_statistic"]].dropna(subset=["f_statistic"]).copy()
    d["stat"] = np.sign(d.logFC) * np.sqrt(d.f_statistic.clip(lower=0)); d["padj"] = d.padj.fillna(1); d[CT] = r.group_a.split("|")[0]
    dea.append(d)
dea = pd.concat(dea).set_index("gene"); dea = dea[dea.index.isin(adata.var_names)]
print(len(dxc), "cell types with IPF-vs-Control DGE:", ", ".join(sorted(dea[CT].unique())))

# %%
sub = adata[adata.obs[CT].astype(str).isin(dea[CT].unique())].copy(); sub.obs[CT] = sub.obs[CT].astype(str).astype("category")
lr = li.multi.df_to_lr(sub, dea_df=dea, groupby=CT, stat_keys=["stat", "logFC", "padj"], use_raw=False, layer=LAYER,
                       expr_prop=EXPR_PROP, min_cells=MIN_CELLS, resource_name=RES, complex_col="stat", verbose=False)
if "interaction_stat" not in lr: lr["interaction_stat"] = (lr.ligand_stat + lr.receptor_stat) / 2
up = (lr.ligand_stat > 0) & (lr.receptor_stat > 0); dn = (lr.ligand_stat < 0) & (lr.receptor_stat < 0)
anysig = np.minimum(lr.ligand_padj, lr.receptor_padj) < PADJ
lr["class"] = np.select([up & anysig, dn & anysig], ["Up in IPF", "Down in IPF"], "n.s.")
lr = lr.sort_values("interaction_stat", ascending=False); lr.to_csv(CCC_DIR / "liana_de_based_ccc.csv.gz", index=False)
show(lr["class"].value_counts().rename_axis("class").reset_index(name="interactions").to_markdown(index=False))

# %%
show(rn_tables_init())
cts = sorted(sub.obs[CT].unique()); items = []
for k, col in [("Up in IPF", "Reds"), ("Down in IPF", "Blues")]:
    m = lr[lr["class"] == k].groupby(["source", "target"]).size().unstack(fill_value=0).reindex(index=cts, columns=cts, fill_value=0)
    fig, ax = plt.subplots(figsize=(10, 8.5))
    sns.heatmap(m, cmap=col, square=True, linewidths=0.2, cbar_kws=dict(label="interactions", shrink=0.6), ax=ax)
    ax.set_xlabel("receiver (target)"); ax.set_ylabel("sender (source)"); ax.set_title(f"Differential LR interactions: {k}", loc="left")
    base = f"ccc_de_counts_{safe(k)}"; rn_save_fig(fig, base, dpi=110); plt.close(fig)
    items.append(dict(label=k, base=base, text=f"Number of LR interactions classed '{k}' per sender (rows) and receiver (columns); glmGamPoi pseudobulk statistics ({NOTE})."))
show("### Differential interactions per cell-type pair"); show(rn_dropdown_figures("ccc_de_count_heatmaps", items, prompt="Direction:"))

# %%
items = []
for k, asc in [("Up in IPF", False), ("Down in IPF", True)]:
    d = lr[lr["class"] == k]
    if not len(d): continue
    p = li.pl.tileplot(liana_res=d, fill="expr", label="padj", label_fun=lambda x: "*" if x < 0.05 else np.nan, top_n=20,
                       orderby="interaction_stat", orderby_ascending=asc, orderby_absolute=False,
                       source_title="Ligand", target_title="Receptor", figure_size=(14, 8), return_fig=True)
    base = f"ccc_de_tileplot_{safe(k)}"; gg_save(p, base, 14, 8, dpi=110)
    items.append(dict(label=k, base=base, text=f"Top 20 '{k}' LR interactions by interaction_stat. Tiles: mean expression of ligand "
                                                f"(sender) and receptor (receiver); *: DGE padj < 0.05 ({NOTE})."))
show("### Top differential interactions"); show(rn_dropdown_figures("ccc_de_tileplots", items, prompt="Direction:")) if items else show("_No differential interactions._")

# %%
cols = [c for c in ["source", "target", "ligand_complex", "receptor_complex", "class", "interaction_stat", "ligand_stat", "receptor_stat",
                    "ligand_logFC", "receptor_logFC", "ligand_padj", "receptor_padj", "ligand_expr", "receptor_expr", "ligand_props", "receptor_props"] if c in lr]
table_show(lr.loc[lr["class"] != "n.s.", cols], "ccc_de_differential", f"Differential LR interactions (IPF vs Control) from glmGamPoi pseudobulk statistics ({NOTE}).")
table_show(lr[cols], "ccc_de_all", f"All scored LR interactions with DE statistics of ligand and receptor ({NOTE}).")
