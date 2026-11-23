# title: Volcano, MA and violin plots
# %% [markdown]
# # Volcano, MA and violin plots
#
# Every contrast is shown as a volcano plot **and** an MA plot (house rule). Each legend links to the interactive version of the plot on the BioLOGIC website
# (project GSE286182; 2D scatterplot of the project gene table; x/y = the contrast columns `contrast_<i>_logFC_`, `contrast_<i>_lg10p_` and `add_MA_cts_MA_Avg_`). The links are generated with
# `biologic_names.dge_columns()`, the function that also names the uploaded columns (`biologic_dge_columns.csv`). Red: up in IPF, blue: up in Control; thresholds as in the tables
# (padj < 0.05, |logFC| > 2 SD of the contrast); primary patient-level pseudobulk. Violin plots show the top genes per contrast in the nuclei used.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("03_dge_volcano_ma.ipynb")
import scanpy as sc, matplotlib.pyplot as plt, seaborn as sns
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = "geosketch, 50,000 nuclei" if use_gs else object_note(adata, use_gs)
DGE_DIR = WORK / "03_dge_analysis" / ("geosketch" if use_gs else "full")
sys.path.insert(0, str(Path.cwd().parent / "claude_skills" / "sc-create-biologic-website" / "scripts")); import biologic_names as bn
PROJECT_ID, SITE = "GSE286182", "https://biologic.crick.ac.uk"
res = pd.read_csv(DGE_DIR / "dge_results_long_annotated.csv"); info = pd.read_csv(DGE_DIR / "dge_contrast_info.csv")
contr = pd.read_csv(DGE_DIR / "contrasts.csv").set_index("contrast"); tested = info[info.status == "ok"].contrast.tolist()
# same function / output as the website upload (skill sc-create-biologic-website)
bcols = bn.dge_columns(bn.tested_contrasts(DGE_DIR), PROJECT_ID, SITE); bcols.to_csv(DGE_DIR / "biologic_dge_columns.csv", index=False)
assert bcols.contrast.tolist() == tested; bcols = bcols.set_index("contrast", drop=False)
print(len(bcols), "contrasts; longest column name", max(len(x) for x in bcols[["logFC", "padj", "lg10p", "ma"]].values.ravel()), "characters")

# %%
iv, im = [], []
for c in tested:
    d = res[res.contrast == c]; a_, b_ = contr.loc[c, "group_a"].replace("|", " "), contr.loc[c, "group_b"].replace("|", " ")
    cut = float(d.lfc_cut_2SD.iloc[0])
    v, m = volcano_ma(d, gene="gene", lfc="logFC", padj="padj", basemean="baseMean", lfc_cut=cut, p_cut=0.05,
                      up_label=f"Up in {a_}", down_label=f"Up in {b_}", n_labels=10, title=c.replace("DGE_", ""),
                      subtitle=f"padj < 0.05 and |logFC| > {cut:.2f} (2 SD); patient-level pseudobulk, {NOTE}")
    bv, bm = f"volcano_{safe(c)}", f"ma_{safe(c)}"
    gg_save(v, bv, 7.5, 5.5); gg_save(m, bm, 7.5, 5.5)
    row = bcols.loc[c]
    iv.append(dict(label=c.replace("DGE_", ""), base=bv, text=f"Volcano plot of {c}: red up in {a_}, blue up in {b_}.{bn.legend_links(row, 'volcano', text='this link')}"))
    im.append(dict(label=c.replace("DGE_", ""), base=bm, text=f"MA plot of {c}: log fold change vs mean of normalised counts.{bn.legend_links(row, 'ma', text='this link')}"))
show("### Volcano plots"); show(rn_dropdown_figures("volcano_plots", iv, prompt="Contrast:"))
show("### MA plots"); show(rn_dropdown_figures("ma_plots", im, prompt="Contrast:"))

# %%
X = adata.layers["lognorm"]; items = []
for c in tested:
    r = contr.loc[c]; d = res[(res.contrast == c) & (res.DGE_Status != "n.s.")].sort_values("pval").head(6)
    if not len(d): continue
    o = adata.obs; sel = []
    for grp in (r.group_a, r.group_b):
        ct, dx = grp.split("|"); sel.append(((o[r.celltype_col].astype(str) == ct) & (o.sample_group.astype(str) == dx)).values)
    m = sel[0] | sel[1]; lab = np.where(sel[0][m], r.group_a.replace("|", " "), r.group_b.replace("|", " "))
    genes = [g for g in d.gene if g in adata.var_names]
    df = pd.DataFrame(X[np.where(m)[0]][:, adata.var_names.get_indexer(genes)].toarray(), columns=genes).assign(group=lab).melt(id_vars="group")
    fig, ax = plt.subplots(figsize=(max(6, 1.3 * len(genes)), 4))
    sns.violinplot(data=df, x="variable", y="value", hue="group", split=True, inner=None, cut=0, density_norm="width", linewidth=0.3,
                   palette={r.group_a.replace("|", " "): "#B2182B", r.group_b.replace("|", " "): "#2166AC"}, ax=ax)
    ax.set_xlabel(""); ax.set_ylabel("log-normalised expression"); ax.legend(frameon=False, fontsize=7); ax.set_title(c.replace("DGE_", ""), loc="left")
    base = f"violin_top_{safe(c)}"; rn_save_fig(fig, base, dpi=110); plt.close(fig)
    items.append(dict(label=c.replace("DGE_", ""), base=base, text=f"Single-nucleus expression of the top six DE genes (by p value) of {c}; nuclei pooled across patients ({NOTE})."))
show("### Violin plots of the top genes"); show(rn_dropdown_figures("violin_top_genes", items, prompt="Contrast:")) if items else show("_No contrast has genes passing padj < 0.05 and the 2 SD rule at this depth._")
