# title: DGE tables
# %% [markdown]
# # DGE result tables
#
# One table per contrast (drop-down) and the combined wide table (legacy layout: `contrast_<n>_logFC_<name>`,
# `contrast_<n>_padj_<name>`, `contrast_<n>_lg10p_<name>` per contrast). `DGE_Status`: padj < 0.05 and |logFC| above two
# standard deviations of the contrast's log fold changes (legacy rule).

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("02_dge_tables.ipynb")
use_gs = geosketch_mode(design, USE_GEOSKETCH)
import matplotlib.pyplot as plt
DGE_DIR = V2WORK / "dge" / ("geosketch" if use_gs else "full"); NOTE = "geosketch" if use_gs else "full object"
res = pd.read_csv(DGE_DIR / "dge_results_long_annotated.csv"); info = pd.read_csv(DGE_DIR / "dge_contrast_info.csv")
tested = info[info.status == "ok"].contrast.tolist(); print(len(tested), "contrasts with results")

# %%
show(rn_tables_init())
cnt = res.groupby("contrast").DGE_Status.value_counts().unstack(fill_value=0).reindex(columns=["Up", "Down", "n.s."], fill_value=0).reindex(tested)
fig, ax = plt.subplots(figsize=(max(8, 0.3 * len(cnt)), 4.5))
x = np.arange(len(cnt)); ax.bar(x, cnt.Up, color="#B2182B", label="up in IPF / first group"); ax.bar(x, -cnt.Down, color="#2166AC", label="up in Control / second group")
ax.set_xticks(x); ax.set_xticklabels([c.replace("DGE_", "") for c in cnt.index], rotation=90, fontsize=6); ax.axhline(0, color="black", lw=0.6)
ax.set_ylabel("genes"); ax.legend(frameon=False); ax.set_title("Differentially expressed genes per contrast", loc="left")
fig_show(fig, "dge_counts", f"Number of genes up (red) and down (blue) per contrast (padj < 0.05, |logFC| > 2 SD; pseudobulk of the {NOTE}).")
items = [dict(label=c.replace("DGE_", ""), df=res[res.contrast == c].sort_values("pval").drop(columns=["contrast"]),
              base=f"dge_table_{safe(c)}", text=f"glmGamPoi results for {c} (sorted by p value; pseudobulk of the {NOTE}).") for c in tested]
show(rn_dropdown_tables("dge_tables", items, prompt="Contrast:"))

# %%
wide = []
for i, c in enumerate(tested, 1):
    d = res[res.contrast == c].set_index("gene")[["logFC", "padj", "lg10p", "baseMean"]]
    d.columns = [f"contrast_{i}_{k}_{c}" for k in ["logFC", "padj", "lg10p", "baseMean"]]; wide.append(d)
wide = pd.concat(wide, axis=1).reset_index(names="gene") if wide else pd.DataFrame()
wide.to_csv(DGE_DIR / "dge_results_wide.csv", index=False)
table_show(wide, "dge_table_combined", f"Combined DGE table of all contrasts (legacy column layout; pseudobulk of the {NOTE}).")
