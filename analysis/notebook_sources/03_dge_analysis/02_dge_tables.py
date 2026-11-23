# title: DGE tables
# %% [markdown]
# # DGE result tables
#
# One table per contrast (drop-down), the combined wide table (legacy layout: `contrast_<n>_logFC_<name>`, `contrast_<n>_padj_<name>`, `contrast_<n>_lg10p_<name>` per contrast) and the comparison of the primary
# **patient-level** analysis with the **core-level** sensitivity analysis. `DGE_Status`: padj < 0.05 and |logFC| above two standard deviations of the contrast's log fold changes (legacy rule);
# `padj05_Status`: padj < 0.05 only. Positive logFC = higher in IPF.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("02_dge_tables.ipynb")
use_gs = geosketch_mode(design, USE_GEOSKETCH)
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
DGE_DIR = WORK / "03_dge_analysis" / ("geosketch" if use_gs else "full"); CORE_DIR = DGE_DIR / "core_level"
NOTE = "geosketch, 50,000 nuclei" if use_gs else "full object"
res = pd.read_csv(DGE_DIR / "dge_results_long_annotated.csv"); info = pd.read_csv(DGE_DIR / "dge_contrast_info.csv")
res_c = pd.read_csv(CORE_DIR / "dge_results_long_annotated.csv"); info_c = pd.read_csv(CORE_DIR / "dge_contrast_info.csv")
tested = info[info.status == "ok"].contrast.tolist(); print(len(tested), "contrasts with results (patient level);", int((info_c.status == "ok").sum()), "at core level")

# %%
show(rn_tables_init())
cnt = res.groupby("contrast").padj05_Status.value_counts().unstack(fill_value=0).reindex(columns=["Up", "Down", "n.s."], fill_value=0).reindex(tested)
fig, ax = plt.subplots(figsize=(max(8, 0.3 * len(cnt)), 4.5))
x = np.arange(len(cnt)); ax.bar(x, cnt.Up, color="#B2182B", label="up in IPF"); ax.bar(x, -cnt.Down, color="#2166AC", label="up in Control")
ax.set_xticks(x); ax.set_xticklabels([c.replace("DGE_", "").replace("_IPF_vs_", " ").split(" ")[0] for c in cnt.index], rotation=90, fontsize=6); ax.axhline(0, color="black", lw=0.6)
ax.set_ylabel("genes"); ax.legend(frameon=False); ax.set_title("Differentially expressed genes per cell type (patient-level pseudobulk)", loc="left")
fig_show(fig, "dge_counts", f"Number of genes up (red) and down (blue) in IPF per cell type (padj < 0.05; patient-level pseudobulk, {NOTE}).")
items = [dict(label=c.replace("DGE_", ""), df=res[res.contrast == c].sort_values("pval").drop(columns=["contrast"]),
              base=f"dge_table_{safe(c)}", text=f"glmGamPoi results for {c} (patient-level pseudobulk, sorted by p value; {NOTE}).") for c in tested]
show(rn_dropdown_tables("dge_tables", items, prompt="Contrast:"))

# %%
wide = []
for i, c in enumerate(tested, 1):
    d = res[res.contrast == c].set_index("gene")[["logFC", "padj", "lg10p", "baseMean"]]
    d.columns = [f"contrast_{i}_{k}_{c}" for k in ["logFC", "padj", "lg10p", "baseMean"]]; wide.append(d)
wide = pd.concat(wide, axis=1).reset_index(names="gene") if wide else pd.DataFrame()
wide.to_csv(DGE_DIR / "dge_results_wide.csv", index=False)
table_show(wide, "dge_table_combined", f"Combined DGE table of all tested contrasts (legacy column layout; patient-level pseudobulk, {NOTE}).")

# %% [markdown]
# ## Sensitivity: patient-level (primary) vs core-level pseudobulk
#
# Core-level pseudobulks have more replicates (cores) but cores of the same patient are correlated, so core-level p values are expected to be smaller (anti-conservative).
# The table compares the number of genes with padj < 0.05, their overlap and the Spearman correlation of the log fold changes of all genes tested in both analyses.

# %%
rows = []
for c in tested:
    a = res[res.contrast == c].set_index("gene"); b = res_c[res_c.contrast == c].set_index("gene") if c in set(res_c.contrast) else None
    sa = set(a.index[a.padj < 0.05])
    if b is None: rows.append(dict(celltype=c.replace("DGE_", "").split("_IPF_vs_")[0], n_DE_patient=len(sa), n_DE_core=np.nan)); continue
    sb = set(b.index[b.padj < 0.05]); com = a.index.intersection(b.index)
    rows.append(dict(celltype=c.replace("DGE_", "").split("_IPF_vs_")[0], n_DE_patient=len(sa), n_DE_core=len(sb), n_overlap=len(sa & sb),
                     n_patient_groups=f"{int(info.set_index('contrast').loc[c, 'n_samples_a'])} IPF / {int(info.set_index('contrast').loc[c, 'n_samples_b'])} Ctrl",
                     n_core_groups=f"{int(info_c.set_index('contrast').loc[c, 'n_samples_a'])} IPF / {int(info_c.set_index('contrast').loc[c, 'n_samples_b'])} Ctrl",
                     spearman_logFC=spearmanr(a.loc[com, "logFC"], b.loc[com, "logFC"], nan_policy="omit")[0], n_genes_common=len(com)))
cmp_ = pd.DataFrame(rows); cmp_.to_csv(DGE_DIR / "sensitivity_patient_vs_core.csv", index=False)
table_show(cmp_.round(3), "dge_sensitivity", f"Patient-level (primary) vs core-level (sensitivity) pseudobulk DGE per cell type ({NOTE}).")
fig, ax = plt.subplots(figsize=(4.8, 4.5))
ax.scatter(cmp_.n_DE_patient + 1, cmp_.n_DE_core + 1, s=22, c="#B2182B"); mx = max(cmp_.n_DE_patient.max(), cmp_.n_DE_core.max()) + 1
ax.plot([1, mx], [1, mx], ls="dotted", c="#666666"); ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("DE genes, patient level + 1"); ax.set_ylabel("DE genes, core level + 1"); ax.set_title("DE genes per cell type", loc="left")
fig_show(fig, "dge_sensitivity_counts", f"Genes with padj < 0.05 per cell type: core-level (sensitivity) against patient-level (primary) pseudobulk; each point is a cell type, dotted line = identity ({NOTE}).")
