# title: Disease and fibrosis effects
# %% [markdown]
# # Do the orphan genes change with disease or fibrosis grade within a cell type?
#
# This chapter re-uses the genome-wide pseudobulk tests already run on this object and reads out the orphan genes. No new model is fitted, so the orphan genes are judged by exactly the same tests as every other gene:
#
# **Change from book 07**: book *Pseudobulk DGE* now fits ambient-corrected `decontX_counts` (analyst decision 2026-12-21), so the IPF vs Control read-out here uses the decontX results. Book 07 read the raw-count results. Both versions are compared gene by gene in chapter 09, as the ambient-RNA check of the hypothesis board.
#
# | analysis | source (book · chapter) | unit and model |
# |---|---|---|
# | **IPF vs Control** | *Pseudobulk DGE* · 01 | patient × cell type pseudobulk, glmGamPoi `~ sample_group`, quasi-likelihood F test |
# | **fibrosis trend** (primary `core_SD`) | *Fibrosis progression* · 04 | core × cell type pseudobulk, glmGamPoi `~ fibrosis_z` (z-scored minus microCT surface density; positive = rises with fibrosis) |
# | **grade trend** `core_grade` | same | `~ grade` (0 Control … 3 Advanced, ordinal) |
# | **patient-level trend** `subject_SD` | same | cores summed per patient: the conservative check of the nested core design |
#
# Calls: **IPF vs Control** padj < 0.05 and |log2FC| ≥ 1. **Fibrosis trend**: FDR < 0.05 in `core_SD` *and* p < 0.05 with the same sign in the patient-level `subject_SD` analysis, because the core-level test alone is anti-conservative (cores of one patient are not independent).
# **Set-level calibration**: for each cell type, the fraction of orphan genes reaching padj < 0.05 and their mean |log2FC| are compared with 100 matched control sets (empirical p). This asks whether the orphan genes as a group respond to disease more or less than genes of the same expression level.
# Every DE result is shown as a **volcano and an MA plot**: the genome in grey, the orphan genes highlighted.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Compare conditions on pseudobulks with the patient as replicate; report the nested design.
#
# Further reading: [Differential gene expression](https://www.sc-best-practices.org/conditions/differential_gene_expression.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("04_condition_effects.ipynb")
import matplotlib.pyplot as plt, seaborn as sns
from plotnine import ggplot, aes, geom_point, geom_vline, geom_hline, geom_text, labs, scale_color_manual, theme, element_blank
SKILL = Path.cwd().parent / "claude_skills" / "bahler-gene-scan-core"
sys.path.insert(0, str(SKILL / "scripts")); import orphan_scan as osc
use_gs = geosketch_mode(design, USE_GEOSKETCH); MODE = "geosketch" if use_gs else "full"
NOTE = "geosketch, 50,000 nuclei" if use_gs else "full object"
OUT = WORK / "10_bahler_hypothesis_scan" / MODE
det = pd.read_csv(OUT / "detection_overall.tsv", sep="\t"); ctrl = pd.read_csv(OUT / "matched_controls.tsv", sep="\t")
GENES = det.loc[det.tier != "not_detected", "gene"].tolist(); TIER = det.set_index("gene").tier
sys.path.insert(0, str(Path.cwd().parent / "claude_skills" / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
GW = bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, MODE)["genome_wide_results"]
DGE = pd.read_csv(GW["dge"]); TR = pd.read_csv(GW["trend"])
print("DGE:", GW["dge"], "| trend:", GW["trend"])
DGE["celltype"] = DGE.contrast.str.replace(r"^DGE_", "", regex=True).str.replace(r"_IPF_vs_.*$", "", regex=True)
print(NOTE, f"| DGE: {DGE.contrast.nunique()} cell types, {DGE.gene.nunique():,} genes | trend: {TR.celltype.nunique()} cell types, {TR.name.nunique():,} genes")
print("orphan genes present in DGE results:", DGE.gene.isin(GENES).groupby(DGE.gene).any().sum(), "| in trend results:", TR.name[TR.name.isin(GENES)].nunique())

# %% [markdown]
# ## IPF vs Control per cell type

# %%
d = DGE[DGE.gene.isin(GENES)].copy()
d["significant"] = (d.padj < 0.05) & (d.logFC.abs() >= 1); d["direction"] = np.where(d.logFC > 0, "up in IPF", "up in Control"); d["tier"] = d.gene.map(TIER)
d.to_csv(OUT / "condition_ipf_vs_control.tsv", sep="\t", index=False)
dsig = d[d.significant].sort_values("logFC", key=np.abs, ascending=False)
print(f"{d.celltype.nunique()} cell types; {len(d):,} orphan gene x cell type tests; {len(dsig)} significant (padj < 0.05, |log2FC| ≥ 1) in {dsig.gene.nunique()} genes; "
      f"padj < 0.05 regardless of effect size: {(d.padj < 0.05).sum()}")
table_show(dsig[["gene", "celltype", "logFC", "padj", "pval", "baseMean", "direction", "tier"]], "ipf_vs_control_significant",
           f"Orphan genes changed between IPF and Control within a cell type (patient-level pseudobulk glmGamPoi; padj < 0.05 and |log2FC| ≥ 1; {NOTE}).", init=True)
cal = osc.results_vs_controls(DGE, GENES, ctrl, gene_col="gene", lfc_col="logFC", p_col="padj", context_col="celltype")
cal["fdr_frac"] = osc.bh(cal.p_frac.values); cal.to_csv(OUT / "condition_ipf_vs_control_set_calibration.tsv", sep="\t", index=False)
table_show(cal.sort_values("p_frac"), "ipf_vs_control_set_calibration",
           f"Set-level calibration per cell type: fraction of orphan genes with padj < 0.05 and their mean |log2FC|, against the mean of 100 expression-matched control sets; empirical two-sided p values ({NOTE}).")

# %%
def volcano_ma_orphans(df, lfc, p, base, title, sub):
    df = df.dropna(subset=[lfc]).copy(); df["nlp"] = -np.log10(df[p].fillna(1).clip(lower=1e-300)); df["A"] = np.log10(df["baseMean"] + 1)
    df["class"] = "genome"
    o = df.gene.isin(GENES)
    df.loc[o, "class"] = "orphan, n.s."
    df.loc[o & (df[p] < 0.05) & (df[lfc] >= 1), "class"] = "orphan, up"; df.loc[o & (df[p] < 0.05) & (df[lfc] <= -1), "class"] = "orphan, down"
    df["class"] = pd.Categorical(df["class"], ["genome", "orphan, n.s.", "orphan, up", "orphan, down"]); df = df.sort_values("class")
    lab = df[df["class"].isin(["orphan, up", "orphan, down"])]
    cols = {"genome": "#E3E3E3", "orphan, n.s.": "#555555", "orphan, up": DE_UP, "orphan, down": DE_DOWN}
    adj = dict(arrowprops=dict(arrowstyle="-", color="#333333", lw=0.5))
    v = (ggplot(df, aes(lfc, "nlp", color="class")) + geom_point(size=1.3, stroke=0) + geom_vline(xintercept=[-1, 1], linetype="dashed", color="#666666")
         + geom_hline(yintercept=-np.log10(0.05), linetype="dotted", color="#666666") + geom_text(lab, aes(lfc, "nlp", label="gene"), size=7, color="black", adjust_text=adj)
         + scale_color_manual(values=cols) + labs(title=f"{title} (volcano)", subtitle=sub, x="log2 fold change", y="-log10 (padj)") + theme_crick() + theme(legend_title=element_blank()))
    m = (ggplot(df, aes("A", lfc, color="class")) + geom_point(size=1.3, stroke=0) + geom_hline(yintercept=0, color="black") + geom_hline(yintercept=[-1, 1], linetype="dashed", color="#666666")
         + geom_text(lab, aes("A", lfc, label="gene"), size=7, color="black", adjust_text=adj)
         + scale_color_manual(values=cols) + labs(title=f"{title} (MA)", subtitle=sub, x="log10 (mean of normalised counts + 1)", y="log2 fold change") + theme_crick() + theme(legend_title=element_blank()))
    gg_save(v, base + "_volcano", 7, 5.5); gg_save(m, base + "_ma", 7, 5.5)

ct_order = d.groupby("celltype").significant.sum().sort_values(ascending=False).index.tolist()
items = []
for ct in ct_order:
    r = DGE[DGE.celltype == ct]; base = f"ipf_ctrl_{safe(ct)}"; ns = int(d[(d.celltype == ct)].significant.sum())
    volcano_ma_orphans(r, "logFC", "padj", base, f"{ct}: IPF vs Control", f"padj < 0.05 and |log2FC| ≥ 1; {ns} orphan genes significant; {NOTE}")
    for kind in ("volcano", "ma"):
        items.append(dict(label=f"{ct} · {kind}", base=f"{base}_{kind}",
                          text=f"{'Volcano' if kind == 'volcano' else 'MA'} plot of IPF vs Control in {ct} (patient-level pseudobulk glmGamPoi; red = up in IPF, blue = up in Control; grey = all other genes). Orphan genes are highlighted and labelled when significant ({NOTE})."))
show(rn_dropdown_figures("ipf_ctrl_volcano_ma", items, prompt="Select cell type:"))

# %%
G = dsig.gene.unique()
if len(G):
    M = d[d.gene.isin(G)].pivot_table(index="gene", columns="celltype", values="logFC")
    S = d[d.gene.isin(G)].pivot_table(index="gene", columns="celltype", values="significant", aggfunc="max").reindex_like(M).fillna(False).astype(bool)
    fig, ax = plt.subplots(figsize=(max(7, 0.38 * M.shape[1] + 3), max(3.5, 0.3 * len(M) + 2)))
    sns.heatmap(M, cmap=sns.blend_palette([DE_DOWN, "#FFFFFF", DE_UP], as_cmap=True), center=0, vmin=-3, vmax=3, ax=ax, cbar_kws=dict(label="log2FC IPF vs Control"))
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if S.values[i, j]: ax.scatter(j + 0.5, i + 0.5, s=12, color="black")
    ax.set_xlabel(""); ax.set_ylabel(""); ax.tick_params(axis="x", labelsize=7, rotation=90)
    ax.set_title(f"Orphan genes changed in IPF (≥ 1 cell type)\n{NOTE}; dot = padj < 0.05 and |log2FC| ≥ 1", loc="left")
    fig_show(fig, "ipf_ctrl_heatmap", f"log2 fold change IPF vs Control (patient-level pseudobulk) for orphan genes significant in at least one cell type; blank = not tested in that cell type; black dots = significant ({NOTE}).")

# %% [markdown]
# ## Trend with fibrosis (microCT surface density and grade)

# %%
t = TR[TR.name.isin(GENES)].rename(columns={"name": "gene"})
w = t.pivot_table(index=["gene", "celltype"], columns="analysis", values=["lfc", "pval", "adj_pval"])
w.columns = [f"{a}_{b}" for a, b in w.columns]; w = w.reset_index()
for c in ["lfc_core_SD", "adj_pval_core_SD", "pval_subject_SD", "lfc_subject_SD", "lfc_core_grade", "adj_pval_core_grade"]:
    if c not in w: w[c] = np.nan
w["significant"] = (w.adj_pval_core_SD < 0.05) & (w.pval_subject_SD < 0.05) & (np.sign(w.lfc_core_SD) == np.sign(w.lfc_subject_SD))
w["direction"] = np.where(w.lfc_core_SD > 0, "rises with fibrosis", "falls with fibrosis"); w["tier"] = w.gene.map(TIER)
w.to_csv(OUT / "condition_fibrosis_trend.tsv", sep="\t", index=False)
wsig = w[w.significant].sort_values("lfc_core_SD", key=np.abs, ascending=False)
print(f"{w.celltype.nunique()} cell types; {len(w):,} tests; {len(wsig)} robust trends (core FDR < 0.05 and patient-level p < 0.05, same sign) in {wsig.gene.nunique()} genes; "
      f"core-level FDR < 0.05 alone: {(w.adj_pval_core_SD < 0.05).sum()}")
table_show(wsig, "fibrosis_trend_significant", f"Orphan genes trending with fibrosis within a cell type: log2FC per SD of fibrosis (core level), FDR, the patient-level check and the ordinal grade test ({NOTE}).")
calt = osc.results_vs_controls(TR[TR.analysis == "core_SD"], GENES, ctrl, gene_col="name", lfc_col="lfc", p_col="adj_pval", context_col="celltype")
calt["fdr_frac"] = osc.bh(calt.p_frac.values); calt.to_csv(OUT / "condition_fibrosis_trend_set_calibration.tsv", sep="\t", index=False)
table_show(calt.sort_values("p_frac"), "fibrosis_trend_set_calibration", f"Set-level calibration of the fibrosis trend (core_SD) per cell type against 100 matched control sets ({NOTE}).")

# %%
items = []
tco = w.groupby("celltype").significant.sum().sort_values(ascending=False).index.tolist()
for ct in tco:
    r = TR[(TR.celltype == ct) & (TR.analysis == "core_SD")].rename(columns={"name": "gene"}); base = f"trend_{safe(ct)}"
    volcano_ma_orphans(r, "lfc", "adj_pval", base, f"{ct}: trend with fibrosis", f"core level, log2FC per SD of fibrosis; FDR < 0.05 and |log2FC| ≥ 1; {NOTE}")
    for kind in ("volcano", "ma"):
        items.append(dict(label=f"{ct} · {kind}", base=f"{base}_{kind}",
                          text=f"{'Volcano' if kind == 'volcano' else 'MA'} plot of the fibrosis trend in {ct} (core-level glmGamPoi ~ fibrosis_z; red = rises, blue = falls with fibrosis). Orphan genes are highlighted; labels mark core-level calls, the robust call additionally needs the patient-level check (table above) ({NOTE})."))
show(rn_dropdown_figures("trend_volcano_ma", items, prompt="Select cell type:"))
