# title: Gene set enrichment analysis (fgsea)
# %% [markdown]
# # Gene set enrichment analysis (fgsea)
#
# As in the legacy chapter, **fgsea** (R) tests the MSigDB Hallmark, canonical-pathway and GO biological-process
# collections on the genes of every contrast ranked by log fold change (multilevel algorithm, gene sets of 15-500 genes).
# Results are returned as CSV.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - GSEA on genes ranked by their DE statistic avoids cut-offs; interpret the normalised enrichment score (NES) together with the adjusted p value.
#
# Further reading: [Gene set enrichment and pathway analysis](https://www.sc-best-practices.org/conditions/gsea_pathway.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("05_dge_fgsea.ipynb")
use_gs = geosketch_mode(design, USE_GEOSKETCH)
import matplotlib.pyplot as plt
DGE_DIR = WORK / "03_dge_analysis" / ("geosketch" if use_gs else "full"); NOTE = "geosketch, 50,000 nuclei" if use_gs else "full object"
GS_DIR = V2WORK / "genesets"
COLL = ["Hallmark Signatures", "Pathways", "GO-BP"]
cols = pd.read_csv(GS_DIR / "collections.csv"); cols = cols[cols.label.isin(COLL)]; cols.to_csv(DGE_DIR / "fgsea_collections.csv", index=False)

# %%
DGE_DIR_str = str(DGE_DIR)  # rpy2 converts str, not pathlib.Path

# %%
%%R -i DGE_DIR_str
suppressMessages({library(fgsea); library(data.table); library(BiocParallel)})
dd <- as.character(DGE_DIR_str); res <- fread(file.path(dd, "dge_results_long_annotated.csv")); cols <- fread(file.path(dd, "fgsea_collections.csv"))
set.seed(42); out <- list()
for (k in seq_len(nrow(cols))) {
  pw <- gmtPathways(cols$file[k])
  for (cn in unique(res$contrast)) {
    d <- res[contrast == cn & is.finite(logFC)]; r <- setNames(d$logFC, d$gene); r <- r[!duplicated(names(r))]
    f <- fgsea(pathways = pw, stats = r, minSize = 15, maxSize = 500, BPPARAM = SerialParam())
    if (nrow(f)) { f$contrast <- cn; f$collection <- cols$label[k]; f$leadingEdge <- vapply(f$leadingEdge, paste, "", collapse = ","); out[[length(out) + 1]] <- f }
  }
}
fg <- if (length(out)) rbindlist(out) else data.table(pathway = character(), pval = numeric(), padj = numeric(), log2err = numeric(),
      ES = numeric(), NES = numeric(), size = integer(), leadingEdge = character(), contrast = character(), collection = character())
fwrite(fg, file.path(dd, "fgsea_results.csv"))
cat("fgsea", as.character(packageVersion("fgsea")), ":", nrow(fg), "tests\n")

# %%
fg = pd.read_csv(DGE_DIR / "fgsea_results.csv")
show(rn_tables_init())
table_show(fg[fg.padj < 0.05].sort_values(["contrast", "padj"]), "fgsea_significant", f"Significant gene sets (fgsea padj < 0.05) per contrast; NES > 0: enriched among genes up in the first group ({NOTE} patient-level pseudobulk).")
items_bar, items_v = [], []
for c, d in fg[fg.collection == "Hallmark Signatures"].groupby("contrast"):
    top = pd.concat([d[d.NES > 0].nsmallest(10, "padj"), d[d.NES < 0].nsmallest(10, "padj")]).sort_values("NES")
    fig, ax = plt.subplots(figsize=(7.5, 0.3 * len(top) + 1.5))
    ax.barh(top.pathway.str.replace("HALLMARK_", ""), top.NES, color=np.where(top.NES > 0, "#B2182B", "#2166AC"))
    for i, (nes, p) in enumerate(zip(top.NES, top.padj)): ax.text(nes, i, " *" if p < 0.05 else "", va="center", fontsize=8)
    ax.axvline(0, color="black", lw=0.6); ax.set_xlabel("NES"); ax.tick_params(axis="y", labelsize=7)
    ax.set_title(f"{c.replace('DGE_', '')}: top Hallmark gene sets (* padj < 0.05)", loc="left")
    base = f"fgsea_top_{safe(c)}"; rn_save_fig(fig, base); plt.close(fig)
    items_bar.append(dict(label=c.replace("DGE_", ""), base=base, text=f"Top up- (red) and down-regulated (blue) Hallmark gene sets of {c} by fgsea (* padj < 0.05)."))
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(d.NES, -np.log10(d.padj), c=np.where(d.padj < 0.05, np.where(d.NES > 0, "#B2182B", "#2166AC"), "#BEBEBE"), s=18)
    ax.axhline(-np.log10(0.05), ls="dotted", color="#666666"); ax.set_xlabel("NES"); ax.set_ylabel("-log10 padj")
    ax.set_title(f"{c.replace('DGE_', '')}: GSEA volcano (Hallmarks)", loc="left")
    base = f"fgsea_volcano_{safe(c)}"; rn_save_fig(fig, base); plt.close(fig)
    items_v.append(dict(label=c.replace("DGE_", ""), base=base, text=f"Diagnostic GSEA volcano plot (NES vs -log10 padj) of the Hallmark gene sets for {c}."))
if items_bar:
    show("### Top up- and down-regulated gene sets"); show(rn_dropdown_figures("fgsea_top", items_bar, prompt="Contrast:"))
    show("### Diagnostic GSEA volcano plots"); show(rn_dropdown_figures("fgsea_volcano", items_v, prompt="Contrast:"))
else:
    show("_No contrast had fgsea results at this depth (pseudobulks too small); see the contrast overview in chapter 1._")
