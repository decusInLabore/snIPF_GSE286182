# title: Pseudobulk DGE (glmGamPoi)
# %% [markdown]
# # Pseudobulk differential gene expression (glmGamPoi)
#
# As in the legacy DGE analysis, IPF and Control are compared **per cell type** with a pseudobulk negative-binomial
# GLM (**glmGamPoi**, R): raw UMI counts are summed per sample and cell type (`sampleName` x `clusterName`). V2 adds the
# dataset as a covariate (design `~ meta_Diagnosis + meta_Dataset`; legacy: diagnosis only), requires at least
# 10 cells per pseudobulk sample and at least 3 samples per group, and tests the contrast **IPF - Control** with the
# quasi-likelihood F test of `glmGamPoi::test_de`. The legacy fibroblast sub-type contrasts use the GSE135893 author
# labels (*HAS1 High* and *PLIN2+* fibroblasts, *Myofibroblasts*, *Fibroblasts*) within GSE135893; contrasts between two
# cell types of the same samples are paired (`~ sampleName + group`).
#
# Following the [best-practices DGE chapter](https://www.sc-best-practices.org/conditions/differential_gene_expression.html),
# DGE on pseudobulks is the recommended approach. **On the geosketch the pseudobulks hold few cells per sample, so this
# run is a technical test; the results for interpretation come from the full object.**

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Compare conditions with **pseudobulk** methods (counts summed per sample and cell type): the sample, not the cell, is the unit of replication. Single-cell tests that treat cells as replicates produce many false positives.
#
# Further reading: [Differential gene expression](https://www.sc-best-practices.org/conditions/differential_gene_expression.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("01_dge_pseudobulk.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, matplotlib.pyplot as plt, fast_matrix_market as fmm
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
DG = design["dge"]; MINC, MINS = int(DG["min_cells_per_pseudobulk"]), int(DG["min_samples_per_group"])
DGE_DIR = V2WORK / "dge" / ("geosketch" if use_gs else "full"); (DGE_DIR / "pb").mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## Contrasts

# %%
obs = adata.obs; contr = []
for ct in sorted(obs.clusterName.astype(str).unique()):
    contr.append(dict(contrast=f"DGE_{ct}_IPF_vs_{ct}_Control", type="diagnosis", celltype_col="clusterName", group_a=f"{ct}|IPF",
                      group_b=f"{ct}|Control", design="~ meta_Diagnosis + meta_Dataset", paired=False))
FIB = {"HAS1HighFib": "HAS1 High Fibroblasts", "PLIN2posFib": "PLIN2+ Fibroblasts", "Fib": "Fibroblasts", "Myofib": "Myofibroblasts"}
for name in DG["extra_contrasts"]:
    a_, b_ = name.split("_vs_"); (fa, da), (fb, db) = a_.rsplit("_", 1), b_.rsplit("_", 1)
    contr.append(dict(contrast=f"DGE_{name}", type="fibroblast (GSE135893 author labels)", celltype_col="cta_author_GSE135893",
                      group_a=f"{FIB[fa]}|{da}", group_b=f"{FIB[fb]}|{db}", design=("~ sampleName + group" if da == db else "~ group"), paired=(da == db)))
contr = pd.DataFrame(contr)

# %%
# pseudobulk raw counts per (cell-type column, cell type, sample)
rows, mats = [], []
for col in contr.celltype_col.unique():
    o = obs[obs[col].notna()]
    key = o[col].astype(str) + "|" + o.meta_Diagnosis.astype(str) + "||" + o.sampleName.astype(str)
    for k, idx in key.groupby(key.values).indices.items():
        cells = adata.obs_names.get_indexer(o.index[idx])
        grp, s = k.split("||"); ct, dx = grp.split("|")
        rows.append(dict(pb_id=f"{col}::{k}", celltype_col=col, celltype=ct, group=grp, meta_Diagnosis=dx, sampleName=s, n_cells=len(cells)))
        mats.append(sp.csr_matrix(adata.layers["counts"][cells].sum(0)))
pbm = pd.DataFrame(rows).merge(samples[["sampleName", "meta_Dataset"]], on="sampleName", how="left")
P = sp.vstack(mats).tocsr()
fmm.mmwrite(str(DGE_DIR / "pb" / "counts.mtx"), P.T.tocoo()); pbm.to_csv(DGE_DIR / "pb" / "coldata.csv", index=False)
pd.Series(adata.var_names).to_csv(DGE_DIR / "pb" / "genes.txt", index=False, header=False)
contr.to_csv(DGE_DIR / "contrasts.csv", index=False)
print(f"{len(pbm):,} pseudobulk samples x {P.shape[1]:,} genes; median cells {pbm.n_cells.median():.0f}")

# %%
DGE_DIR_str = str(DGE_DIR)  # rpy2 converts str, not pathlib.Path

# %%
%%R -i DGE_DIR_str -i MINC -i MINS
suppressMessages({library(glmGamPoi); library(Matrix); library(BiocParallel)})
dd <- as.character(DGE_DIR_str)
cnt <- as(readMM(file.path(dd, "pb", "counts.mtx")), "CsparseMatrix")
rownames(cnt) <- readLines(file.path(dd, "pb", "genes.txt"))
cd <- read.csv(file.path(dd, "pb", "coldata.csv"), stringsAsFactors = FALSE); colnames(cnt) <- cd$pb_id
ctr <- read.csv(file.path(dd, "contrasts.csv"), stringsAsFactors = FALSE)
run_contrast <- function(i) {
  r <- ctr[i, ]
  sel <- cd$celltype_col == r$celltype_col & cd$group %in% c(r$group_a, r$group_b) & cd$n_cells >= MINC
  m <- cd[sel, ]; n_a <- sum(m$group == r$group_a); n_b <- sum(m$group == r$group_b)
  info <- data.frame(contrast = r$contrast, n_samples_a = n_a, n_samples_b = n_b, cells_a = sum(m$n_cells[m$group == r$group_a]),
                     cells_b = sum(m$n_cells[m$group == r$group_b]), status = "ok", design_used = r$design)
  if (n_a < MINS || n_b < MINS) { info$status <- "skipped: < min samples per group"; return(list(info = info, res = NULL)) }
  y <- as.matrix(cnt[, m$pb_id, drop = FALSE]); keep <- rowSums(y >= 5) >= MINS; y <- y[keep, , drop = FALSE]
  m$grp <- factor(ifelse(m$group == r$group_a, "A", "B"), levels = c("B", "A")); rownames(m) <- m$pb_id
  if (r$paired) {
    shared <- intersect(m$sampleName[m$grp == "A"], m$sampleName[m$grp == "B"])
    m <- m[m$sampleName %in% shared, ]; y <- y[, m$pb_id, drop = FALSE]
    if (length(shared) < MINS) { info$status <- "skipped: < min paired samples"; return(list(info = info, res = NULL)) }
    X <- model.matrix(~ factor(sampleName) + grp, data = m)
  } else if (grepl("meta_Dataset", r$design) && length(unique(m$meta_Dataset)) > 1 &&
             all(table(m$meta_Dataset, m$grp) >= 0)) {
    X <- model.matrix(~ grp + factor(meta_Dataset), data = m); info$design_used <- "~ group + meta_Dataset"
    if (qr(X)$rank < ncol(X)) { X <- model.matrix(~ grp, data = m); info$design_used <- "~ group (dataset confounded)" }
  } else { X <- model.matrix(~ grp, data = m); info$design_used <- "~ group" }
  stopifnot(identical(rownames(X), colnames(y)))
  fit <- glm_gp(y, design = X, size_factors = "normed_sum", on_disk = FALSE)
  res <- test_de(fit, contrast = grpA)
  nf <- t(t(y) / fit$size_factors); res$baseMean <- rowMeans(nf)
  res$contrast <- r$contrast
  list(info = info, res = res)
}
out <- bplapply(seq_len(nrow(ctr)), function(i) tryCatch(run_contrast(i), error = function(e) list(
  info = data.frame(contrast = ctr$contrast[i], n_samples_a = NA, n_samples_b = NA, cells_a = NA, cells_b = NA,
                    status = paste("error:", conditionMessage(e)), design_used = NA), res = NULL)),
  BPPARAM = MulticoreParam(workers = max(1, min(8, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))))))
info <- do.call(rbind, lapply(out, `[[`, "info")); res <- do.call(rbind, lapply(out, `[[`, "res"))
write.csv(info, file.path(dd, "dge_contrast_info.csv"), row.names = FALSE)
if (!is.null(res)) write.csv(res, file.path(dd, "dge_results_long.csv"), row.names = FALSE)
cat("glmGamPoi", as.character(packageVersion("glmGamPoi")), ":", sum(info$status == "ok"), "of", nrow(info), "contrasts tested\n")
if (any(grepl("^error", info$status))) print(info[grepl("^error", info$status), c("contrast", "status")])
if (sum(info$status == "ok") == 0) stop("no contrast could be tested - see dge_contrast_info.csv")

# %%
info = pd.read_csv(DGE_DIR / "dge_contrast_info.csv")
res = pd.read_csv(DGE_DIR / "dge_results_long.csv") if (DGE_DIR / "dge_results_long.csv").exists() else pd.DataFrame(
    columns=["name", "pval", "adj_pval", "f_statistic", "df1", "df2", "lfc", "baseMean", "contrast"])
res = res.rename(columns={"name": "gene", "lfc": "logFC", "adj_pval": "padj"})
# legacy significance rule: |logFC| > 2 SD of the contrast's logFC and padj < 0.05
sd2 = res.groupby("contrast").logFC.transform(lambda x: 2 * x.std())
res["lfc_cut_2SD"] = sd2
res["DGE_Status"] = np.where((res.padj < 0.05) & (res.logFC > sd2), "Up", np.where((res.padj < 0.05) & (res.logFC < -sd2), "Down", "n.s."))
res["lg10p"] = -np.log10(res.padj.clip(lower=res.padj[res.padj > 0].min() if (res.padj > 0).any() else 1e-300))
res.to_csv(DGE_DIR / "dge_results_long_annotated.csv", index=False)
summ = info.merge(res.groupby("contrast").DGE_Status.value_counts().unstack(fill_value=0).reset_index(), on="contrast", how="left")
show(rn_tables_init())
table_show(summ, "dge_contrast_overview", f"Contrasts: samples and cells per group (pseudobulks with >= {MINC} cells), design used, status and number of "
           f"up/down-regulated genes (padj < 0.05 and |logFC| > 2 SD of the contrast; {NOTE}).")

# %% [markdown]
# ## Cells used per contrast

# %%
items = []
xy = np.asarray(adata.obsm["X_umap"])
for r in contr.itertuples():
    o = adata.obs; ct_a, dx_a = r.group_a.split("|"); ct_b, dx_b = r.group_b.split("|")
    ma = ((o[r.celltype_col].astype(str) == ct_a) & (o.meta_Diagnosis.astype(str) == dx_a)).values
    mb = ((o[r.celltype_col].astype(str) == ct_b) & (o.meta_Diagnosis.astype(str) == dx_b)).values
    if ma.sum() + mb.sum() == 0: continue
    fig, ax = plt.subplots(figsize=(5.5, 5))
    ax.scatter(xy[:, 0], xy[:, 1], s=0.3, c="#BEBEBE", linewidths=0, rasterized=True)
    ax.scatter(xy[mb, 0], xy[mb, 1], s=2, c="#2166AC", linewidths=0, rasterized=True, label=f"{r.group_b} ({mb.sum():,})")
    ax.scatter(xy[ma, 0], xy[ma, 1], s=2, c="#B2182B", linewidths=0, rasterized=True, label=f"{r.group_a} ({ma.sum():,})")
    ax.set_xticks([]); ax.set_yticks([]); ax.grid(False); ax.legend(frameon=False, fontsize=7, markerscale=4, loc="lower left")
    ax.set_title(r.contrast.replace("DGE_", ""), loc="left", fontsize=9)
    base = f"dge_cells_{safe(r.contrast)}"; rn_save_fig(fig, base, dpi=100); plt.close(fig)
    items.append(dict(label=r.contrast.replace("DGE_", ""), base=base, text=f"Cells of {r.group_a} (red) and {r.group_b} (blue) used for {r.contrast} ({NOTE})."))
show(rn_dropdown_figures("dge_cell_selection", items, prompt="Contrast:"))
