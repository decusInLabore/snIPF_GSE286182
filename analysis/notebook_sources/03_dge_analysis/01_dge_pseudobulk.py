# title: Pseudobulk DGE (glmGamPoi)
# %% [markdown]
# # Pseudobulk differential gene expression (glmGamPoi): IPF vs Control per cell type
#
# IPF and Control are compared **per cell type** (`clusterName`, manuscript cell types) with a pseudobulk negative-binomial GLM (**glmGamPoi**, R).
# **Unit of replication.** The 54 lung cores are nested in 19 patients / donors (10 control, 9 IPF) and the diagnosis is a between-patient factor, so cores of one patient are not independent replicates.
# The **primary test is therefore patient-level**: **ambient-corrected counts (layer `decontX_counts`, DecontX per core without an empty-droplet background; summed, then rounded to integers)** are summed per patient (`meta_Subject`) and cell type, pseudobulks need at least **10 nuclei**, a contrast needs at least
# **3 patients per group**, the design is `~ sample_group` and **IPF - Control** is tested with the quasi-likelihood F test of `glmGamPoi::test_de` (`size_factors = "normed_sum"`).
# As a **sensitivity analysis** the same test is run on **core-level** pseudobulks (`sampleName`, 54 cores, same thresholds). Core-level results treat cores of one patient as independent
# (pseudoreplication, anti-conservative) and are reported alongside in the tables chapter; they are **not** uploaded to BioLOGIC.
# **Count layer (analyst decision 2026-12-21).** Until 2026-12-21 this book used the raw layer `counts`. The discovery report (book `08_discovery`, chapter 7) showed that plasma-cell immunoglobulins and the HHIP / NECAB1 losses appeared in many unrelated cell types as ambient RNA, and that `decontX_counts` removes most of that carry-over. It also showed that DecontX without a background leaves part of it, e.g. mitochondrial transcripts, so genes shared across many cell types still need care. The raw-count results are kept in `workdir/backups/20261221_03_dge_rawcounts/`.
# **Sex is not estimable**: the only female subject is a single control, so sex is fully confounded with that patient and is not modelled; all IPF patients are male.
#
# Following the [best-practices DGE chapter](https://www.sc-best-practices.org/conditions/differential_gene_expression.html), DGE on pseudobulks is the recommended approach.
# **Pilot: the object is the geosketch of 50,000 nuclei; the sketch over-samples rare states and leaves few nuclei per patient and cell type, so this run is indicative; the results for interpretation come from the full object.**

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Compare conditions with **pseudobulk** methods (counts summed per biological replicate and cell type): the patient, not the cell or the core, is the unit of replication. Single-cell tests that treat cells as replicates produce many false positives.
#
# Further reading: [Differential gene expression](https://www.sc-best-practices.org/conditions/differential_gene_expression.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("01_dge_pseudobulk.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, matplotlib.pyplot as plt, fast_matrix_market as fmm
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
COUNTS_LAYER = "decontX_counts"                   # analyst decision 2026-12-21 (was 'counts'; see 08_discovery chapter 7)
MINC, MINS = 10, 3                                   # nuclei per pseudobulk, replicates per group
DGE_DIR = WORK / "03_dge_analysis" / ("geosketch" if use_gs else "full"); CORE_DIR = DGE_DIR / "core_level"
for d_ in (DGE_DIR, CORE_DIR): (d_ / "pb").mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(Path.cwd().parent / "claude_skills" / "sc-create-biologic-website" / "scripts")); import biologic_names as bn
print(NOTE, "|", adata.shape)

# %% [markdown]
# ## Design: patients, cores and sex

# %%
meta = adata.obs.drop_duplicates("sampleName")[["sampleName", "meta_Subject", "sample_group", "meta_Sex"]]
pt = meta.drop_duplicates("meta_Subject")
show(rn_tables_init())
table_show(pd.crosstab(pt.sample_group, pt.meta_Sex).reset_index(), "dge_patients_by_sex", f"Patients by group and sex ({NOTE}). The single female is a control subject: sex is not estimable and not modelled.")
table_show(meta.groupby("sample_group", observed=True).agg(cores=("sampleName", "nunique"), patients=("meta_Subject", "nunique")).reset_index(), "dge_cores_patients", "Cores and patients per group (each patient contributes one to several cores; diagnosis is a between-patient factor).")
assert adata.obs.groupby("meta_Subject", observed=True).sample_group.nunique().max() == 1

# %% [markdown]
# ## Contrasts

# %%
obs = adata.obs
contr = pd.DataFrame([dict(contrast=f"DGE_{ct}_IPF_vs_{ct}_Control", type="diagnosis", celltype_col="clusterName", group_a=f"{ct}|IPF",
                           group_b=f"{ct}|Control", design="~ sample_group", paired=False)
                      for ct in sorted(obs.clusterName.astype(str).unique())])
assert not contr.group_a.str.count(r"\|").gt(1).any()

def pseudobulk(unit_col, out_dir):
    """sum the counts of layer COUNTS_LAYER per (clusterName, sample_group, unit_col); rounded to integers for glmGamPoi"""
    key = obs.clusterName.astype(str) + "|" + obs.sample_group.astype(str) + "||" + obs[unit_col].astype(str)
    rows, mats = [], []
    X = adata.layers[COUNTS_LAYER].tocsr()
    for k, idx in key.groupby(key.values).indices.items():
        grp, s = k.split("||"); ct, dx = grp.split("|")
        rows.append(dict(pb_id=f"clusterName::{k}", celltype_col="clusterName", celltype=ct, group=grp, sample_group=dx, unit=s, n_cells=len(idx)))
        mats.append(sp.csr_matrix(X[idx].sum(0)))
    pbm = pd.DataFrame(rows); P = sp.vstack(mats).tocsr(); P.data = np.round(P.data); P.eliminate_zeros()
    fmm.mmwrite(str(out_dir / "pb" / "counts.mtx"), P.T.tocoo()); pbm.to_csv(out_dir / "pb" / "coldata.csv", index=False)
    pd.Series(adata.var_names).to_csv(out_dir / "pb" / "genes.txt", index=False, header=False)
    contr.to_csv(out_dir / "contrasts.csv", index=False)
    return pbm

pbm = pseudobulk("meta_Subject", DGE_DIR); pbc = pseudobulk("sampleName", CORE_DIR)
print(f"patient level: {len(pbm):,} pseudobulks, median {pbm.n_cells.median():.0f} nuclei; core level: {len(pbc):,} pseudobulks, median {pbc.n_cells.median():.0f} nuclei; {adata.n_vars:,} genes")

# %%
DGE_DIR_str, CORE_DIR_str = str(DGE_DIR), str(CORE_DIR)  # rpy2 converts str, not pathlib.Path

# %%
%%R -i DGE_DIR_str -i CORE_DIR_str -i MINC -i MINS
suppressMessages({library(glmGamPoi); library(Matrix); library(BiocParallel)})
run_level <- function(dd, label) {
  cnt <- as(readMM(file.path(dd, "pb", "counts.mtx")), "CsparseMatrix")
  rownames(cnt) <- readLines(file.path(dd, "pb", "genes.txt"))
  cd <- read.csv(file.path(dd, "pb", "coldata.csv"), stringsAsFactors = FALSE); colnames(cnt) <- cd$pb_id
  ctr <- read.csv(file.path(dd, "contrasts.csv"), stringsAsFactors = FALSE)
  run_contrast <- function(i) {
    r <- ctr[i, ]
    sel <- cd$celltype_col == r$celltype_col & cd$group %in% c(r$group_a, r$group_b) & cd$n_cells >= MINC
    m <- cd[sel, ]; n_a <- sum(m$group == r$group_a); n_b <- sum(m$group == r$group_b)
    info <- data.frame(contrast = r$contrast, level = label, n_samples_a = n_a, n_samples_b = n_b, cells_a = sum(m$n_cells[m$group == r$group_a]),
                       cells_b = sum(m$n_cells[m$group == r$group_b]), status = "ok", design_used = "~ sample_group", n_genes_tested = NA)
    if (n_a < MINS || n_b < MINS) { info$status <- "skipped: < min samples per group"; return(list(info = info, res = NULL)) }
    y <- as.matrix(cnt[, m$pb_id, drop = FALSE]); keep <- rowSums(y >= 5) >= MINS; y <- y[keep, , drop = FALSE]
    m$grp <- factor(ifelse(m$group == r$group_a, "A", "B"), levels = c("B", "A")); rownames(m) <- m$pb_id
    X <- model.matrix(~ grp, data = m)
    stopifnot(identical(rownames(X), colnames(y)))
    fit <- glm_gp(y, design = X, size_factors = "normed_sum", on_disk = FALSE)
    res <- test_de(fit, contrast = grpA)
    nf <- t(t(y) / fit$size_factors); res$baseMean <- rowMeans(nf)
    res$contrast <- r$contrast
    info$n_genes_tested <- nrow(y)
    list(info = info, res = res)
  }
  out <- bplapply(seq_len(nrow(ctr)), function(i) tryCatch(run_contrast(i), error = function(e) list(
    info = data.frame(contrast = ctr$contrast[i], level = label, n_samples_a = NA, n_samples_b = NA, cells_a = NA, cells_b = NA,
                      status = paste("error:", conditionMessage(e)), design_used = NA, n_genes_tested = NA), res = NULL)),
    BPPARAM = MulticoreParam(workers = max(1, min(8, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))))))
  info <- do.call(rbind, lapply(out, `[[`, "info")); res <- do.call(rbind, lapply(out, `[[`, "res"))
  write.csv(info, file.path(dd, "dge_contrast_info.csv"), row.names = FALSE)
  if (!is.null(res)) {
    names(res)[names(res) == "name"] <- "gene"; names(res)[names(res) == "lfc"] <- "logFC"; names(res)[names(res) == "adj_pval"] <- "padj"
    write.csv(res, file.path(dd, "dge_results_long.csv"), row.names = FALSE)
  }
  cat(label, ": glmGamPoi", as.character(packageVersion("glmGamPoi")), ":", sum(info$status == "ok"), "of", nrow(info), "contrasts tested\n")
  if (any(grepl("^error", info$status))) print(info[grepl("^error", info$status), c("contrast", "status")])
  if (sum(info$status == "ok") == 0) stop("no contrast could be tested - see dge_contrast_info.csv")
}
run_level(as.character(DGE_DIR_str), "patient")
run_level(as.character(CORE_DIR_str), "core")

# %%
def annotate(dge_dir):
    info = pd.read_csv(dge_dir / "dge_contrast_info.csv"); res = pd.read_csv(dge_dir / "dge_results_long.csv")
    # legacy significance rule: |logFC| > 2 SD of the contrast's logFC and padj < 0.05
    res["lfc_cut_2SD"] = res.groupby("contrast").logFC.transform(lambda x: 2 * x.std())
    res["DGE_Status"] = np.where((res.padj < 0.05) & (res.logFC > res.lfc_cut_2SD), "Up", np.where((res.padj < 0.05) & (res.logFC < -res.lfc_cut_2SD), "Down", "n.s."))
    res["padj05_Status"] = np.where(res.padj < 0.05, np.where(res.logFC > 0, "Up", "Down"), "n.s.")
    pmin = res.padj[res.padj > 0].min() if (res.padj > 0).any() else 1e-300
    res["lg10p"] = -np.log10(res.padj.clip(lower=pmin))
    res.to_csv(dge_dir / "dge_results_long_annotated.csv", index=False)
    return info, res
info, res = annotate(DGE_DIR); info_c, res_c = annotate(CORE_DIR)
def overview(info, res):
    a = res.groupby("contrast").padj05_Status.value_counts().unstack(fill_value=0).reindex(columns=["Up", "Down"], fill_value=0).add_prefix("padj05_").reset_index()
    b = res.groupby("contrast").DGE_Status.value_counts().unstack(fill_value=0).reindex(columns=["Up", "Down"], fill_value=0).add_prefix("padj05_2SD_").reset_index()
    o = info.merge(a, on="contrast", how="left").merge(b, on="contrast", how="left")
    o["n_DE_padj05"] = o.padj05_Up + o.padj05_Down
    o.insert(0, "celltype", o.contrast.str.replace("^DGE_", "", regex=True).str.replace(r"_IPF_vs_.*$", "", regex=True))
    return o
summ, summ_c = overview(info, res), overview(info_c, res_c)
summ.to_csv(DGE_DIR / "dge_contrast_overview.csv", index=False); summ_c.to_csv(CORE_DIR / "dge_contrast_overview.csv", index=False)
print(f"PATIENT LEVEL (primary): {int((info.status == 'ok').sum())} of {len(info)} contrasts tested; DE genes padj<0.05: {int(summ.n_DE_padj05.sum())} (median {summ.loc[info.status == 'ok', 'n_DE_padj05'].median():.0f} per tested contrast)")
print(f"CORE LEVEL (sensitivity): {int((info_c.status == 'ok').sum())} of {len(info_c)} contrasts tested; DE genes padj<0.05: {int(summ_c.n_DE_padj05.sum())}")
show(rn_tables_init())
table_show(summ, "dge_contrast_overview", f"Primary analysis, patient-level pseudobulk: patients and nuclei per group (pseudobulks with >= {MINC} nuclei; patients per group >= {MINS} required), status, number of genes tested and of genes with padj < 0.05 (padj05_*; up = higher in IPF) and with padj < 0.05 and |logFC| > 2 SD (padj05_2SD_*; {NOTE}).")
table_show(summ_c, "dge_contrast_overview_core", f"Sensitivity analysis, core-level pseudobulk (cores in the n_samples columns; cores of one patient are not independent, anti-conservative; {NOTE}).")

# %% [markdown]
# ## Nuclei used per contrast

# %%
items = []
xy = np.asarray(adata.obsm["X_umap"])
for r in contr.itertuples():
    o = adata.obs; ct_a, dx_a = r.group_a.split("|"); ct_b, dx_b = r.group_b.split("|")
    ma = ((o[r.celltype_col].astype(str) == ct_a) & (o.sample_group.astype(str) == dx_a)).values
    mb = ((o[r.celltype_col].astype(str) == ct_b) & (o.sample_group.astype(str) == dx_b)).values
    if ma.sum() + mb.sum() == 0: continue
    fig, ax = plt.subplots(figsize=(5.5, 5))
    ax.scatter(xy[:, 0], xy[:, 1], s=0.3, c="#BEBEBE", linewidths=0, rasterized=True)
    ax.scatter(xy[mb, 0], xy[mb, 1], s=2, c="#2166AC", linewidths=0, rasterized=True, label=f"{r.group_b} ({mb.sum():,})")
    ax.scatter(xy[ma, 0], xy[ma, 1], s=2, c="#B2182B", linewidths=0, rasterized=True, label=f"{r.group_a} ({ma.sum():,})")
    ax.set_xticks([]); ax.set_yticks([]); ax.grid(False); ax.legend(frameon=False, fontsize=7, markerscale=4, loc="lower left")
    ax.set_title(r.contrast.replace("DGE_", ""), loc="left", fontsize=9)
    base = f"dge_cells_{safe(r.contrast)}"; rn_save_fig(fig, base, dpi=100); plt.close(fig)
    items.append(dict(label=r.contrast.replace("DGE_", ""), base=base, text=f"Nuclei of {r.group_a} (red) and {r.group_b} (blue) used for {r.contrast} ({NOTE})."))
show(rn_dropdown_figures("dge_cell_selection", items, prompt="Contrast:"))
