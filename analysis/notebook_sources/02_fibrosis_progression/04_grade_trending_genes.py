# title: Grade-trending genes
# %% [markdown]
# # Genes trending with fibrosis (pseudobulk, glmGamPoi)
#
# Analogue of the UNAGI *dynamic markers*: per cell type, which genes rise or fall along the fibrosis gradient? Counts (raw UMI, `counts` layer) are **summed per core and cell type** (pseudobulk; at least 10 nuclei per pseudobulk) and tested with the negative-binomial GLM **glmGamPoi** (R, quasi-likelihood F test; skill `sc-pseudobulk-dge-glmgampoi`), reached by the one-way route AnnData -> matrix market files -> R -> results CSV -> python (no Seurat object is converted back).
#
# | analysis | unit | model | coefficient |
# |---|---|---|---|
# | `core_SD` (primary) | core x cell type | `~ fibrosis_z` | log2 fold change per 1 SD of fibrosis; `fibrosis_z` = z-score of **minus** surface density over the 54 cores, so a positive value = increases with fibrosis |
# | `core_grade` | core x cell type | `~ grade` (0 Control ... 3 Advanced, as a numeric ordinal) | log2 fold change per grade step |
# | `subject_SD` (sensitivity) | patient x cell type (cores summed) | `~ fibrosis_z` with the patient's mean surface density | as `core_SD`, one replicate per patient |
#
# **Nesting**: the 54 cores come from 19 patients; cores of one patient are not independent, and glmGamPoi has no random effect. The primary core-level analysis is therefore **anti-conservative** (pseudoreplication); the patient-level analysis, which has one replicate per patient, is the conservative sensitivity check and the overlap of both is reported. `sex` is added only if at least two patients of each sex are present in the cell type (only one female patient exists, all Control, so sex is never estimable here).
# A cell type needs at least 8 pseudobulks from >= 4 patients (core level) or >= 6 patients (patient level). Genes: counts >= 3 in at least 25% of the pseudobulks. Trending genes: FDR < 0.05 and |log2FC| > 2 SD of the cell type's log2FC distribution (house rule of the DGE chapters); FDR-only counts are given as well.
# **On the geosketch** pseudobulks are small (few nuclei per core and type); results are provisional.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Test conditions on pseudobulks, not on nuclei: the sample (here core, better patient) is the unit of replication.
# - Report the limitation of nested designs and run a patient-level sensitivity analysis.
#
# Further reading: [Differential gene expression](https://www.sc-best-practices.org/conditions/differential_gene_expression.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("04_grade_trending_genes.ipynb")
import matplotlib.pyplot as plt, seaborn as sns, scipy.sparse as sp, fast_matrix_market as fmm, warnings
from scipy import stats
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
warnings.filterwarnings("ignore")
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
FP = design["fibrosis_progression"]; LEVELS = list(FP["grade_levels"]); GCOL = dict(FP["grade_colors"])
TT = FP["trend_test"]; MINC, MINCORES = 10, int(TT["min_cores_per_celltype"])
assert "fibrosis_grade" in adata.obs, "run chapter 01_fibrosis_grades first"
OUT = V2WORK / "trend" / ("geosketch" if use_gs else "full"); (OUT / "pb").mkdir(parents=True, exist_ok=True)
cmap_div = LinearSegmentedColormap.from_list("crick_div", HEATMAP_DIVERGING)
cp = pd.read_csv(DESIGN_YAML.parent / "sample.name.and.group.colors.csv").set_index("sampleName")

# %% [markdown]
# ## Pseudobulks

# %%
obs = adata.obs[["sampleName", "clusterName", "meta_Subject", "meta_Sex", "meta_SurfaceDensity", "fibrosis_grade"]].copy()
for c_ in ("sampleName", "clusterName", "meta_Subject", "meta_Sex"): obs[c_] = obs[c_].astype(str)
obs["SD"] = obs.meta_SurfaceDensity.astype(float); obs["grade_i"] = obs.fibrosis_grade.cat.codes.astype(int)
core_tab = obs.drop_duplicates("sampleName").set_index("sampleName")[["meta_Subject", "meta_Sex", "SD", "grade_i"]]
mu, sdv = (-core_tab.SD).mean(), (-core_tab.SD).std()
zf = lambda sd: (-sd - mu) / sdv                      # z-score of minus surface density: positive = more fibrotic
counts = adata.layers["counts"].tocsr()

def pseudobulk(keys, labels):
    codes, uniq = pd.factorize(pd.Series(keys)); G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
    return (G @ counts).tocsr(), uniq, np.bincount(codes)
k_core = obs.clusterName + "||" + obs.sampleName
Pc, uc, nc = pseudobulk(k_core.values, None)
cd_core = pd.DataFrame({"pb_id": ["core::" + u for u in uc], "level": "core", "celltype": [u.split("||")[0] for u in uc], "unit": [u.split("||")[1] for u in uc], "n_cells": nc})
cd_core["subject"] = core_tab.meta_Subject.reindex(cd_core.unit).values; cd_core["sex"] = core_tab.meta_Sex.reindex(cd_core.unit).values
cd_core["SD"] = core_tab.SD.reindex(cd_core.unit).values; cd_core["grade_i"] = core_tab.grade_i.reindex(cd_core.unit).values; cd_core["xv"] = zf(cd_core.SD)
# patient level: cores of a patient summed per cell type; x = mean surface density of the patient's cores with >= MINC nuclei in that cell type
sel_core = cd_core.n_cells >= MINC
subj_key = (cd_core.celltype + "||" + cd_core.subject)[sel_core]
Ps_rows = {}
Pc_sel = Pc[np.where(sel_core)[0]]
codes, uniq = pd.factorize(subj_key.values); Gs = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
Ps = (Gs @ Pc_sel).tocsr()
cs = cd_core[sel_core].reset_index(drop=True); cs["key"] = subj_key.values
cd_sub = cs.groupby("key").agg(celltype=("celltype", "first"), unit=("subject", "first"), n_cells=("n_cells", "sum"), n_cores=("unit", "size"), SD=("SD", "mean"), sex=("sex", "first"))
cd_sub = cd_sub.loc[uniq].reset_index(drop=True); cd_sub["subject"] = cd_sub.unit; cd_sub["pb_id"] = ["subject::" + k for k in uniq]; cd_sub["level"] = "subject"
cd_sub["xv"] = zf(cd_sub.SD); cd_sub["grade_i"] = np.nan
coldata = pd.concat([cd_core, cd_sub], ignore_index=True)
Pall = sp.vstack([Pc, Ps]).tocsr()
fmm.mmwrite(str(OUT / "pb" / "counts.mtx"), Pall.T.tocoo()); coldata.to_csv(OUT / "pb" / "coldata.csv", index=False)
pd.Series(adata.var_names).to_csv(OUT / "pb" / "genes.txt", index=False, header=False)
elig = (cd_core[cd_core.n_cells >= MINC].groupby("celltype").agg(cores=("unit", "nunique"), patients=("subject", "nunique"), nuclei=("n_cells", "sum"), median_nuclei_per_core=("n_cells", "median")))
elig["eligible_core"] = (elig.cores >= MINCORES) & (elig.patients >= 4)
print(f"{len(cd_core)} core pseudobulks ({int(sel_core.sum())} with >= {MINC} nuclei), {len(cd_sub)} patient pseudobulks; cell types with >= {MINCORES} cores and >= 4 patients: {int(elig.eligible_core.sum())} of {len(elig)}")
show(rn_tables_init())
table_show(elig.reset_index().sort_values("cores", ascending=False), "pseudobulk_eligibility", f"Cell types with pseudobulks of at least {MINC} nuclei: cores, patients, nuclei and median nuclei per core ({NOTE}); eligible = at least {MINCORES} cores from >= 4 patients.")
OUT_str = str(OUT); MINCORES_i = int(MINCORES)

# %% [markdown]
# ## glmGamPoi (R)
#
# First a sanity check of the coefficient scale on simulated counts (known 2-fold change per unit of x must return log2 fold change = 1), then the trend tests for all analyses and cell types.

# %%
%%R -i OUT_str -i MINCORES_i
suppressMessages({library(glmGamPoi); library(Matrix); library(BiocParallel)})
set.seed(1); xs <- rep(c(-1, 0, 1), each = 8)
# 20 of 200 genes change 2-fold per unit x (true log2 fold change = 1); the others are constant (library-size normalisation needs unchanged genes)
mu_m <- matrix(40, 200, 24); mu_m[1:20, ] <- outer(rep(40, 20), 2^xs)
ysim <- matrix(rnbinom(200 * 24, mu = as.vector(mu_m), size = 20), nrow = 200)
fs <- glm_gp(ysim, design = model.matrix(~ xs), size_factors = "normed_sum"); rs <- test_de(fs, contrast = "xs")
cat("sanity check: median estimated lfc per unit x of the 20 changing genes =", round(median(rs$lfc[1:20]), 3), "(truth 1.0 if lfc is log2); median of the 180 constant genes =", round(median(rs$lfc[21:200]), 3), "; glmGamPoi", as.character(packageVersion("glmGamPoi")), "\n")
dd <- as.character(OUT_str)
cnt <- as(readMM(file.path(dd, "pb", "counts.mtx")), "CsparseMatrix"); rownames(cnt) <- readLines(file.path(dd, "pb", "genes.txt"))
cd <- read.csv(file.path(dd, "pb", "coldata.csv"), stringsAsFactors = FALSE); colnames(cnt) <- cd$pb_id
MINC <- 10
jobs <- expand.grid(analysis = c("core_SD", "core_grade", "subject_SD"), celltype = sort(unique(cd$celltype)), stringsAsFactors = FALSE)
run_job <- function(i) {
  a <- jobs$analysis[i]; ct <- jobs$celltype[i]
  lvl <- ifelse(a == "subject_SD", "subject", "core")
  m <- cd[cd$level == lvl & cd$celltype == ct & (lvl == "subject" | cd$n_cells >= MINC), ]
  if (nrow(m) == 0) return(list(info = data.frame(analysis = a, celltype = ct, n_samples = 0, n_patients = 0, genes_tested = 0, design_used = NA_character_, status = "skipped: no pseudobulks"), res = NULL))
  xcol <- ifelse(a == "core_grade", "grade_i", "xv"); m$x <- m[[xcol]]; rownames(m) <- m$pb_id
  n_u <- nrow(m); n_subj <- length(unique(m$subject))
  info <- data.frame(analysis = a, celltype = ct, n_samples = n_u, n_patients = n_subj, genes_tested = 0, design_used = NA_character_, status = "ok")
  need <- ifelse(lvl == "core", MINCORES_i, 6); need_p <- ifelse(lvl == "core", 4, 6)
  if (n_u < need || n_subj < need_p || sd(m$x) == 0) { info$status <- paste0("skipped: < ", need, " samples / ", need_p, " patients"); return(list(info = info, res = NULL)) }
  y <- as.matrix(cnt[, m$pb_id, drop = FALSE]); keep <- rowSums(y >= 3) >= max(MINCORES_i, ceiling(0.25 * n_u)); y <- y[keep, , drop = FALSE]
  use_sex <- lvl == "core" && all(table(unique(m[, c("subject", "sex")])$sex) >= 2) && length(unique(m$sex)) > 1
  X <- if (use_sex) model.matrix(~ x + factor(sex), data = m) else model.matrix(~ x, data = m)
  if (qr(X)$rank < ncol(X)) { X <- model.matrix(~ x, data = m); use_sex <- FALSE }
  colnames(X)[2] <- "xv"; info$design_used <- if (use_sex) "~ x + sex" else "~ x"; info$genes_tested <- nrow(y)
  fit <- glm_gp(y, design = X, size_factors = "normed_sum", on_disk = FALSE)
  res <- test_de(fit, contrast = "xv")
  nf <- t(t(y) / fit$size_factors); res$baseMean <- rowMeans(nf); res$analysis <- a; res$celltype <- ct
  list(info = info, res = res)
}
out <- bplapply(seq_len(nrow(jobs)), function(i) tryCatch(run_job(i), error = function(e) list(
  info = data.frame(analysis = jobs$analysis[i], celltype = jobs$celltype[i], n_samples = NA, n_patients = NA, genes_tested = NA, design_used = NA, status = paste("error:", conditionMessage(e))), res = NULL)),
  BPPARAM = MulticoreParam(workers = max(1, min(8, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))))))
info <- do.call(rbind, lapply(out, `[[`, "info")); res <- do.call(rbind, lapply(out, `[[`, "res"))
write.csv(info, file.path(dd, "trend_info.csv"), row.names = FALSE)
if (!is.null(res)) write.csv(res, file.path(dd, "trend_results_long.csv"), row.names = FALSE)
cat("glmGamPoi", as.character(packageVersion("glmGamPoi")), ":", sum(info$status == "ok"), "of", nrow(info), "analysis x cell-type combinations tested\n")
if (any(grepl("^error", info$status))) print(info[grepl("^error", info$status), c("analysis", "celltype", "status")])
if (sum(info$status == "ok") == 0) stop("nothing could be tested - see trend_info.csv")

# %% [markdown]
# ## Results

# %%
info = pd.read_csv(OUT / "trend_info.csv"); res = pd.read_csv(OUT / "trend_results_long.csv")
res = res.rename(columns={"name": "gene", "lfc": "log2FoldChange", "adj_pval": "padj", "pval": "pvalue"})
res["lfc_cut_2SD"] = res.groupby(["analysis", "celltype"]).log2FoldChange.transform(lambda x: 2 * x.std())
sig = (res.padj < 0.05) & (res.log2FoldChange.abs() > res.lfc_cut_2SD)
res["trend"] = np.where(sig & (res.log2FoldChange > 0), "Increasing", np.where(sig & (res.log2FoldChange < 0), "Decreasing", "n.s."))
res["trend_FDR_only"] = np.where((res.padj < 0.05) & (res.log2FoldChange > 0), "Increasing", np.where((res.padj < 0.05) & (res.log2FoldChange < 0), "Decreasing", "n.s."))
res.to_csv(OUT / "trend_results_annotated.csv", index=False)
print(info.status.value_counts().to_string())
def cnt(a, col):
    d = res[res.analysis == a].groupby("celltype")[col].value_counts().unstack(fill_value=0)
    for k in ("Increasing", "Decreasing"):
        if k not in d: d[k] = 0
    return d[["Increasing", "Decreasing"]]
summ = info[info.analysis == "core_SD"].set_index("celltype")[["status", "n_samples", "n_patients", "genes_tested", "design_used"]]
summ = summ.join(cnt("core_SD", "trend").add_prefix("core_SD: n ")).join(cnt("core_SD", "trend_FDR_only").add_prefix("core_SD FDR-only: n "))
summ = summ.join(cnt("core_grade", "trend").add_prefix("core_grade: n ")).join(cnt("subject_SD", "trend").add_prefix("subject_SD: n "))
summ = summ.join(cnt("subject_SD", "trend_FDR_only").add_prefix("subject_SD FDR-only: n "))
ov = []
for ct_, g in res.groupby("celltype"):
    a_ = g[g.analysis == "core_SD"].set_index("gene"); b_ = g[g.analysis == "subject_SD"].set_index("gene")
    sa, sb = set(a_.index[a_.padj < 0.05]), set(b_.index[b_.padj < 0.05]) if len(b_) else set()
    both = sa & sb; conc = float(np.mean(np.sign(a_.log2FoldChange[list(both)]) == np.sign(b_.log2FoldChange[list(both)]))) if both else np.nan
    ov.append(dict(celltype=ct_, core_FDR_sig=len(sa), subject_FDR_sig=len(sb), overlap=len(both), sign_concordance=conc))
summ = summ.join(pd.DataFrame(ov).set_index("celltype")).reset_index().fillna({c: 0 for c in summ.columns if " n " in c or c.endswith("sig") or c == "overlap"})
summ = summ.sort_values("core_SD: n Increasing", ascending=False)
summ.to_csv(OUT / "trend_summary_per_celltype.csv", index=False)
table_show(summ, "trend_gene_counts_per_celltype", f"Trending genes per cell type ({NOTE}): pseudobulk samples and patients, genes tested, number of genes increasing / decreasing with fibrosis (FDR < 0.05 and |log2FC| > 2 SD; 'FDR-only' without the fold-change rule) for the primary core-level surface-density model, the ordinal grade model and the patient-level sensitivity model, and the overlap of FDR-significant genes between core-level and patient-level analysis (with sign concordance). The core-level analysis is anti-conservative because cores are nested in patients.")
tot = summ[["core_SD: n Increasing", "core_SD: n Decreasing", "subject_SD: n Increasing", "subject_SD: n Decreasing"]].sum()
print(tot.to_string()); print("cell types with >= 1 trending gene (core_SD):", int(((summ["core_SD: n Increasing"] + summ["core_SD: n Decreasing"]) > 0).sum()))
table_show(info, "trend_analysis_status", f"Status of every analysis x cell-type combination ({NOTE}).")

# %%
d = summ[summ.status == "ok"].set_index("celltype")
fig, axs = plt.subplots(1, 2, figsize=(11, 0.3 * len(d) + 1.5), sharey=True)
for a_, (pre, ttl) in zip(axs, (("core_SD", "core level (primary, anti-conservative)"), ("subject_SD", "patient level (sensitivity)"))):
    inc = d.get(f"{pre}: n Increasing", pd.Series(0, index=d.index)); dec = d.get(f"{pre}: n Decreasing", pd.Series(0, index=d.index))
    y = np.arange(len(d)); a_.barh(y, inc, color="#B2182B", label="increasing with fibrosis"); a_.barh(y, -dec, color="#2166AC", label="decreasing with fibrosis")
    a_.axvline(0, color="black", lw=0.8); a_.set_title(ttl, loc="left", fontsize=9); a_.set_xlabel("number of trending genes")
axs[0].set_yticks(np.arange(len(d))); axs[0].set_yticklabels(d.index, fontsize=7); axs[0].invert_yaxis(); axs[0].legend(frameon=False, fontsize=7, loc="lower right")
fig_show(fig, "trend_gene_counts_bar", f"Number of genes increasing (red) and decreasing (blue) with fibrosis per cell type (FDR < 0.05 and |log2FC| > 2 SD; {NOTE}) in the core-level and the patient-level analysis.")

# %% [markdown]
# ## Top increasing and decreasing genes per cell type (analogue of UNAGI dynamic markers)

# %%
prim = res[res.analysis == "core_SD"].copy()
def top_genes(g, n=20):
    up = g[g.log2FoldChange > 0].sort_values(["padj", "log2FoldChange"], ascending=[True, False]).head(n).assign(direction="increasing with fibrosis")
    dn = g[g.log2FoldChange < 0].sort_values(["padj", "log2FoldChange"], ascending=[True, True]).head(n).assign(direction="decreasing with fibrosis")
    return pd.concat([up, dn])
TG = pd.concat([top_genes(g).assign(celltype=c) for c, g in prim.groupby("celltype")])
subj_lookup = res[res.analysis == "subject_SD"].set_index(["celltype", "gene"])[["log2FoldChange", "padj"]].add_prefix("patient_level_")
grd_lookup = res[res.analysis == "core_grade"].set_index(["celltype", "gene"])[["log2FoldChange", "padj"]].add_prefix("grade_model_")
TG = TG.join(subj_lookup, on=["celltype", "gene"]).join(grd_lookup, on=["celltype", "gene"])
TG = TG[["celltype", "direction", "gene", "log2FoldChange", "padj", "baseMean", "trend", "patient_level_log2FoldChange", "patient_level_padj", "grade_model_log2FoldChange", "grade_model_padj"]]
TG.to_csv(OUT / "trend_top_genes.csv", index=False)
table_show(TG.reset_index(drop=True), "trend_top_genes", f"Top 20 increasing and top 20 decreasing genes per cell type from the core-level surface-density model, ranked by FDR then fold change ({NOTE}); log2 fold change per 1 SD of fibrosis; with the patient-level and the ordinal-grade estimates. 'trend' = passes FDR < 0.05 and |log2FC| > 2 SD. Rows are shown for the 200 first rows; the Excel file holds all.")

# %% [markdown]
# ## Heatmaps ordered Control -> Advanced
#
# Pseudobulk expression (log2 CPM + 1 of the summed counts per core; z-score per gene) of the top 15 increasing and top 15 decreasing genes of each cell type, cores ordered by fibrosis grade and, within a grade, by decreasing surface density (healthiest left). Bars: fibrosis grade and core colour.

# %%
core_idx = {pid: i for i, pid in enumerate(cd_core.pb_id)}
items = []
for c, g in prim.groupby("celltype"):
    t_ = top_genes(g, 15); genes = list(t_[t_.direction.str.startswith("incr")].gene) + list(t_[t_.direction.str.startswith("decr")].gene)
    if len(genes) < 4: continue
    m = cd_core[(cd_core.celltype == c) & (cd_core.n_cells >= MINC)].copy()
    m = m.sort_values(["grade_i", "SD"], ascending=[True, False]); ii = [core_idx[p] for p in m.pb_id]
    M = Pc[ii].toarray().astype(float); lib = M.sum(1, keepdims=True); gi = adata.var_names.get_indexer(genes)
    L = np.log2(M[:, gi] / lib * 1e6 + 1).T; Z = (L - L.mean(1, keepdims=True)) / (L.std(1, keepdims=True) + 1e-9)
    nsig = int((g.trend != "n.s.").sum()); nu = int((t_.direction.str.startswith("incr")).sum())
    fig = plt.figure(figsize=(max(6.5, 0.28 * len(m) + 2.5), 0.2 * len(genes) + 2.4))
    gs = fig.add_gridspec(3, 2, height_ratios=[0.5, 0.5, 14], width_ratios=[40, 1], hspace=0.05, wspace=0.03)
    gcol = [GCOL[LEVELS[int(k)]] for k in m.grade_i]; scol = list(cp.sampleColor.reindex(m.unit).values)
    for k_, (cc_, nm) in enumerate(((gcol, "grade"), (scol, "core"))):
        a_ = fig.add_subplot(gs[k_, 0]); a_.imshow([[tuple(int(x.lstrip('#')[j:j + 2], 16) / 255 for j in (0, 2, 4)) for x in cc_]], aspect="auto", interpolation="nearest"); a_.set_xticks([]); a_.set_yticks([0]); a_.set_yticklabels([nm], fontsize=7)
    a_ = fig.add_subplot(gs[2, 0]); im = a_.imshow(np.clip(Z, -2.5, 2.5), aspect="auto", cmap=cmap_div, vmin=-2.5, vmax=2.5, interpolation="nearest")
    a_.set_yticks(range(len(genes))); a_.set_yticklabels(genes, fontsize=7); a_.set_xticks(range(len(m))); a_.set_xticklabels([f"{u}" for u in m.unit], rotation=90, fontsize=5)
    a_.axhline(nu - 0.5, color="black", lw=0.8)
    cax = fig.add_subplot(gs[2, 1]); plt.colorbar(im, cax=cax); cax.set_ylabel("row z", fontsize=7); cax.tick_params(labelsize=6)
    fig.legend(handles=[Patch(color=GCOL[x], label=x) for x in LEVELS], loc="upper right", ncol=4, frameon=False, fontsize=7)
    fig.suptitle(f"{c}: top increasing (upper block) and decreasing genes ({nsig} trending genes)", x=0.02, ha="left", fontsize=9, y=0.995)
    base = f"trend_heatmap_{safe(c)}"; rn_save_fig(fig, base, dpi=100); plt.close(fig)
    items.append(dict(label=f"{c} ({len(m)} cores; {nsig} trending)", base=base, text=f"{c}: pseudobulk expression (log2 CPM + 1, row z) of the top increasing and decreasing genes, cores ordered Control -> Advanced ({NOTE}); bars show fibrosis grade and core colour."))
show(rn_dropdown_figures("trend_heatmaps", items, prompt="Cell type:"))

# %% [markdown]
# ## Volcano and MA plots
#
# One volcano and one MA plot per tested cell type (house style: both, directions named, thresholds in the subtitle): core-level model, log2 fold change per 1 SD of fibrosis; red = increasing with fibrosis, blue = decreasing, grey = not significant.

# %%
iv, im_ = [], []
for c, g in prim.groupby("celltype"):
    g = g.dropna(subset=["log2FoldChange"]).copy()
    if len(g) < 50: continue
    cut = float(g.lfc_cut_2SD.iloc[0]); n_s = int((g.trend != "n.s.").sum())
    sub = f"core level, n = {int(info[(info.analysis == 'core_SD') & (info.celltype == c)].n_samples.iloc[0])} cores; padj < 0.05 and |log2FC| > {cut:.2f} (2 SD); {NOTE}"
    try:
        v, ma = volcano_ma(g, gene="gene", lfc="log2FoldChange", padj="padj", basemean="baseMean", lfc_cut=cut, up_label="Increasing with fibrosis", down_label="Decreasing with fibrosis",
                           n_labels=10, title=c, subtitle=sub, xlab="log2 fold change per 1 SD of fibrosis")
        gg_save(v, f"trend_volcano_{safe(c)}", width=6.5, height=5); gg_save(ma, f"trend_ma_{safe(c)}", width=6.5, height=5)
    except Exception as e:
        print("plot skipped", c, type(e).__name__, str(e)[:100]); continue
    iv.append(dict(label=f"{c} ({n_s} trending)", base=f"trend_volcano_{safe(c)}", text=f"{c}: volcano plot of the core-level trend test against surface density; {sub}. Positive log2 fold change = increases with fibrosis."))
    im_.append(dict(label=f"{c} ({n_s} trending)", base=f"trend_ma_{safe(c)}", text=f"{c}: MA plot of the core-level trend test; {sub}."))
show(rn_dropdown_figures("trend_volcanos", iv, prompt="Volcano plot, cell type:")); show(rn_dropdown_figures("trend_mas", im_, prompt="MA plot, cell type:"))

# %% [markdown]
# ## Known fibrosis markers
#
# COL1A1, LTBP1, LTBP2, FGF2, IGF1, SMAD3, CTHRC1, KRT17 and SPP1 across the tested cell types (core-level model; log2 fold change per 1 SD of fibrosis; * = FDR < 0.05).

# %%
MARK = ["COL1A1", "LTBP1", "LTBP2", "FGF2", "IGF1", "SMAD3", "CTHRC1", "KRT17", "SPP1"]
mk = res[(res.gene.isin(MARK))]
mk_core = mk[mk.analysis == "core_SD"]
tab = mk_core[["celltype", "gene", "log2FoldChange", "pvalue", "padj", "baseMean", "trend"]].merge(
    mk[mk.analysis == "subject_SD"][["celltype", "gene", "log2FoldChange", "padj"]].rename(columns={"log2FoldChange": "patient_level_log2FC", "padj": "patient_level_padj"}), on=["celltype", "gene"], how="left")
tab = tab.sort_values(["gene", "padj"]); tab.to_csv(OUT / "trend_known_markers.csv", index=False)
table_show(tab, "trend_known_markers", f"Known fibrosis markers in the core-level trend test per cell type ({NOTE}); log2 fold change per 1 SD of fibrosis, FDR, trend call, and the patient-level estimate.")
L = mk_core.pivot(index="celltype", columns="gene", values="log2FoldChange").reindex(columns=[m for m in MARK if m in set(mk_core.gene)])
Pq = mk_core.pivot(index="celltype", columns="gene", values="padj").reindex(index=L.index, columns=L.columns)
if L.shape[0] > 1 and L.shape[1] > 0:
    ann = L.round(2).astype(str).where(L.notna(), "") + np.where(Pq < 0.05, "*", "")
    fig, ax = plt.subplots(figsize=(0.8 * L.shape[1] + 2.5, 0.27 * L.shape[0] + 1.6))
    sns.heatmap(L, cmap=cmap_div, center=0, vmin=-1.5, vmax=1.5, annot=ann.values, fmt="", annot_kws=dict(fontsize=6), linewidths=0.4, linecolor="white", cbar_kws=dict(label="log2FC per 1 SD fibrosis", shrink=0.5), ax=ax)
    ax.set_xlabel(""); ax.set_ylabel(""); ax.tick_params(labelsize=7); ax.set_title("Known fibrosis markers along the fibrosis gradient", loc="left", fontsize=10)
    fig_show(fig, "trend_known_markers_heatmap", f"log2 fold change per 1 SD of fibrosis for known fibrosis markers in every tested cell type (core-level model, {NOTE}); blank = gene not tested (too low counts); * = FDR < 0.05.")
sm_ = mk_core.assign(sig=mk_core.padj < 0.05).groupby("gene").agg(cell_types_tested=("celltype", "nunique"), significant=("sig", "sum"), increasing=("trend", lambda s: int((s == "Increasing").sum())), decreasing=("trend", lambda s: int((s == "Decreasing").sum())))
table_show(sm_.reset_index(), "trend_known_markers_summary", f"Number of cell types in which each known marker is tested, significant (FDR < 0.05) and passing the increasing / decreasing call ({NOTE}).")
print(sm_.to_string())

# %% [markdown]
# ## Outputs
#
# Result tables for downstream use are kept in the working directory (`workdir/analysis/trend/geosketch/`: `trend_results_annotated.csv`, `trend_summary_per_celltype.csv`, `trend_top_genes.csv`, `trend_known_markers.csv`). This chapter adds no obs columns to the object, so the geosketch object is not rewritten.

# %%
print(sorted(p.name for p in OUT.glob("*.csv")))
