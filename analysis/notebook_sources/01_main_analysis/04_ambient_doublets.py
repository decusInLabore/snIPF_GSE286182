# title: Ambient RNA and doublets
# %% [markdown]
# # Ambient RNA removal and doublet detection
#
# **Ambient RNA**: cell-free mRNA in the droplets adds counts of abundant transcripts (e.g. *SFTPC*, *SCGB1A1*,
# haemoglobin) to unrelated nuclei. **DecontX** (R package celda) estimates the contamination of every nucleus from its own data
# (nucleus clusters) and is run **per core (`sampleName`)**. **Caveat:** the GEO object holds the called nuclei only and no raw
# droplet matrices were available, so no empty-droplet **background** profile can be given to DecontX (`background = NULL`); DecontX
# then estimates the ambient profile from the called nuclei themselves, which is less accurate than a measured background
# (a strongly contaminating, dominant cell population can be under-corrected). The decontaminated counts are kept in layer
# `decontX_counts`; the raw counts stay in layer `counts`.
#
# **Doublets** are called per core with **scDblFinder** on the decontaminated counts, as recommended by the
# [single-cell best-practices guide](https://www.sc-best-practices.org/preprocessing_visualization/quality_control.html#doublet-detection),
# and removed. The R step receives per-core count matrices (one way) and returns CSV tables and matrices keyed by nucleus id.
#
# The chapter also checks the **sex** recorded for every core against *XIST* and chromosome Y gene expression.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Ambient RNA correction (SoupX, DecontX, CellBender) removes contaminating transcripts that otherwise appear as marker genes of the wrong cell type; a measured background (raw droplets) improves it.
# - Doublets are best called per sample with scDblFinder and removed before clustering.
#
# Further reading: [Quality control: ambient RNA and doublets](https://www.sc-best-practices.org/preprocessing_visualization/quality_control.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = False    # pre-processing: always all nuclei
design, samples = setup_chapter("04_ambient_doublets.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, fast_matrix_market as fmm, matplotlib.pyplot as plt, seaborn as sns
adata = ad.read_h5ad(V2WORK / "03_qc.h5ad"); print(adata)
N_STEPS = json.loads(adata.uns["preprocessing_counts"])
DX = V2WORK / "decontx"; (DX / "in").mkdir(parents=True, exist_ok=True); (DX / "out").mkdir(exist_ok=True)

# %%
# export per-core raw counts (genes x nuclei) for R; no background (raw droplets are not available for GSE286182)
rows = []
for s, idx in adata.obs.groupby("sampleName", observed=True).indices.items():
    d = DX / "in" / safe(s); d.mkdir(exist_ok=True)
    if not (d / "matrix.mtx").exists():
        fmm.mmwrite(str(d / "matrix.mtx"), sp.csc_matrix(adata.layers["counts"][idx]).T.tocoo())
        pd.Series(adata.obs_names[idx]).to_csv(d / "cells.txt", index=False, header=False)
        pd.Series(adata.var_names).to_csv(d / "genes.txt", index=False, header=False)
    rows.append(dict(sampleName=s, dir=str(d), out=str(DX / "out" / safe(s)), n=len(idx)))
pd.DataFrame(rows).sort_values("n", ascending=False).to_csv(DX / "samples.csv", index=False); print(len(rows), "cores exported")

# %%
DX_str = str(DX)  # rpy2 converts str, not pathlib.Path
DX_WORKERS = int(os.environ.get("DX_WORKERS", "24"))

# %%
%%R -i DX_str -i DX_WORKERS
suppressMessages({library(celda); library(scDblFinder); library(SingleCellExperiment); library(Matrix); library(BiocParallel)})
dx <- as.character(DX_str); s <- read.csv(file.path(dx, "samples.csv"), stringsAsFactors = FALSE)
ncores <- max(1, min(nrow(s), as.integer(DX_WORKERS), as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")) - 2))
lp <- .libPaths()
# socket workers with single-threaded BLAS/OpenMP (forked workers x multi-threaded BLAS over-subscribe the node)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
run_one <- function(i, s, lp) {
  .libPaths(lp)
  suppressMessages({library(celda); library(scDblFinder); library(SingleCellExperiment); library(Matrix); library(BiocParallel)})
  out <- s$out[i]; dir.create(out, showWarnings = FALSE)
  if (file.exists(file.path(out, "results.csv"))) return(out)
  set.seed(42)
  x <- as(readMM(file.path(s$dir[i], "matrix.mtx")), "CsparseMatrix")
  rownames(x) <- readLines(file.path(s$dir[i], "genes.txt")); colnames(x) <- readLines(file.path(s$dir[i], "cells.txt"))
  res <- decontX(x, background = NULL, seed = 42, verbose = FALSE)      # no raw droplets: ambient profile estimated from the nuclei
  dc <- res$decontXcounts
  sce <- SingleCellExperiment(list(counts = round(dc)))
  dbl <- if (ncol(sce) >= 100) {
    sce <- scDblFinder(sce, BPPARAM = SerialParam()); data.frame(scDblFinder_score = sce$scDblFinder.score, scDblFinder_class = as.character(sce$scDblFinder.class))
  } else data.frame(scDblFinder_score = NA_real_, scDblFinder_class = "singlet")
  writeMM(as(dc, "CsparseMatrix"), file.path(out, "decontX_counts.mtx"))
  write.csv(data.frame(cell_id = colnames(x), decontX_contamination = res$contamination,
                       decontX_cluster = as.integer(res$z), dbl, background_used = FALSE),
            file.path(out, "results.csv"), row.names = FALSE)
  out
}
t0 <- Sys.time()
res <- bplapply(seq_len(nrow(s)), function(i, s, lp, f) tryCatch(f(i, s, lp), error = function(e) paste("ERROR", s$sampleName[i], conditionMessage(e))),
                s = s, lp = lp, f = run_one, BPPARAM = SnowParam(workers = ncores, type = "SOCK"))
err <- unlist(res)[grepl("^ERROR", unlist(res))]
if (length(err)) stop(paste(err, collapse = "\n"))
cat("decontX + scDblFinder:", nrow(s), "cores,", ncores, "workers,", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min; celda",
    as.character(packageVersion("celda")), "scDblFinder", as.character(packageVersion("scDblFinder")), "\n")

# %%
# results back into the AnnData object (CSV keyed by nucleus id; decontaminated counts as a layer)
s = pd.read_csv(DX / "samples.csv")
res = pd.concat([pd.read_csv(Path(o) / "results.csv") for o in s.out])
res.to_csv(DX / "decontx_scdblfinder_results.csv", index=False)
import_r_results(adata, DX / "decontx_scdblfinder_results.csv", cell_col="cell_id", overwrite=True)
pos = pd.Series(np.arange(adata.n_obs), index=adata.obs_names)
rows_i, mats = [], []
for o in s.out:
    cells = pd.read_csv(Path(o) / "results.csv").cell_id
    m = sp.csr_matrix(fmm.mmread(str(Path(o) / "decontX_counts.mtx"))).T.tocsr().astype(np.float32)
    rows_i.append(pos[cells].values); mats.append(m)
perm = np.concatenate(rows_i); M = sp.vstack(mats).tocsr()
inv = np.empty_like(perm); inv[perm] = np.arange(len(perm))
adata.layers["decontX_counts"] = M[inv]
assert adata.layers["decontX_counts"].shape == adata.shape and adata.obs.decontX_contamination.notna().all()
print("decontX layer: fraction of counts kept", round(adata.layers["decontX_counts"].sum() / adata.layers["counts"].sum(), 4))

# %% [markdown]
# ## Ambient RNA contamination

# %%
order = samples.sampleName[samples.sampleName.isin(adata.obs.sampleName)].tolist()
pal = adata.obs.drop_duplicates("sampleName").set_index("sampleName").sampleColor.astype(str).to_dict()
fig, ax = plt.subplots(figsize=(max(10, 0.22 * len(order)), 4.5))
sns.boxplot(data=adata.obs, x="sampleName", y="decontX_contamination", order=order, hue="sampleName", palette=pal,
            fliersize=0, linewidth=0.5, ax=ax, legend=False)
ax.tick_params(axis="x", rotation=90, labelsize=6); ax.set_xlabel(""); ax.set_ylabel("estimated contamination fraction")
ax.set_title("DecontX contamination per core (no background profile)", loc="left")
show(rn_tables_init())
fig_show(fig, "decontx_contamination_per_sample", "Estimated ambient RNA contamination per nucleus (DecontX), per core. No empty-droplet background "
         "was available: the ambient profile is estimated from the called nuclei.")

# %%
markers = [g for g in ["SFTPC", "SFTPB", "SCGB1A1", "SCGB3A2", "HBB", "HBA2", "LYZ", "MGP"] if g in adata.var_names]
imm = (adata.obs.cellTypeCat.astype(str) == "Immune").values
rows = []
for g in markers:
    j = adata.var_names.get_loc(g)
    for lay in ("counts", "decontX_counts"):
        x = adata.layers[lay][:, j].toarray().ravel()
        rows.append(dict(gene=g, layer=lay, pct_immune_nuclei_detected=100 * (x[imm] >= 1).mean(), mean_counts_immune=x[imm].mean()))
mk = pd.DataFrame(rows)
fig, ax = plt.subplots(figsize=(8, 4))
sns.barplot(data=mk, x="gene", y="pct_immune_nuclei_detected", hue="layer", palette={"counts": "#BEBEBE", "decontX_counts": "#3264B9"}, ax=ax)
ax.set_ylabel("% of immune nuclei with >= 1 count"); ax.set_xlabel(""); ax.legend(frameon=False)
ax.set_title(f"Epithelial / erythroid transcripts in immune nuclei before and after DecontX\n{int(imm.sum()):,} author-annotated immune nuclei", loc="left")
fig_show(fig, "decontx_marker_check", "Detection of abundant non-immune transcripts in author-annotated immune nuclei (cellTypeCat = Immune) in the raw counts "
         "(grey) and after DecontX (blue). A drop indicates removed ambient RNA.")
table_show(mk, "decontx_marker_check_table", "Values of the marker check figure.")

# %% [markdown]
# ## Doublets

# %%
dsum = (adata.obs.groupby(["sampleName", "sample_group"], observed=True)
        .agg(nuclei=("scDblFinder_class", "size"), doublets=("scDblFinder_class", lambda x: int((x == "doublet").sum())),
             median_contamination=("decontX_contamination", "median")).reset_index())
dsum["pct_doublets"] = (100 * dsum.doublets / dsum.nuclei).round(2)
fig, ax = plt.subplots(figsize=(max(10, 0.22 * len(order)), 4))
dd = dsum.set_index("sampleName").reindex(order)
ax.bar(range(len(order)), dd.pct_doublets, color=[pal[s] for s in order])
ax.set_xticks(range(len(order))); ax.set_xticklabels(order, rotation=90, fontsize=6); ax.set_ylabel("% doublets (scDblFinder)")
ax.set_title("Called doublets per core", loc="left")
fig_show(fig, "doublets_per_sample", "Percentage of nuclei called as doublets by scDblFinder per core (removed before further analysis).")
print(pd.crosstab(adata.obs.scDblFinder_class, adata.obs.cellTypeCat))
n0 = adata.n_obs; adata = adata[adata.obs.scDblFinder_class != "doublet"].copy()
N_STEPS.append(dict(step="after doublet removal (scDblFinder per core)", nuclei=int(adata.n_obs), genes=int(adata.n_vars)))
print(f"removed {n0 - adata.n_obs:,} doublets ({100 * (n0 - adata.n_obs) / n0:.2f} %); {adata.n_obs:,} nuclei remain")

# %% [markdown]
# ## Sex check

# %%
ygenes = [g for g in ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"] if g in adata.var_names]
pb = pd.DataFrame({"total": np.asarray(adata.layers["counts"].sum(1)).ravel(), "sampleName": adata.obs.sampleName.values})
pb["XIST"] = adata[:, "XIST"].layers["counts"].toarray().ravel() if "XIST" in adata.var_names else 0
pb["Y"] = np.asarray(adata[:, ygenes].layers["counts"].sum(1)).ravel()
sx = pb.groupby("sampleName").sum()
sx["XIST_cpm"] = 1e6 * sx.XIST / sx.total; sx["chrY_cpm"] = 1e6 * sx.Y / sx.total
sx["sex_score"] = np.log2((sx.chrY_cpm + 1) / (sx.XIST_cpm + 1))
sx["meta_Sex_inferred"] = np.where(sx.sex_score > 0, "male", "female")
sx = sx.join(samples.set_index("sampleName")[["meta_Sex"]]).reset_index()
n_ok = int((sx.meta_Sex == sx.meta_Sex_inferred).sum())
fig, ax = plt.subplots(figsize=(6.5, 5))
ax.scatter(np.log10(sx.XIST_cpm + 1), np.log10(sx.chrY_cpm + 1), s=30, c=sx.meta_Sex_inferred.map({"female": "#C669FF", "male": "#3264B9"}), edgecolors="#333333", linewidths=0.3)
ax.set_xlabel("log10 (XIST CPM + 1)"); ax.set_ylabel("log10 (chrY genes CPM + 1)")
ax.set_title(f"Inferred sex per core (purple female, blue male)\nagreement with the recorded sex: {n_ok}/{len(sx)}", loc="left")
fig_show(fig, "inferred_sex", f"Sex inferred from pseudobulk XIST and chromosome Y gene expression ({', '.join(ygenes)}); the inferred sex agrees with the "
         f"sex recorded in the sample sheet for {n_ok} of {len(sx)} cores.")
table_show(sx.round(3), "inferred_sex_table", "Pseudobulk XIST / chrY expression, inferred sex and recorded sex per core.")

# %%
table_show(dsum, "doublets_contamination_table", "Per-core summary: nuclei after QC, called doublets and median DecontX contamination.")
adata.uns["preprocessing_counts"] = json.dumps(N_STEPS)
adata.write_h5ad(V2WORK / "04_clean.h5ad"); print(adata); print(pd.DataFrame(N_STEPS))
