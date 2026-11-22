# title: Data loading and quality control
# %% [markdown]
# # Data loading and quality control
#
# The counts are **re-extracted from the GEO Seurat object** `GSE286182_SeuratObject.AllNucleiInVivo.rds`
# (514,988 nuclei, 54 lung cores, 10x 3' v3.1 snRNA-seq). R (inside the container) reads the object and writes the raw
# counts (assay `RNA`, layer `counts`, a sparse genes x nuclei matrix), `meta.data`, the author reductions (PCA, UMAP) and a
# dump of all slots (`@misc`, `@tools`, `@commands`, colour-like values) to `workdir/`. The **AnnData object is assembled
# in python** (Seurat objects are never converted to AnnData with SeuratDisk or similar): `layers['counts']` holds the
# integer counts, the author annotation is kept (`renamedFinal`, `cellTypeCat`) and the author UMAP is stored as
# `obsm['X_umap_author']`.
#
# The assembled object is **verified cell by cell against the earlier conversion** `data/GSE286182.h5ad`: same barcodes
# and genes in the same order, identical counts (full sparse difference, per-nucleus and per-gene sums) and identical metadata.
#
# **Quality control** uses nuclei-appropriate thresholds (design file): 200 - 10,000 genes per nucleus and at most 5 % of the counts
# from mitochondrial genes (nuclei carry little mitochondrial RNA). The authors
# already filtered the nuclei, so little removal is expected. Nuclei are **flagged first**; the numbers per core and
# criterion are reported before the flagged nuclei are removed. A per-core adaptive mitochondrial threshold (median + 3 MAD) is computed and
# **reported only**: the mitochondrial fraction of nuclei is strongly right-skewed, so a MAD rule on already filtered data would
# remove a large share of ordinary nuclei (a 16 % loss in the smoke test), which contradicts the aim of keeping all nuclei. Further outliers by 5 median absolute deviations (MAD), as recommended by
# the [single-cell best-practices QC chapter](https://www.sc-best-practices.org/preprocessing_visualization/quality_control.html),
# are reported next to them but not removed. The chapter always runs on all nuclei: the geosketch is made after normalisation.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Filter permissively and per sample: thresholds based on median absolute deviations (MAD) adapt to each sample's depth and tissue.
# - Verify a re-assembled object against an independent copy of the data before analysing it.
# - Re-assess QC after clustering - low-quality nuclei often form their own clusters.
#
# Further reading: [Quality control](https://www.sc-best-practices.org/preprocessing_visualization/quality_control.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = False    # pre-processing: always all nuclei (the geosketch is created in chapter 05)
design, samples = setup_chapter("03_load_qc.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, time, matplotlib.pyplot as plt
QC = design["analysis"]["qc"]; CACHE = V2WORK / "geo_extract"; CACHE.mkdir(exist_ok=True)
RDS = ROOT / design["inputs"]["geo_rds"]; VERIFY = ROOT / design["inputs"]["verify_against"]
print(RDS, round(RDS.stat().st_size / 1e9, 1), "GB"); print(samples.groupby("sample_group").size())

# %% [markdown]
# ## Extraction of the counts from the GEO Seurat object (R)
#
# The matrix is written as its three compressed-sparse-column vectors (`i`, `p`, `x`, 32-bit integers) plus the gene and
# barcode names; this is lossless and much faster than MatrixMarket text for 468 million non-zero entries.
# The slot dump (`geo_rds_slots.txt`) lists `@misc`, `@tools`, `@commands`, the reductions and every colour-like
# (hex code) value found in the object, to look for the manuscript cell-type colours.

# %%
CACHE_str = str(CACHE); RDS_str = str(RDS); SLOTS_str = str(WORK / "geo_rds_slots.txt")  # rpy2 converts str, not pathlib.Path

# %%
%%R -i CACHE_str -i RDS_str -i SLOTS_str
suppressMessages({library(Seurat); library(Matrix)})
t0 <- Sys.time()
o <- readRDS(RDS_str)
cat("readRDS:", format(round(difftime(Sys.time(), t0, units = "mins"), 1)), "| Seurat", as.character(packageVersion("Seurat")),
    "| SeuratObject", as.character(packageVersion("SeuratObject")), "| object version", as.character(o@version), "\n")
cnt <- LayerData(o, assay = "RNA", layer = "counts")
stopifnot(inherits(cnt, "dgCMatrix"), all(cnt@x == round(cnt@x)), max(cnt@x) < .Machine$integer.max, length(cnt@x) < .Machine$integer.max)
bin <- function(v, f) { con <- file(file.path(CACHE_str, f), "wb"); writeBin(as.integer(v), con); close(con) }
bin(cnt@i, "counts_i.int32"); bin(cnt@p, "counts_p.int32"); bin(cnt@x, "counts_x.int32")
writeLines(rownames(cnt), file.path(CACHE_str, "genes.txt")); writeLines(colnames(cnt), file.path(CACHE_str, "barcodes.txt"))
writeLines(paste(dim(cnt), collapse = ","), file.path(CACHE_str, "dim.txt"))
md <- o@meta.data
md_out <- md   # numeric columns written with 17 significant digits so that the doubles round-trip exactly
for (cn in names(md_out)) if (is.double(md_out[[cn]])) md_out[[cn]] <- sprintf("%.17g", md_out[[cn]])
write.csv(md_out, file.path(CACHE_str, "meta_data.csv"), row.names = TRUE)
for (r in Reductions(o)) write.csv(Embeddings(o, r), file.path(CACHE_str, paste0("reduction_", r, ".csv")), row.names = TRUE)
cat("counts:", nrow(cnt), "genes x", ncol(cnt), "nuclei,", length(cnt@x), "non-zero entries; assays:", paste(Assays(o), collapse = ", "),
    "; reductions:", paste(Reductions(o), collapse = ", "), "\n")

# ---- dump of slots and colour-like values --------------------------------------------------------------------
hexre <- "^#[0-9A-Fa-f]{6}([0-9A-Fa-f]{2})?$"
hits <- list()
walk <- function(x, path, depth = 0) {
  if (depth > 6) return(invisible())
  if (is.character(x) || is.factor(x)) {
    v <- unique(as.character(x)); v <- v[!is.na(v)]; if (length(v) > 20000) v <- v[1:20000]
    h <- v[grepl(hexre, v)]; if (length(h)) hits[[path]] <<- h
  } else if (is.list(x) && !is.data.frame(x)) {
    nm <- names(x); for (k in seq_along(x)) walk(x[[k]], paste0(path, "$", if (is.null(nm) || !nzchar(nm[k])) k else nm[k]), depth + 1)
  } else if (is.data.frame(x)) {
    for (cn in names(x)) walk(x[[cn]], paste0(path, "$", cn), depth + 1)
  } else if (isS4(x)) {
    for (sn in slotNames(x)) walk(slot(x, sn), paste0(path, "@", sn), depth + 1)
  }
  invisible()
}
walk(o@meta.data, "meta.data"); walk(o@misc, "misc"); walk(o@tools, "tools"); walk(o@commands, "commands")
walk(o@reductions, "reductions"); walk(o@assays, "assays"); walk(o@graphs, "graphs"); walk(o@neighbors, "neighbors"); walk(o@images, "images")
walk(as.character(levels(Idents(o))), "Idents_levels")
sink(SLOTS_str)
cat("GEO Seurat object GSE286182_SeuratObject.AllNucleiInVivo.rds - slot dump\n"); cat("class:", class(o), "| object version:", as.character(o@version), "| project.name:", o@project.name, "\n")
cat("dim:", paste(dim(o), collapse = " x "), "| assays:", paste(Assays(o), collapse = ", "), "| active assay:", DefaultAssay(o), "\n")
cat("reductions:", paste(Reductions(o), collapse = ", "), "| graphs:", paste(names(o@graphs), collapse = ", "), "| neighbors:", paste(names(o@neighbors), collapse = ", "),
    "| images:", paste(names(o@images), collapse = ", "), "\n")
cat("\n== @misc: names =", if (length(o@misc)) paste(names(o@misc), collapse = ", ") else "(empty)", "\n")
if (length(o@misc)) str(o@misc, max.level = 2, list.len = 50)
cat("\n== @tools: names =", if (length(o@tools)) paste(names(o@tools), collapse = ", ") else "(empty)", "\n")
for (n in names(o@tools)) { cat("  ", n, ": class", class(o@tools[[n]]), "\n"); if (is.list(o@tools[[n]])) cat("     names:", paste(names(o@tools[[n]]), collapse = ", "), "\n") }
cat("\n== @commands: names =", if (length(o@commands)) paste(names(o@commands), collapse = ", ") else "(empty)", "\n")
for (n in names(o@commands)) { cm <- o@commands[[n]]; cat("  ", n, "| assay:", cm@assay.used, "| time:", format(cm@time.stamp), "\n     call:", substr(paste(cm@call.string, collapse = " "), 1, 300), "\n") }
cat("\n== assays\n")
for (a in Assays(o)) { A <- o[[a]]; cat("  ", a, ": class", class(A), "| features", nrow(A), "| layers/slots:", paste(tryCatch(Layers(A), error = function(e) "?"), collapse = ", "),
                                 "| var.features", length(VariableFeatures(o, assay = a)), "| misc names:", paste(names(A@misc), collapse = ", "), "\n") }
cat("\n== reductions\n")
for (r in Reductions(o)) { R <- o[[r]]; cat("  ", r, ": key", Key(R), "| assay", DefaultAssay(R), "| dims", paste(dim(Embeddings(R)), collapse = " x "), "| misc names:", paste(names(R@misc), collapse = ", "), "\n") }
cat("\n== meta.data columns\n")
for (cn in names(md)) { x <- md[[cn]]; cat(sprintf("  %-22s %-10s n_unique=%d%s\n", cn, class(x)[1], length(unique(x)),
                                                if (length(unique(x)) <= 8) paste0("  [", paste(unique(x), collapse = " | "), "]") else "")) }
cat("\n== Idents levels (", length(levels(Idents(o))), "):", paste(levels(Idents(o)), collapse = ", "), "\n")
cat("\n== colour-like names (columns / list entries matching 'col' or 'palette')\n")
cat("  meta.data:", paste(grep("col|palette", names(md), ignore.case = TRUE, value = TRUE), collapse = ", "), "\n")
cat("\n== colour-like VALUES (hex codes #RRGGBB[AA]) found anywhere in the object (", length(hits), " location(s))\n")
if (length(hits)) for (p in names(hits)) cat("  ", p, ":", paste(head(hits[[p]], 100), collapse = " "), "\n") else cat("  none found\n")
sink()
cat("slot dump written:", SLOTS_str, "; hex-code locations:", length(hits), "\n")
rm(o, cnt); invisible(gc())

# %% [markdown]
# ## Assembly of the AnnData object (python)

# %%
t0 = time.time()
ng, nc = [int(v) for v in (CACHE / "dim.txt").read_text().strip().split(",")]
genes = pd.read_csv(CACHE / "genes.txt", header=None, dtype=str, keep_default_na=False)[0].values
bcs = pd.read_csv(CACHE / "barcodes.txt", header=None, dtype=str, keep_default_na=False)[0].values
ip = np.fromfile(CACHE / "counts_p.int32", dtype=np.int32); ii = np.fromfile(CACHE / "counts_i.int32", dtype=np.int32)
xx = np.fromfile(CACHE / "counts_x.int32", dtype=np.int32)
assert len(genes) == ng and len(bcs) == nc and len(ip) == nc + 1 and ip[-1] == len(xx) == len(ii)
assert len(set(genes)) == ng and len(set(bcs)) == nc, "duplicated gene or barcode names"
X = sp.csc_matrix((xx, ii, ip), shape=(ng, nc)).T.tocsr()       # nuclei x genes, int32
X.sort_indices(); del xx, ii, ip
meta = pd.read_csv(CACHE / "meta_data.csv", index_col=0, dtype={"Subject.ID": str, "Age": str, "Sample.ID": str}, float_precision="round_trip")
assert (meta.index.values == bcs).all(), "meta.data order differs from the count matrix"
adata = ad.AnnData(X=X, obs=meta.drop(columns=[c for c in meta.columns if c.endswith("_integrated")]),
                   var=pd.DataFrame(index=pd.Index(genes)))
adata.layers["counts"] = adata.X.copy()
for r_, key in (("umap", "X_umap_author"), ("pca", "X_pca_author")):
    e = pd.read_csv(CACHE / f"reduction_{r_}.csv", index_col=0)
    assert (e.index.values == bcs).all(); adata.obsm[key] = e.to_numpy(dtype=np.float64)
print(adata, f"\nassembled in {time.time() - t0:.0f} s; counts dtype {adata.layers['counts'].dtype}, max {adata.layers['counts'].max()}")

# %% [markdown]
# ## Verification against `data/GSE286182.h5ad`
#
# The comparison is exhaustive: (1) barcodes and genes, same order; (2) the sparse difference of the two count matrices
# has no non-zero entry (cell-by-cell identity of every count), the number of non-zero entries agrees, and per-nucleus and per-gene
# sums agree; (3) every shared metadata column is identical; (4) the author UMAP / PCA agree with `X_umap` / `X_pca` of the old file.

# %%
t0 = time.time()
old = ad.read_h5ad(VERIFY)
vr = []
def rec(check, ok, detail=""): vr.append(dict(check=check, passed=bool(ok), detail=str(detail)))
rec("n nuclei", old.n_obs == adata.n_obs, f"{adata.n_obs:,} (RDS) vs {old.n_obs:,} (h5ad)")
rec("n genes", old.n_vars == adata.n_vars, f"{adata.n_vars:,} vs {old.n_vars:,}")
rec("barcodes identical, same order", (old.obs_names.values == adata.obs_names.values).all(), "obs_names")
rec("barcode set identical", set(old.obs_names) == set(adata.obs_names))
rec("gene names identical, same order", (old.var_names.values == adata.var_names.values).all(), "var_names")
same_axes = (old.obs_names.values == adata.obs_names.values).all() and (old.var_names.values == adata.var_names.values).all()
if not same_axes:   # align by name so that the count comparison is still meaningful
    old = old[adata.obs_names, adata.var_names]
Xo = sp.csr_matrix(old.X); Xn = adata.layers["counts"]
rec("h5ad counts are integers", bool((Xo.data == np.round(Xo.data)).all()), f"dtype {old.X.dtype}")
rec("non-zero entries equal", Xo.nnz == Xn.nnz, f"{Xn.nnz:,} vs {Xo.nnz:,}")
D = (Xn.astype(np.float64) - Xo.astype(np.float64)).tocsr(); D.eliminate_zeros()
rec("full sparse difference has 0 non-zero entries", D.nnz == 0, f"{D.nnz} differing entries over {Xn.shape[0] * Xn.shape[1]:,} matrix cells")
rn, ro = np.asarray(Xn.sum(1)).ravel(), np.asarray(Xo.sum(1)).ravel(); rec("per-nucleus sums equal", (rn == ro).all(), f"max |diff| {np.abs(rn - ro).max()}")
cn_, co_ = np.asarray(Xn.sum(0)).ravel(), np.asarray(Xo.sum(0)).ravel(); rec("per-gene sums equal", (cn_ == co_).all(), f"max |diff| {np.abs(cn_ - co_).max()}")
rng = np.random.default_rng(1); ri = np.sort(rng.choice(adata.n_obs, 5000, replace=False)); ci = np.sort(rng.choice(adata.n_vars, 3000, replace=False))
rec("random 5000 x 3000 block equal", (Xn[ri][:, ci] != Xo[ri][:, ci]).nnz == 0, "seed 1")
mrows = []
for c in old.obs.columns:
    if c not in adata.obs.columns:
        mrows.append(dict(column=c, status="only in h5ad", detail=f"{old.obs[c].nunique()} unique")); continue
    a_, b_ = adata.obs[c], old.obs.loc[adata.obs_names, c]
    if pd.api.types.is_numeric_dtype(a_) and pd.api.types.is_numeric_dtype(b_):
        eq = np.allclose(a_.values.astype(float), b_.values.astype(float), rtol=0, atol=0, equal_nan=True); detail = f"max |diff| {np.nanmax(np.abs(a_.values.astype(float) - b_.values.astype(float))):.3g}"
    else:
        eq = (a_.astype(str).values == b_.astype(str).values).all(); detail = f"{a_.nunique()} levels"
    mrows.append(dict(column=c, status="identical" if eq else "DIFFERENT", detail=detail))
mrows += [dict(column=c, status="only in RDS", detail="") for c in adata.obs.columns if c not in old.obs.columns]
mtab = pd.DataFrame(mrows)
rec("shared metadata columns identical", (mtab.status[mtab.status.isin(["identical", "DIFFERENT"])] == "identical").all(),
    f"{int((mtab.status == 'identical').sum())} identical, {int((mtab.status == 'DIFFERENT').sum())} different")
for a_, b_ in (("X_umap_author", "X_umap"), ("X_pca_author", "X_pca")):
    rec(f"obsm {a_} == h5ad {b_}", np.allclose(adata.obsm[a_], old.obsm[b_][:, :adata.obsm[a_].shape[1]], rtol=0, atol=1e-12) and adata.obsm[a_].shape == old.obsm[b_].shape,
        f"shape {adata.obsm[a_].shape} vs {old.obsm[b_].shape}")
vtab = pd.DataFrame(vr); ALL_OK = bool(vtab.passed.all())
(V2WORK / "verification_geo_rds_vs_h5ad.json").write_text(json.dumps(dict(all_passed=ALL_OK, checks=vr, metadata=mrows), indent=1, default=str))
print(f"verification {'PASSED' if ALL_OK else 'FAILED'} ({time.time() - t0:.0f} s)"); print(vtab.to_string())
del old, Xo, D; assert ALL_OK, "verification against GSE286182.h5ad failed"
show(rn_tables_init())
table_show(vtab, "verification_checks", "Cell-by-cell verification of the counts extracted from the GEO Seurat object against <code>data/GSE286182.h5ad</code> "
           "(barcodes, genes, every count, sums, metadata, author embeddings).")
table_show(mtab, "verification_metadata", "Metadata columns of the RDS <code>meta.data</code> compared with <code>obs</code> of the earlier h5ad.")

# %% [markdown]
# ## Sample annotation
#
# `sampleName` is the lung core as named in the sample sheet (`limsID` = GEO `Sample.ID`; one core = one 10x library batch
# here, `Library.Ident` has one extra library for a core sequenced twice). The sheet adds `sample_group`, the patient
# metadata (`meta_*`) and the sample colours (`sampleColor`, `groupColor`).

# %%
lims = samples.set_index("limsID")
adata.obs["sampleName"] = adata.obs["Sample.ID"].map(lims["sampleName"]).values
assert adata.obs.sampleName.notna().all(), "Sample.ID without sample sheet entry"
assert adata.obs.sampleName.nunique() == len(samples) == 54
sheet_cols = ["sample_group"] + [c for c in samples.columns if c.startswith("meta_")]
adata.obs = adata.obs.join(samples.set_index("sampleName")[sheet_cols], on="sampleName")
assert (adata.obs.sample_group.astype(str).values == adata.obs["Disease.Ident"].astype(str).values).all(), "sample_group differs from Disease.Ident"
for c in adata.obs.columns:
    if adata.obs[c].dtype == object: adata.obs[c] = adata.obs[c].astype(str).replace("nan", np.nan).astype("category")
add_sample_colors(adata, ROOT / design["conventions"]["colour_sheet"])
cmp_ = (adata.obs.groupby("sampleName", observed=True).size().rename("nuclei_in_object").to_frame()
        .join(samples.set_index("sampleName")[["sample_group", "limsID", "meta_GEO_nuclei"]]))
cmp_["meta_GEO_nuclei"] = cmp_.meta_GEO_nuclei.astype(int); cmp_["match"] = cmp_.nuclei_in_object == cmp_.meta_GEO_nuclei
print(f"nuclei per core match the sample sheet (meta_GEO_nuclei) for {int(cmp_.match.sum())}/{len(cmp_)} cores")
if DEV:
    adata = adata[adata.obs.groupby("sampleName", observed=True).cumcount().values < 1500].copy()
N_STEPS = [dict(step="GEO Seurat object (RNA counts)", nuclei=int(adata.n_obs), genes=int(adata.n_vars))]
print(adata)

# %% [markdown]
# ## QC metrics

# %%
adata.var["mt"] = adata.var_names.str.startswith("MT-")
adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
adata.var["hb"] = adata.var_names.str.contains(r"^HB[^(PES)]", regex=True)
print("mitochondrial genes:", int(adata.var.mt.sum()), "| ribosomal:", int(adata.var.ribo.sum()))
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], inplace=True, percent_top=[20], log1p=True)
def mad_out(x, n):
    return np.abs(x - np.median(x)) > n * np.median(np.abs(x - np.median(x)))
nmad = int(QC["report_mad_outliers"])
adata.obs["qc_mad_outlier"] = (adata.obs.groupby("sampleName", observed=True)[["log1p_total_counts", "log1p_n_genes_by_counts", "pct_counts_in_top_20_genes"]]
                               .transform(lambda x: mad_out(x.values, nmad)).any(axis=1))
# thresholds: design defaults, optional per-sample overrides from the sample sheet (empty = default)
lim = samples.set_index("sampleName")[["min_genes", "max_genes", "max_pct_mt"]].apply(pd.to_numeric, errors="coerce")
lim = lim.fillna({"min_genes": float(QC["min_genes"]), "max_genes": float(QC["max_genes"]), "max_pct_mt": float(QC["max_pct_mt"])})
L = lim.reindex(adata.obs.sampleName.astype(str)).set_axis(adata.obs_names)
MT_NMAD = float(QC["mt_nmad"])
def mt_thr(x, cap):
    med = np.median(x); return min(med + MT_NMAD * np.median(np.abs(x - med)), cap)
thr = adata.obs.groupby("sampleName", observed=True).pct_counts_mt.agg(lambda x: mt_thr(x.values, float(QC["max_pct_mt"]))).rename("mt_threshold")
adata.obs["qc_mt_threshold"] = adata.obs.sampleName.astype(str).map(thr).values
adata.obs["qc_low_genes"] = adata.obs.n_genes_by_counts <= L.min_genes
adata.obs["qc_high_genes"] = adata.obs.n_genes_by_counts >= L.max_genes
adata.obs["qc_high_mt_mad"] = adata.obs.pct_counts_mt > adata.obs.qc_mt_threshold      # reported only (not used for removal)
adata.obs["qc_high_mt"] = adata.obs.pct_counts_mt > L.max_pct_mt                       # fixed cap (design max_pct_mt): used for removal
adata.obs["qc_pass"] = ~(adata.obs.qc_low_genes | adata.obs.qc_high_genes | adata.obs.qc_high_mt)
print(f"QC pass: {adata.obs.qc_pass.sum():,} / {adata.n_obs:,}; flagged: low genes {adata.obs.qc_low_genes.sum():,}, high genes {adata.obs.qc_high_genes.sum():,}, "
      f"high mt (> {QC['max_pct_mt']} %) {adata.obs.qc_high_mt.sum():,} (adaptive median + {MT_NMAD:g} MAD rule, reported only: {adata.obs.qc_high_mt_mad.sum():,}); {nmad}-MAD outliers {adata.obs.qc_mad_outlier.sum():,} "
      f"(of which {(adata.obs.qc_mad_outlier & adata.obs.qc_pass).sum():,} pass the cut-offs)")

# %%
import seaborn as sns
order = samples.sampleName.tolist(); pal = dict(zip(samples.sampleName, adata.obs.drop_duplicates("sampleName").set_index("sampleName").sampleColor.reindex(samples.sampleName)))
fig, axes = plt.subplots(3, 1, figsize=(max(10, 0.22 * len(order)), 10), sharex=True)
for ax, (col, lab) in zip(axes, [("n_genes_by_counts", "genes per nucleus"), ("total_counts", "UMI per nucleus"), ("pct_counts_mt", "% mitochondrial")]):
    sns.violinplot(data=adata.obs, x="sampleName", y=col, order=order, hue="sampleName", palette=pal, ax=ax, density_norm="width",
                   inner=None, linewidth=0.3, cut=0, legend=False)
    ax.set_ylabel(lab); ax.set_xlabel("")
    if col != "pct_counts_mt": ax.set_yscale("log")
axes[0].axhline(float(QC["min_genes"]), ls="dashed", color="#666666"); axes[0].axhline(float(QC["max_genes"]), ls="dashed", color="#666666")
axes[2].axhline(float(QC["max_pct_mt"]), ls="dashed", color="#666666")
axes[2].scatter(range(len(order)), thr.reindex(order).values, marker="_", s=60, color="black", zorder=5)
axes[2].tick_params(axis="x", rotation=90, labelsize=6)
axes[0].set_title("QC metrics per core before filtering", loc="left")
show(rn_tables_init())
fig_show(fig, "qc_violins_per_sample", f"QC metrics per core before filtering (all {adata.n_obs:,} nuclei). Dashed lines: design "
         f"cut-offs (genes {QC['min_genes']}-{QC['max_genes']}; mitochondrial cap {QC['max_pct_mt']}%); black ticks: adaptive per-core mitochondrial "
         f"threshold (median + {QC['mt_nmad']} MAD, capped at {QC['max_pct_mt']}%), reported only.")

# %%
o_ = adata.obs.sample(min(120000, adata.n_obs), random_state=0)
fig, ax = plt.subplots(figsize=(6.5, 5))
s_ = ax.scatter(o_.total_counts, o_.n_genes_by_counts, c=o_.pct_counts_mt.clip(upper=5), s=1, cmap="viridis", rasterized=True)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("UMI per nucleus"); ax.set_ylabel("genes per nucleus")
plt.colorbar(s_, ax=ax, label="% mitochondrial (capped at 5)")
ax.set_title("UMI vs genes per nucleus", loc="left")
fig_show(fig, "qc_scatter_all", f"Genes versus UMI per nucleus, coloured by mitochondrial fraction (random {len(o_):,} of {adata.n_obs:,} nuclei).")

# %% [markdown]
# ## Flagged nuclei and filtering
#
# The flags are computed first (table below, per core and criterion); nuclei failing any design cut-off are then removed.

# %%
flag = (adata.obs.groupby("sampleName", observed=True)
        .agg(nuclei_loaded=("qc_pass", "size"), low_genes=("qc_low_genes", "sum"), high_genes=("qc_high_genes", "sum"), high_mt=("qc_high_mt", "sum"), high_mt_mad_only=("qc_high_mt_mad", "sum"),
             removed_any=("qc_pass", lambda x: int((~x).sum())), mad_outliers_flagged=("qc_mad_outlier", "sum"), mt_threshold=("qc_mt_threshold", "first"))
        .reset_index())
flag["pct_removed"] = (100 * flag.removed_any / flag.nuclei_loaded).round(2)
flag = samples[["sampleName", "sample_group"]].merge(flag, on="sampleName", how="left")
table_show(flag, "qc_flags_per_sample", "Nuclei flagged per core and criterion before any removal: <code>low_genes</code> (<= min genes), "
           "<code>high_genes</code> (>= max genes), <code>high_mt</code> (above the fixed mitochondrial cap), <code>high_mt_mad_only</code> (above the adaptive per-core "
           "median + 3 MAD threshold; reported, not removed), the number removed (failing any removal criterion) "
           f"and the {nmad}-MAD outliers (reported, not removed).")
n_before = adata.n_obs
adata = adata[adata.obs.qc_pass].copy()
N_STEPS.append(dict(step="after QC filter (genes per nucleus, mitochondrial cap)", nuclei=int(adata.n_obs), genes=int(adata.n_vars)))
sc.pp.filter_genes(adata, min_cells=int(QC["min_cells_per_gene"]))
N_STEPS.append(dict(step=f"genes detected in >= {QC['min_cells_per_gene']} nuclei", nuclei=int(adata.n_obs), genes=int(adata.n_vars)))
print(f"removed {n_before - adata.n_obs:,} nuclei ({100 * (n_before - adata.n_obs) / n_before:.2f} %); after QC: {adata.n_obs:,} nuclei x {adata.n_vars:,} genes")
after = adata.obs.groupby("sampleName", observed=True).size().rename("nuclei_after_qc")
qtab = flag[["sampleName", "sample_group", "nuclei_loaded", "removed_any", "pct_removed"]].merge(after.reset_index(), on="sampleName", how="left")
qtab = qtab.merge(adata.obs.groupby("sampleName", observed=True).agg(median_genes=("n_genes_by_counts", "median"), median_umi=("total_counts", "median"),
                  median_pct_mt=("pct_counts_mt", "median"), mad_outliers_kept=("qc_mad_outlier", "sum")).reset_index(), on="sampleName", how="left")
table_show(qtab, "qc_cells_per_sample", "Nuclei per core before and after QC filtering, with median QC metrics of the retained "
           f"nuclei and the number of retained nuclei flagged as {nmad}-MAD outliers (reported, not removed).")
adata.uns["qc_parameters"] = json.dumps(dict(QC, limits_default=True, genes_kept=int(adata.n_vars)))
adata.uns["preprocessing_counts"] = json.dumps(N_STEPS)
adata.write_h5ad(V2WORK / "03_qc.h5ad"); print(pd.DataFrame(N_STEPS))
