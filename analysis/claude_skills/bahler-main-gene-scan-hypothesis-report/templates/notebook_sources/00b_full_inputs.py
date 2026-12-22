# title: Full-object inputs
# %% [markdown]
# # Inputs for the full-object run, computed inside this book
#
# The scan needs four per-nucleus annotations and two genome-wide result sets that the project's other books made **on the geosketch only**:
#
# | input | made on the sketch by | made here for the full object by |
# |---|---|---|
# | fibrosis grade and score of each core | book 02, chapter 01 (microCT surface density) | copied per core (`sampleName`) from the sketch; a core property, not a nucleus property |
# | `cta_celltypist_HLCA` (fine label) | book 01, chapter 07 (CellTypist, Human Lung Atlas model) | the same model, per-nucleus prediction on raw counts normalised to 10,000 and log1p |
# | `disease_axis` (healthy-to-disease order within each cell type) | book 02, chapter 03 | the same algorithm: out-of-fold grade classifier (5 folds grouped by patient) on 20 PCs of 2,000 HVGs of the decontX counts, and diffusion pseudotime rooted at the most control-like nucleus; combined by rank when they agree |
# | IPF vs Control per cell type | book 03 (glmGamPoi, patient-level pseudobulks of `decontX_counts`) | the same model on all nuclei, on `decontX_counts` and, for the ambient check, on raw `counts` |
# | fibrosis trend per cell type | book 02, chapter 04 (glmGamPoi on core and patient pseudobulks of raw counts) | the same model on all nuclei |
#
# **Scope (analyst decision 2026-12-22).** This is a Bähler-only full-object run: books 01-03, the full object and the sketch are **not changed**. Everything is written to `workdir/10_bahler_hypothesis_scan/full/inputs/`, and the other chapters join the annotations to the object in memory (`bahler_params.add_obs_inputs`). Results can differ from books 01-03 once those are re-run on the full object with their own sweeps.
#
# On the geosketch this chapter does nothing: the sketch already carries every input.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("00b_full_inputs.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, fast_matrix_market as fmm, warnings, json
from scipy import stats
warnings.filterwarnings("ignore")
use_gs = geosketch_mode(design, USE_GEOSKETCH); MODE = "geosketch" if use_gs else "full"
SK = Path.cwd().parent / "claude_skills"
sys.path.insert(0, str(SK / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
P = bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, MODE)
RUN = not use_gs
if not RUN:
    show("_Geosketch run: the sketch carries all inputs (books 01-03); nothing to compute here._")
else:
    INP = Path(P["obs_inputs"]).parent; INP.mkdir(parents=True, exist_ok=True)
    adata, _ = load_input(design, ROOT, use_geosketch=False)
    gs_obs = ad.read_h5ad(object_paths(design, ROOT)[1], backed="r").obs
    print(f"full object {adata.n_obs:,} nuclei; sketch {len(gs_obs):,}")

# %% [markdown]
# ## Fibrosis grade and score per core

# %%
if RUN:
    core = gs_obs.drop_duplicates("sampleName").set_index("sampleName")[["fibrosis_grade", "fibrosis_score"]]
    miss = sorted(set(adata.obs.sampleName.astype(str)) - set(core.index.astype(str)))
    assert not miss, f"cores without a grade in the sketch: {miss}"
    OI = pd.DataFrame(index=adata.obs_names.astype(str))
    OI["fibrosis_grade"] = core.fibrosis_grade.astype(str).reindex(adata.obs.sampleName.astype(str)).values
    OI["fibrosis_score"] = core.fibrosis_score.reindex(adata.obs.sampleName.astype(str)).values.astype(float)
    LEVELS = list(design["fibrosis_progression"]["grade_levels"])
    adata.obs["fibrosis_grade"] = pd.Categorical(OI.fibrosis_grade.values, categories=LEVELS)
    adata.obs["fibrosis_score"] = OI.fibrosis_score.values
    table_show(core.reset_index().sort_values("fibrosis_score"), "full_core_grades", "Fibrosis grade and score per core, copied from the sketch (core properties from microCT; book 02, chapter 01).", init=True)

# %% [markdown]
# ## HLCA fine labels (CellTypist)

# %%
if RUN:
    import celltypist, celltypist.models as cmodels
    cache = os.environ.get("CELLTYPIST_FOLDER", str(WORK / "analysis_cache" / "celltypist_models")); cmodels.models_path = cache
    cmodels.download_models(model=["Human_Lung_Atlas.pkl"], force_update=False)
    ct_in = ad.AnnData(X=adata.layers["counts"].astype(np.float32).copy(), obs=pd.DataFrame(index=adata.obs_names), var=pd.DataFrame(index=adata.var_names))
    sc.pp.normalize_total(ct_in, target_sum=1e4); sc.pp.log1p(ct_in)
    pred = celltypist.annotate(ct_in, model=str(Path(cache) / "Human_Lung_Atlas.pkl"), majority_voting=False)
    OI["cta_celltypist_HLCA"] = pred.predicted_labels["predicted_labels"].astype(str).values
    OI["cta_celltypist_HLCA_conf"] = pred.probability_matrix.max(axis=1).values.astype(float)
    del ct_in, pred
    adata.obs["cta_celltypist_HLCA"] = OI.cta_celltypist_HLCA.values
    # agreement with the sketch labels on the nuclei that are in the sketch
    common = gs_obs.index.astype(str).intersection(OI.index)
    agree = (OI.loc[common, "cta_celltypist_HLCA"].values == gs_obs.loc[common, "cta_celltypist_HLCA"].astype(str).values).mean()
    print(f"CellTypist {celltypist.__version__}: {OI.cta_celltypist_HLCA.nunique()} labels; agreement with the sketch labels on {len(common):,} shared nuclei: {agree:.1%}")

# %% [markdown]
# ## Disease axis per cell type

# %%
def rank01(v):
    v = np.asarray(v, float); r = stats.rankdata(v); return (r - 1) / max(len(v) - 1, 1)

def axis_celltype(ct_name, seed=0):
    """book 02 chapter 03 algorithm (classifier + diffusion pseudotime), without its figures and gene correlations"""
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedGroupKFold
    from sklearn.preprocessing import StandardScaler
    AP = design["fibrosis_progression"]["disease_axis_params"]
    idx = np.where(adata.obs.clusterName.astype(str).values == ct_name)[0]; o = adata.obs.iloc[idx]
    a = ad.AnnData(X=adata.layers["decontX_counts"][idx].tocsr().astype(np.float32), obs=pd.DataFrame(index=o.index), var=pd.DataFrame(index=adata.var_names))
    sc.pp.filter_genes(a, min_cells=5); sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=min(int(AP["n_hvg"]), a.n_vars - 1), flavor="seurat")
    b = a[:, a.var.highly_variable].copy(); sc.pp.scale(b, max_value=10)
    npc = int(min(int(AP["n_pcs"]), b.n_obs - 1, b.n_vars - 1)); sc.tl.pca(b, n_comps=npc, random_state=seed)
    Z = StandardScaler().fit_transform(b.obsm["X_pca"])
    g = o.fibrosis_grade.cat.codes.values.astype(int); subj = o.meta_Subject.astype(str).values
    kept = [i for i in range(4) if (g == i).sum() >= 10]
    if 0 not in kept or len(kept) < 2 or len(set(subj)) < 3:
        return None, dict(celltype=ct_name, n_nuclei=len(idx), status="skipped")
    Pm = np.full((len(idx), 4), np.nan)
    cv = StratifiedGroupKFold(n_splits=int(min(5, len(set(subj)))), shuffle=True, random_state=seed)
    for tr, te in cv.split(Z, g, subj):
        tr = tr[np.isin(g[tr], kept)]
        if len(set(g[tr])) < 2: continue
        lr = LogisticRegression(C=0.1, class_weight="balanced", max_iter=3000).fit(Z[tr], g[tr])
        Pm[np.ix_(te, lr.classes_)] = lr.predict_proba(Z[te]); Pm[np.ix_(te, [c for c in range(4) if c not in lr.classes_])] = 0.0
    Pm = np.nan_to_num(Pm, nan=0.0); E = Pm @ np.arange(4)
    sc.pp.neighbors(b, n_neighbors=15, use_rep="X_pca", n_pcs=npc, random_state=seed); sc.tl.diffmap(b, n_comps=15)
    b.uns["iroot"] = int(np.argmax(Pm[:, 0])); sc.tl.dpt(b)
    dpt = b.obs["dpt_pseudotime"].values.astype(float); bad = ~np.isfinite(dpt)
    if bad.any(): dpt[bad] = np.nanmax(dpt[~bad]) if (~bad).any() else 0.0
    r_cd = stats.spearmanr(E, dpt)[0]
    axis = rank01(rank01(E) + rank01(dpt)) if r_cd >= 0.2 else rank01(E)
    return pd.Series(axis, index=o.index), dict(celltype=ct_name, n_nuclei=len(idx), status="ok", spearman_clf_vs_dpt=r_cd,
                                                 basis="clf + dpt" if r_cd >= 0.2 else "clf only", spearman_axis_vs_grade=stats.spearmanr(axis, g)[0])

if RUN:
    MIN_N = int(design["fibrosis_progression"]["min_nuclei_per_celltype"])
    cnt = adata.obs.clusterName.value_counts()
    OI["disease_axis"] = np.nan; info = []
    for ct in [c for c in cnt.index if cnt[c] >= MIN_N]:
        ax_, inf = axis_celltype(str(ct)); info.append(inf)
        if ax_ is not None: OI.loc[ax_.index.astype(str), "disease_axis"] = ax_.values
    INF = pd.DataFrame(info)
    common = gs_obs.index.astype(str).intersection(OI.index)
    gsa = gs_obs.loc[common, "disease_axis"].astype(float); fa = OI.loc[common, "disease_axis"]
    ok = gsa.notna() & fa.notna()
    print(f"disease axis: {INF.status.eq('ok').sum()} of {len(INF)} cell types scored; Spearman with the sketch axis on {ok.sum():,} shared nuclei: {stats.spearmanr(gsa[ok], fa[ok])[0]:.2f}")
    table_show(INF, "full_disease_axis", "Disease axis per cell type on the full object: nuclei, scoring status, agreement of classifier and pseudotime, and the correlation of the axis with the core grade.")
    OI.to_csv(P["obs_inputs"], sep="\t")
    print("written:", P["obs_inputs"], OI.shape)

# %% [markdown]
# ## Pseudobulks for the IPF-vs-Control DGE and the fibrosis trend

# %%
if RUN:
    GW = P["genome_wide_results"]
    D_DX, D_RAW, D_TR = Path(GW["dge"]).parent, Path(GW["dge_raw_counts"]).parent, Path(GW["trend"]).parent
    obs = adata.obs
    contr = pd.DataFrame([dict(contrast=f"DGE_{ct}_IPF_vs_{ct}_Control", celltype_col="clusterName", group_a=f"{ct}|IPF", group_b=f"{ct}|Control")
                          for ct in sorted(obs.clusterName.astype(str).unique())])
    def write_pb(layer, out_dir):
        (out_dir / "pb").mkdir(parents=True, exist_ok=True)
        key = obs.clusterName.astype(str) + "|" + obs.sample_group.astype(str) + "||" + obs.meta_Subject.astype(str)
        codes, uniq = pd.factorize(key.values)
        G_ = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
        Pm = (G_ @ adata.layers[layer].tocsr()).tocsr(); Pm.data = np.round(Pm.data); Pm.eliminate_zeros()
        n = np.bincount(codes)
        cd = pd.DataFrame([dict(pb_id=f"clusterName::{k}", celltype_col="clusterName", group=k.split("||")[0], unit=k.split("||")[1], n_cells=int(c_)) for k, c_ in zip(uniq, n)])
        fmm.mmwrite(str(out_dir / "pb" / "counts.mtx"), Pm.T.tocoo()); cd.to_csv(out_dir / "pb" / "coldata.csv", index=False)
        pd.Series(adata.var_names).to_csv(out_dir / "pb" / "genes.txt", index=False, header=False); contr.to_csv(out_dir / "contrasts.csv", index=False)
        return cd
    for lay, d_ in (("decontX_counts", D_DX), ("counts", D_RAW)):
        cd = write_pb(lay, d_); print(f"{lay}: {len(cd):,} patient pseudobulks, median {cd.n_cells.median():.0f} nuclei")
    # trend pseudobulks (book 02 chapter 04: raw counts per core and per patient)
    FP = design["fibrosis_progression"]; MINCORES = int(FP["trend_test"]["min_cores_per_celltype"])
    o2 = obs[["sampleName", "clusterName", "meta_Subject", "meta_Sex", "meta_SurfaceDensity"]].astype(str).copy()
    o2["SD"] = obs.meta_SurfaceDensity.astype(float).values; o2["grade_i"] = obs.fibrosis_grade.cat.codes.astype(int).values
    core_tab = o2.drop_duplicates("sampleName").set_index("sampleName")[["meta_Subject", "meta_Sex", "SD", "grade_i"]]
    mu, sdv = (-core_tab.SD).mean(), (-core_tab.SD).std(); zf = lambda sd_: (-sd_ - mu) / sdv
    counts = adata.layers["counts"].tocsr()
    k_core = (o2.clusterName + "||" + o2.sampleName).values
    codes, uc = pd.factorize(k_core); G_ = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uc), len(codes)))
    Pc = (G_ @ counts).tocsr(); nc = np.bincount(codes)
    cd_core = pd.DataFrame({"pb_id": ["core::" + u for u in uc], "level": "core", "celltype": [u.split("||")[0] for u in uc], "unit": [u.split("||")[1] for u in uc], "n_cells": nc})
    cd_core["subject"] = core_tab.meta_Subject.reindex(cd_core.unit).values; cd_core["sex"] = core_tab.meta_Sex.reindex(cd_core.unit).values
    cd_core["SD"] = core_tab.SD.reindex(cd_core.unit).values; cd_core["grade_i"] = core_tab.grade_i.reindex(cd_core.unit).values; cd_core["xv"] = zf(cd_core.SD)
    sel = (cd_core.n_cells >= 10).values; cs = cd_core[sel].reset_index(drop=True); skey = (cs.celltype + "||" + cs.subject).values
    codes2, us = pd.factorize(skey); Gs = sp.csr_matrix((np.ones(len(codes2)), (codes2, np.arange(len(codes2)))), shape=(len(us), len(codes2)))
    Ps = (Gs @ Pc[np.where(sel)[0]]).tocsr(); cs["key"] = skey
    cd_sub = cs.groupby("key").agg(celltype=("celltype", "first"), unit=("subject", "first"), n_cells=("n_cells", "sum"), n_cores=("unit", "size"), SD=("SD", "mean"), sex=("sex", "first")).loc[us].reset_index(drop=True)
    cd_sub["subject"] = cd_sub.unit; cd_sub["pb_id"] = ["subject::" + k for k in us]; cd_sub["level"] = "subject"; cd_sub["xv"] = zf(cd_sub.SD); cd_sub["grade_i"] = np.nan
    (D_TR / "pb").mkdir(parents=True, exist_ok=True)
    fmm.mmwrite(str(D_TR / "pb" / "counts.mtx"), sp.vstack([Pc, Ps]).tocsr().T.tocoo()); pd.concat([cd_core, cd_sub], ignore_index=True).to_csv(D_TR / "pb" / "coldata.csv", index=False)
    pd.Series(adata.var_names).to_csv(D_TR / "pb" / "genes.txt", index=False, header=False)
    print(f"trend: {len(cd_core):,} core and {len(cd_sub):,} patient pseudobulks")
    D_DX_s, D_RAW_s, D_TR_s, MINCORES_i = str(D_DX), str(D_RAW), str(D_TR), MINCORES
else:
    D_DX_s = D_RAW_s = D_TR_s = ""; MINCORES_i = 8
RUN_i = int(RUN)

# %% [markdown]
# ## glmGamPoi (R): IPF vs Control and fibrosis trend
# Same models and thresholds as books 03 and 02: patient-level pseudobulks with ≥ 10 nuclei, ≥ 3 patients per group, `~ sample_group`, quasi-likelihood F test; trend `~ x` (minus surface density, z-scored; `+ sex` on core pseudobulks when both sexes have ≥ 2 patients) on core and patient pseudobulks.

# %%
%%R -i D_DX_s -i D_RAW_s -i D_TR_s -i MINCORES_i -i RUN_i
if (RUN_i == 1) {
suppressMessages({library(glmGamPoi); library(Matrix); library(BiocParallel)})
BP <- MulticoreParam(workers = max(1, min(16, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")))))
dge_level <- function(dd) {
  cnt <- as(readMM(file.path(dd, "pb", "counts.mtx")), "CsparseMatrix"); rownames(cnt) <- readLines(file.path(dd, "pb", "genes.txt"))
  cd <- read.csv(file.path(dd, "pb", "coldata.csv"), stringsAsFactors = FALSE); colnames(cnt) <- cd$pb_id
  ctr <- read.csv(file.path(dd, "contrasts.csv"), stringsAsFactors = FALSE)
  one <- function(i) {
    r <- ctr[i, ]; m <- cd[cd$group %in% c(r$group_a, r$group_b) & cd$n_cells >= 10, ]
    if (sum(m$group == r$group_a) < 3 || sum(m$group == r$group_b) < 3) return(NULL)
    y <- as.matrix(cnt[, m$pb_id, drop = FALSE]); y <- y[rowSums(y >= 5) >= 3, , drop = FALSE]
    m$grp <- factor(ifelse(m$group == r$group_a, "A", "B"), levels = c("B", "A")); rownames(m) <- m$pb_id
    X <- model.matrix(~ grp, data = m); stopifnot(identical(rownames(X), colnames(y)))
    fit <- glm_gp(y, design = X, size_factors = "normed_sum", on_disk = FALSE)
    res <- test_de(fit, contrast = grpA); res$baseMean <- rowMeans(t(t(y) / fit$size_factors)); res$contrast <- r$contrast; res
  }
  out <- bplapply(seq_len(nrow(ctr)), function(i) tryCatch(one(i), error = function(e) conditionMessage(e)), BPPARAM = BP)
  err <- vapply(out, is.character, TRUE)
  write.csv(data.frame(contrast = ctr$contrast, status = ifelse(err, paste("error:", unlist(ifelse(err, out, ""))), ifelse(vapply(out, is.null, TRUE), "skipped: < 3 patients per group", "ok"))),
            file.path(dd, "dge_contrast_info.csv"), row.names = FALSE)
  res <- do.call(rbind, out[!err])
  if (is.null(res)) stop("no contrast succeeded: see ", file.path(dd, "dge_contrast_info.csv"))
  names(res)[names(res) == "name"] <- "gene"; names(res)[names(res) == "lfc"] <- "logFC"; names(res)[names(res) == "adj_pval"] <- "padj"
  write.csv(res, file.path(dd, "dge_results_long.csv"), row.names = FALSE)
  cat(dd, ":", length(unique(res$contrast)), "contrasts tested\n")
}
dge_level(D_DX_s); dge_level(D_RAW_s)
dd <- D_TR_s
cnt <- as(readMM(file.path(dd, "pb", "counts.mtx")), "CsparseMatrix"); rownames(cnt) <- readLines(file.path(dd, "pb", "genes.txt"))
cd <- read.csv(file.path(dd, "pb", "coldata.csv"), stringsAsFactors = FALSE); colnames(cnt) <- cd$pb_id
jobs <- expand.grid(analysis = c("core_SD", "core_grade", "subject_SD"), celltype = sort(unique(cd$celltype)), stringsAsFactors = FALSE)
run_job <- function(i) {
  a <- jobs$analysis[i]; ct <- jobs$celltype[i]; lvl <- ifelse(a == "subject_SD", "subject", "core")
  m <- cd[cd$level == lvl & cd$celltype == ct & (lvl == "subject" | cd$n_cells >= 10), ]
  if (nrow(m) == 0) return(NULL)
  m$x <- m[[ifelse(a == "core_grade", "grade_i", "xv")]]; rownames(m) <- m$pb_id
  need <- ifelse(lvl == "core", MINCORES_i, 6); need_p <- ifelse(lvl == "core", 4, 6)
  if (nrow(m) < need || length(unique(m$subject)) < need_p || sd(m$x) == 0) return(NULL)
  y <- as.matrix(cnt[, m$pb_id, drop = FALSE]); y <- y[rowSums(y >= 3) >= max(MINCORES_i, ceiling(0.25 * nrow(m))), , drop = FALSE]
  use_sex <- lvl == "core" && all(table(unique(m[, c("subject", "sex")])$sex) >= 2) && length(unique(m$sex)) > 1
  X <- if (use_sex) model.matrix(~ x + factor(sex), data = m) else model.matrix(~ x, data = m)
  if (qr(X)$rank < ncol(X)) X <- model.matrix(~ x, data = m)
  colnames(X)[2] <- "xv"
  fit <- glm_gp(y, design = X, size_factors = "normed_sum", on_disk = FALSE)
  res <- test_de(fit, contrast = "xv"); res$baseMean <- rowMeans(t(t(y) / fit$size_factors)); res$analysis <- a; res$celltype <- ct; res
}
out <- bplapply(seq_len(nrow(jobs)), function(i) tryCatch(run_job(i), error = function(e) conditionMessage(e)), BPPARAM = BP)
err <- vapply(out, is.character, TRUE)
if (any(err)) { jobs$status <- ifelse(err, unlist(ifelse(err, out, "")), "ok"); write.csv(jobs, file.path(dd, "trend_job_info.csv"), row.names = FALSE) }
res <- do.call(rbind, out[!err])
if (is.null(res)) stop("no trend job succeeded")
write.csv(res, file.path(dd, "trend_results_long.csv"), row.names = FALSE)
cat("trend:", nrow(unique(res[, c("analysis", "celltype")])), "analysis x cell-type combinations tested; glmGamPoi", as.character(packageVersion("glmGamPoi")), "\n")
}

# %%
if RUN:
    for f in (GW["dge"], GW["dge_raw_counts"], GW["trend"]):
        d = pd.read_csv(f); print(Path(f).relative_to(ROOT), f"{len(d):,} rows")
    dx = pd.read_csv(GW["dge"]); gs_dge = pd.read_csv(WORK / "03_dge_analysis" / "geosketch" / "dge_results_long.csv")
    mm = dx.merge(gs_dge, on=["gene", "contrast"], suffixes=("_full", "_sketch"))
    print(f"IPF vs Control, full vs sketch: Spearman of logFC {stats.spearmanr(mm.logFC_full, mm.logFC_sketch)[0]:.2f} over {len(mm):,} gene x cell-type pairs; "
          f"padj < 0.05: full {(dx.padj < 0.05).sum():,}, sketch {(gs_dge.padj < 0.05).sum():,}")
