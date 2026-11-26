# title: MOFAcell: multicellular factor model
# %% [markdown]
# # MOFAcell 2: multicellular factor model
#
# Multicellular factor analysis (Ramirez Flores et al. 2023, *eLife*) treats each cell type's pseudobulk expression as
# one view of a MOFA model. It finds factors, i.e. coordinated programmes across cell types, that vary between samples.
# The implementation uses liana-py, decoupler and mofapy2 (through muon), following the template of project 690,
# module 12. Parameters are in `SNIPF632.design.yaml`, section `mofa`.
#
# 1. **Pseudobulk** per sample x cell type (sum of raw counts, layer `counts`). Profiles from fewer than `min_cells`
#    cells or `min_counts` counts are discarded.
# 2. **Views.** A cell type becomes a view if it keeps a profile in at least `min_sample_frac` of the samples. Genes
#    per view are filtered with the edgeR `filterByExpr` logic.
# 3. **Normalisation** with edgeR TMM (re-implemented) and log2(CPM + 1). **HVGs** per view: biological variance
#    above a lowess mean-variance trend (scran `modelGeneVar` equivalent).
# 4. **Background genes.** Cell-type markers (pseudobulk edgeR QL, each cell type vs the rest) are removed from the
#    HVGs of every *other* view (ambient / doublet signal).
# 5. **Composition view:** centred log-ratio of all cell-type proportions per sample.
# 6. **Masking:** profiles without cell-type identity (robust z of the identity score < `identity_z`) are set to missing.
# 7. **MOFA:** Gaussian likelihoods, no feature-wise sparsity, ARD, `use_obs = "union"`, `n_factors` factors, and
#    stability over `n_seeds` further seeds.
#
# **Geosketch note:** the sketch has few cells per sample (about 630). Fewer cell types pass the view filter, and the
# composition view reflects the sketch, not the tissue. The model is fitted for testing; the full-data run is the one
# to interpret.

# %%
USE_GEOSKETCH = None    # central switch: design objects.use_geosketch / env SNIPF632_USE_GEOSKETCH
design, samples = setup_chapter("12_mofa_model.ipynb")
import scanpy as sc, anndata as ad, mudata as md, muon as mu, liana as li, decoupler as dc, h5py, matplotlib.pyplot as plt
from statsmodels.nonparametric.smoothers_lowess import lowess
from importlib.metadata import version
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
P = design["mofa"]                     # parameters: SNIPF632.design.yaml, section mofa
SK, CT, LAYER, VIEW_SEP = P["sample"], P["celltype"], P["counts_layer"], ":"
OVR = P.get("geosketch_overrides") or {}
if use_gs and OVR and not DEV:            # few cells per sample on the sketch: relaxed view thresholds (design file)
    P = {**P, **OVR}
    show(f"**Geosketch mode:** view thresholds relaxed to {OVR} (design file `mofa.geosketch_overrides`); the full-data run uses "
         f"min_cells {design['mofa']['min_cells']} and min_sample_frac {design['mofa']['min_sample_frac']} (article values).")
MIN_CELLS, MIN_COUNTS, MIN_SAMPLE_FRAC = (10, 200, 0.5) if DEV else (P["min_cells"], P["min_counts"], P["min_sample_frac"])
FBE, MARKER_FDR, MARKER_LFC = P["filter_by_expr"], P["marker_fdr"], P["marker_lfc"]
MARKER_METHOD = P.get("marker_method", "voom")
IDENTITY_TOP, IDENTITY_Z, N_FACTORS, N_SEEDS, SEED = P["identity_top"], P["identity_z"], P["n_factors"], (1 if DEV else P["n_seeds"]), P["seed"]
MOFA_DIR = V2WORK / "mofa" / ("geosketch" if use_gs else "full"); MOFA_DIR.mkdir(parents=True, exist_ok=True)
covs = pd.read_csv(MOFA_DIR / "sample_covariates.csv").set_index(SK)
adata.obs[SK] = adata.obs[SK].astype(str); adata.obs[CT] = adata.obs[CT].astype(str)
adata.X = adata.layers[LAYER]
assert np.allclose(adata.X[:5000].data, np.round(adata.X[:5000].data)), "counts layer must hold counts"
CTCOL = adata.obs[[CT, "clusterColor"]].drop_duplicates().set_index(CT)["clusterColor"].to_dict()
print(f"{NOTE} | {adata.obs[SK].nunique()} samples | {adata.obs[CT].nunique()} cell types | mofapy2 {version('mofapy2')} | muon {version('muon')}")

# %% [markdown]
# ## View selection

# %%
show(rn_tables_init())
ncell = pd.crosstab(adata.obs[SK], adata.obs[CT])
frac_ok = (ncell >= MIN_CELLS).mean(0).sort_values(ascending=False)
VIEWS = frac_ok[frac_ok >= MIN_SAMPLE_FRAC].index.tolist()
summary = pd.DataFrame({"cells_total": ncell.sum(0), f"samples_with_>={MIN_CELLS}_cells": (ncell >= MIN_CELLS).sum(0),
                        "fraction_samples": frac_ok.round(3), "view": [c in VIEWS for c in ncell.columns]}).sort_values("fraction_samples", ascending=False)
summary.to_csv(MOFA_DIR / "view_selection.csv")
fig, ax = plt.subplots(figsize=(max(9, 0.3 * len(frac_ok)), 4))
ax.bar(frac_ok.index, frac_ok.values, color=[CTCOL.get(c, "#BEBEBE") for c in frac_ok.index], edgecolor="black", linewidth=0.3)
ax.axhline(MIN_SAMPLE_FRAC, color="#E3001A", ls="--"); ax.set_ylabel(f"fraction of samples with >= {MIN_CELLS} cells")
ax.tick_params(axis="x", rotation=80, labelsize=7); ax.set_title(f"{len(VIEWS)} cell types become MOFA views", loc="left")
fig_show(fig, "mofa_view_selection", f"Fraction of samples in which a cell type has a pseudobulk profile (>= {MIN_CELLS} cells); dashed: view threshold {MIN_SAMPLE_FRAC} ({NOTE}).", dpi=120)
table_show(summary.reset_index(names=CT), "mofa_view_selection", f"Cell types, cells, samples with a profile and view selection ({NOTE}).")
assert len(VIEWS) >= 2, "fewer than 2 views - lower min_cells / min_sample_frac in the design file"

# %% [markdown]
# ### Background marker genes (edgeR, all cell types)

# %%
pb_all = dc.pp.pseudobulk(adata, sample_col=SK, groups_col=CT, mode="sum")
dc.pp.filter_samples(pb_all, min_cells=MIN_CELLS, min_counts=MIN_COUNTS, inplace=True)
pb_counts = pd.DataFrame(pb_all.X.toarray() if hasattr(pb_all.X, "toarray") else pb_all.X, index=pb_all.obs_names, columns=pb_all.var_names)
pb_counts = pb_counts.loc[:, pb_counts.sum(0) > 0]
PB_COUNTS_CSV, PB_META_CSV, MARKER_CSV = str(MOFA_DIR / "pseudobulk_all_counts.csv.gz"), str(MOFA_DIR / "pseudobulk_all_meta.csv"), str(MOFA_DIR / "celltype_markers_edgeR.csv")
pb_counts.T.to_csv(PB_COUNTS_CSV); pb_all.obs[[SK, CT]].rename(columns={SK: "sampleName", CT: "clusterName"}).to_csv(PB_META_CSV)
print(pb_counts.shape, "profiles x genes")

# %%
%%R -i PB_COUNTS_CSV -i PB_META_CSV -i MARKER_CSV -i MARKER_FDR -i MARKER_LFC -i MARKER_METHOD
suppressPackageStartupMessages({ library(edgeR); library(limma) })
cnt <- as.matrix(read.csv(PB_COUNTS_CSV, row.names = 1, check.names = FALSE)); meta <- read.csv(PB_META_CSV, row.names = 1, check.names = FALSE)
meta <- meta[colnames(cnt), ]; ct <- factor(make.names(meta$clusterName)); smp <- factor(meta$sampleName)
y <- DGEList(cnt, group = ct); keep <- filterByExpr(y, group = ct); y <- y[keep, , keep.lib.sizes = FALSE]; y <- calcNormFactors(y, method = "TMM")
design <- model.matrix(~ 0 + ct + smp); colnames(design) <- sub("^ct", "", colnames(design))
## marker_method voom (default; fast for ~1,000 profiles x ~110 coefficients) or edgeR QL (template; hours at this size)
lv <- levels(ct); res <- list(); t0 <- Sys.time()
if (MARKER_METHOD == "edgeR") { y <- estimateDisp(y, design); fit <- glmQLFit(y, design, robust = TRUE)
} else { fit <- lmFit(voom(y, design), design) }   # voom: eBayes runs after contrasts.fit, per contrast
for (k in lv) {
  w <- setNames(rep(-1 / (length(lv) - 1), length(lv)), lv); w[k] <- 1; con <- c(w, rep(0, ncol(design) - length(lv)))
  tt <- if (MARKER_METHOD == "edgeR") topTags(glmQLFTest(fit, contrast = con), n = Inf)$table else {
    x <- topTable(eBayes(contrasts.fit(fit, matrix(con, ncol = 1, dimnames = list(colnames(design), k))), robust = TRUE), coef = 1, number = Inf, sort.by = "none")
    data.frame(logFC = x$logFC, logCPM = x$AveExpr, F = x$t^2, PValue = x$P.Value, FDR = x$adj.P.Val, row.names = rownames(x)) }
  tt$gene <- rownames(tt); tt$clusterName <- unique(meta$clusterName[make.names(meta$clusterName) == k]); res[[k]] <- tt
}
res <- do.call(rbind, res); res$marker <- res$FDR < MARKER_FDR & res$logFC > MARKER_LFC
write.csv(res, MARKER_CSV, row.names = FALSE)
cat(MARKER_METHOD, sprintf("%.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))), "| genes tested:", nrow(y), "| median markers per cell type:", median(tapply(res$marker, res$clusterName, sum)), "\n")

# %%
mk = pd.read_csv(MARKER_CSV); markers = mk[mk.marker].groupby("clusterName").gene.apply(list).to_dict()
print({k: len(v) for k, v in markers.items()})

# %% [markdown]
# ## Cell-type views, masking, normalisation and HVGs

# %%
mdata = li.multi.adata_to_views(adata[adata.obs[CT].isin(VIEWS)], groupby=CT, sample_key=SK, obs_keys=None, view_sep=VIEW_SEP,
                                keep_stats=True, verbose=False, psbulk_kwargs=dict(mode="sum"),
                                filter_samples_kwargs=dict(min_cells=MIN_CELLS, min_counts=MIN_COUNTS),
                                filter_by_expr_kwargs=dict(min_count=FBE["min_count"], min_total_count=FBE["min_total_count"],
                                                           large_n=FBE["large_n"], min_prop=FBE["min_prop"]))
del adata
mask_rows = []
for v in list(mdata.mod.keys()):
    a = mdata.mod[v]; X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
    logcpm = np.log2(X / X.sum(1, keepdims=True) * 1e6 + 1)
    top = mk[(mk.clusterName == v) & mk.marker].sort_values("logFC", ascending=False).gene
    feats = [f"{v}{VIEW_SEP}{g}" for g in top if f"{v}{VIEW_SEP}{g}" in a.var_names][:IDENTITY_TOP]
    if not feats:
        continue
    score = logcpm[:, a.var_names.get_indexer(feats)].mean(1); med = np.median(score); mad = 1.4826 * np.median(np.abs(score - med)) or 1.0
    z = (score - med) / mad
    mask_rows += [dict(view=v, sample=s_, identity_score=sc_, robust_z=z_, n_markers=len(feats), masked=z_ < IDENTITY_Z) for s_, sc_, z_ in zip(a.obs_names, score, z)]
    if (z < IDENTITY_Z).any(): mdata.mod[v] = a[z >= IDENTITY_Z].copy()
mdata.update(); mask_tab = pd.DataFrame(mask_rows); mask_tab.to_csv(MOFA_DIR / "identity_score_masking.csv", index=False)
print("masked profiles:", int(mask_tab.masked.sum()) if len(mask_tab) else 0)

def tmm_factors(counts, logratio_trim=0.3, sum_trim=0.05, a_cutoff=-1e10):
    """edgeR calcNormFactors(method = 'TMM'); counts = samples x genes. Factors with geometric mean 1 (template 690)."""
    X = np.asarray(counts, dtype=float).T; lib = X.sum(0)
    f75 = np.array([np.quantile(X[:, j] / lib[j], 0.75) for j in range(X.shape[1])]); ref = int(np.argmin(np.abs(f75 - f75.mean())))
    def one(obs, refc, nO, nR):
        with np.errstate(divide="ignore", invalid="ignore"):
            logR = np.log2((obs / nO) / (refc / nR)); absE = (np.log2(obs / nO) + np.log2(refc / nR)) / 2
            v = (nO - obs) / nO / obs + (nR - refc) / nR / refc
        fin = np.isfinite(logR) & np.isfinite(absE) & (absE > a_cutoff); logR, absE, v = logR[fin], absE[fin], v[fin]
        if len(logR) == 0 or np.max(np.abs(logR)) < 1e-6: return 1.0
        n = len(logR); loL, hiL = np.floor(n * logratio_trim) + 1, n + 1 - (np.floor(n * logratio_trim) + 1)
        loS, hiS = np.floor(n * sum_trim) + 1, n + 1 - (np.floor(n * sum_trim) + 1)
        rl, ra = pd.Series(logR).rank().values, pd.Series(absE).rank().values
        k = (rl >= loL) & (rl <= hiL) & (ra >= loS) & (ra <= hiS)
        return 2 ** (np.nansum(logR[k] / v[k]) / np.nansum(1 / v[k]))
    nf = np.array([one(X[:, j], X[:, ref], lib[j], lib[ref]) for j in range(X.shape[1])]); return nf / np.exp(np.mean(np.log(nf)))

def hvg_bio(logx):
    m, v = logx.mean(0), logx.var(0, ddof=1); trend = lowess(v, m, frac=0.3, return_sorted=False)
    return pd.DataFrame({"mean": m, "total": v, "tech": trend, "bio": v - trend})

hvg_stats = []
for view, a in mdata.mod.items():
    X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X); a.layers["counts"] = X.copy()
    nf = tmm_factors(X); a.obs["tmm_norm_factor"] = nf; a.X = np.log2(X / (X.sum(1) * nf)[:, None] * 1e6 + 1)
    st = hvg_bio(a.X); st.index = a.var_names; a.var = a.var.join(st); a.var["highly_variable"] = a.var["bio"] > 0
    a.var["gene"] = a.var_names.str.split(VIEW_SEP, n=1).str[1]
    hvg_stats.append(dict(view=view, samples=a.n_obs, genes=a.n_vars, hvg=int(a.var.highly_variable.sum())))
mdata.update()
li.multi.filter_view_markers(mdata, markers, view_sep=VIEW_SEP, var_column="highly_variable", inplace=True)
hvg_tab = pd.DataFrame(hvg_stats).set_index("view")
hvg_tab["hvg_after_background_filter"] = pd.Series({k: int(v.var.highly_variable.sum()) for k, v in mdata.mod.items()})
hvg_tab["removed_background_markers"] = hvg_tab.hvg - hvg_tab.hvg_after_background_filter
hvg_tab.to_csv(MOFA_DIR / "view_genes_hvg.csv")
table_show(hvg_tab.reset_index(), "mofa_view_genes_hvg", f"Samples, genes and HVGs per view, before and after removal of other cell types' marker genes ({NOTE}).")
if len(mask_tab): table_show(mask_tab.round(3), "mofa_identity_masking", f"Cell-type identity score per view and sample; profiles with robust z < {IDENTITY_Z} are masked ({NOTE}).")

# %% [markdown]
# ## Composition view and MOFA fit

# %%
prop = (ncell + 0.5).div((ncell + 0.5).sum(1), axis=0); clr = np.log(prop).sub(np.log(prop).mean(1), axis=0)
comp = ad.AnnData(clr.values.astype(float), obs=pd.DataFrame(index=clr.index), var=pd.DataFrame(index=["composition" + VIEW_SEP + c for c in clr.columns]))
comp.var["highly_variable"] = True; comp.var["gene"] = clr.columns.values
views = {k: mdata.mod[k] for k in mdata.mod}; views["composition"] = comp
mdata = md.MuData(views); mdata.obs = mdata.obs.join(covs, how="left")
assert mdata.obs["meta_Diagnosis"].notna().all()
MOFA_HDF5 = MOFA_DIR / f"mofacell_model_K{N_FACTORS}.hdf5"
fit_kw = dict(use_obs="union", use_var="highly_variable", likelihoods="gaussian", n_factors=N_FACTORS, spikeslab_weights=False,
              ard_weights=True, ard_factors=True, scale_views=False, convergence_mode="slow", n_iterations=5000, verbose=False, quiet=True)
mu.tl.mofa(mdata, seed=SEED, outfile=str(MOFA_HDF5), save_data=True, **fit_kw)
print(mdata)

# %%
SEED_DIR = MOFA_DIR / "seed_runs"; SEED_DIR.mkdir(exist_ok=True)
Z0 = pd.DataFrame(mdata.obsm["X_mofa"], index=mdata.obs_names, columns=[f"Factor{i + 1}" for i in range(mdata.obsm["X_mofa"].shape[1])])
stab = {}
for k in range(1, N_SEEDS + 1):
    m2 = mdata.copy(); mu.tl.mofa(m2, seed=SEED + k, outfile=str(SEED_DIR / f"mofacell_seed{SEED + k}.hdf5"), **fit_kw)
    Zk = pd.DataFrame(m2.obsm["X_mofa"], index=m2.obs_names).loc[Z0.index]
    r = np.abs(np.corrcoef(Z0.T.values, Zk.T.values)[:Z0.shape[1], Z0.shape[1]:]); stab[f"seed{SEED + k}"] = r.max(1)
stab = pd.DataFrame(stab, index=Z0.columns).round(3); stab["min_abs_r"] = stab.min(1); stab.to_csv(MOFA_DIR / "factor_seed_stability.csv")
with h5py.File(MOFA_HDF5, "r") as f:
    vnames = [x.decode() if isinstance(x, bytes) else x for x in f["views/views"][()]]; grp = list(f["variance_explained/r2_per_factor"].keys())[0]
    r2 = pd.DataFrame(f[f"variance_explained/r2_per_factor/{grp}"][()], index=vnames); r2_tot = pd.Series(f[f"variance_explained/r2_total/{grp}"][()], index=vnames)
if r2.values.max() <= 1: r2, r2_tot = r2 * 100, r2_tot * 100
r2.columns = Z0.columns; r2.to_csv(MOFA_DIR / "r2_per_view_factor.csv"); r2_tot.rename("r2_total").to_csv(MOFA_DIR / "r2_total_per_view.csv")
show(pd.DataFrame({"R2 summed over views (%)": r2.sum(0).round(2)}).T.to_markdown())
table_show(stab.reset_index(names="factor"), "mofa_seed_stability", f"Stability of each factor over {N_SEEDS} further seeds: maximum |Pearson r| of the sample scores with any factor of the refit ({NOTE}).")
mdata.uns["mofacell_params"] = {k: (v if not isinstance(v, dict) else str(v)) for k, v in P.items() if not isinstance(v, list)}
mdata.uns["clusterColor"] = {k: CTCOL.get(k, "#707173") for k in mdata.mod}
for c in mdata.obs.columns:
    if mdata.obs[c].dtype == object: mdata.obs[c] = mdata.obs[c].astype(str)
OUT_H5MU = MOFA_DIR / "mofacell_mdata.h5mu"; mdata.write(OUT_H5MU)
import hashlib; print("written:", OUT_H5MU.relative_to(ROOT), "| md5", hashlib.md5(OUT_H5MU.read_bytes()).hexdigest())
