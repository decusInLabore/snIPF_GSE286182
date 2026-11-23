# title: Disease axis per cell type
# %% [markdown]
# # A healthy-to-disease axis within each cell type
#
# For every cell type (`clusterName`) with at least 200 nuclei in the sketch, the nuclei are ordered from healthy to diseased with two independent scores:
#
# 1. **Expected grade from a classifier** (`disease_axis_clf`): multinomial logistic regression on per-cell-type principal components predicts P(Control / Mild / Intermediate / Advanced) for each nucleus; the score is the expected grade E[grade] = sum_g g x P(g) (0 = Control ... 3 = Advanced).
#    Probabilities are **out-of-fold**: 5-fold cross-validation **grouped by patient** (`meta_Subject`, stratified by grade), so no patient contributes to both the training and the test side of a prediction.
# 2. **Diffusion pseudotime** (`disease_axis_dpt`) on the per-cell-type kNN graph, rooted at the most control-like nucleus (highest out-of-fold P(Control)).
#
# **Why uncorrected expression**: the integration (scANVI) used the core as the batch, and cores differ in fibrosis grade, so batch correction partly removes the very signal sought; the batch-corrected latent space is *not* used for the axis.
# Instead, per cell type: the log-normalised **decontX counts** (ambient-corrected, library-size normalised to 10,000, log1p), 2,000 highly variable genes (Seurat flavour, computed within the cell type), scaling and 20 principal components.
# The combined `disease_axis` is the rank-normalised mean of both scores (0 = healthiest, 1 = most diseased within the cell type; used when the two scores agree, Spearman >= 0.2, otherwise the classifier score alone), `disease_axis_rank_in_celltype` the rank (1 = healthiest nucleus).
#
# **Caveats**: patient identity and core-specific effects remain in uncorrected expression; the grouped cross-validation protects the classifier against patient memorisation but not against a systematic difference between control and IPF patients in non-fibrotic features (e.g. age, sex, processing). Nucleus-level correlations treat nuclei as replicates; the table therefore also reports the correlation at the level of core medians. On the geosketch several cell types have few nuclei per core: scores are **provisional**.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Evaluate an ordering with held-out data: group the folds by the unit of replication (patient), report accuracy against chance and the correlation at the level of cores rather than nuclei.
# - Pseudotime needs a root and a justification: here the root is the most control-like nucleus from an independent supervised model; the agreement between the two scores is reported.
#
# Further reading: [Single-cell best practices: trajectory inference](https://www.sc-best-practices.org/trajectories/pseudotime.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("03_disease_axis_per_celltype.ipynb")
import matplotlib.pyplot as plt, seaborn as sns, scanpy as sc, anndata as ad, scipy.sparse as sp, warnings, time
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import balanced_accuracy_score, accuracy_score, roc_auc_score
from sklearn.preprocessing import StandardScaler
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
warnings.filterwarnings("ignore")
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
FP = design["fibrosis_progression"]; LEVELS = list(FP["grade_levels"]); GCOL = dict(FP["grade_colors"]); MIN_N = int(FP["min_nuclei_per_celltype"])
AP = FP["disease_axis_params"]; N_HVG, N_PCS = int(AP["n_hvg"]), int(AP["n_pcs"])
assert "fibrosis_grade" in adata.obs, "run chapter 01_fibrosis_grades first"
obs = adata.obs; cl_pal = dict(zip(obs.clusterName.cat.categories, adata.uns["clusterName_colors"]))
counts_ct = obs.clusterName.value_counts(); scored = [c for c in counts_ct.index if counts_ct[c] >= MIN_N]
print(f"{len(scored)} of {len(counts_ct)} cell types have >= {MIN_N} nuclei in the sketch; layers: {list(adata.layers)}")
cmap_div = LinearSegmentedColormap.from_list("crick_div", HEATMAP_DIVERGING)
AXDIR = V2WORK / "disease_axis" / ("geosketch" if use_gs else "full"); AXDIR.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## Scoring each cell type

# %%
def rank01(v):
    v = np.asarray(v, float); r = stats.rankdata(v); return (r - 1) / max(len(v) - 1, 1)

def score_celltype(ct_name, seed=0):
    idx = np.where(obs.clusterName.values == ct_name)[0]
    o = obs.iloc[idx]
    X = adata.layers["decontX_counts"][idx]
    a = ad.AnnData(X=X.tocsr().astype(np.float32) if sp.issparse(X) else np.asarray(X, np.float32), obs=pd.DataFrame(index=o.index), var=pd.DataFrame(index=adata.var_names))
    sc.pp.filter_genes(a, min_cells=5)
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=min(N_HVG, a.n_vars - 1), flavor="seurat")
    b = a[:, a.var.highly_variable].copy(); sc.pp.scale(b, max_value=10)
    npc = int(min(N_PCS, b.n_obs - 1, b.n_vars - 1)); sc.tl.pca(b, n_comps=npc, random_state=seed)
    Z = StandardScaler().fit_transform(b.obsm["X_pca"])
    g = o.fibrosis_grade.cat.codes.values.astype(int); subj = o.meta_Subject.astype(str).values
    info = dict(celltype=ct_name, n_nuclei=len(idx), n_cores=o.sampleName.nunique(), n_patients=len(set(subj)),
                **{f"n_{l}": int((g == i).sum()) for i, l in enumerate(LEVELS)})
    kept = [i for i in range(4) if (g == i).sum() >= 10]
    info["classes_used"] = "+".join(LEVELS[i] for i in kept)
    if 0 not in kept or len(kept) < 2 or len(set(subj)) < 3:
        info["status"] = "skipped: needs >= 10 Control nuclei, >= 2 grades and >= 3 patients"; return info, None
    P = np.full((len(idx), 4), np.nan)
    nsp = int(min(5, len(set(subj)))); cv = StratifiedGroupKFold(n_splits=nsp, shuffle=True, random_state=seed)
    n_fail = 0
    for tr, te in cv.split(Z, g, subj):
        tr = tr[np.isin(g[tr], kept)]
        if len(set(g[tr])) < 2: n_fail += len(te); continue
        lr = LogisticRegression(C=0.1, class_weight="balanced", max_iter=3000).fit(Z[tr], g[tr])
        pr = lr.predict_proba(Z[te]); P[np.ix_(te, lr.classes_)] = pr
        miss = [c for c in range(4) if c not in lr.classes_]; P[np.ix_(te, miss)] = 0.0
    ok = ~np.isnan(P[:, 0])
    P = np.nan_to_num(P, nan=0.0); E = P @ np.arange(4)
    pred = P.argmax(1); m = np.isin(g, kept) & ok
    info.update(status="ok", n_pcs=npc, cv_folds=nsp, cv_folds_failed_nuclei=int(n_fail), chance_balanced_accuracy=1 / len(kept),
                cv_accuracy=accuracy_score(g[m], pred[m]), cv_balanced_accuracy=balanced_accuracy_score(g[m], pred[m]),
                spearman_clf_vs_grade=stats.spearmanr(E[ok], g[ok])[0])
    # control-vs-IPF is confounded with patient group; the within-IPF ordering (Mild < Intermediate < Advanced) is the stricter test
    if (g[ok] > 0).any() and (g[ok] == 0).any(): info["auc_control_vs_ipf"] = roc_auc_score(g[ok] > 0, 1 - P[ok, 0])
    Pi = P[:, 1:]; si = Pi.sum(1); Ei = np.where(si > 0, (Pi @ np.array([1, 2, 3])) / np.where(si > 0, si, 1), np.nan); ip = ok & (g > 0) & np.isfinite(Ei)
    if ip.sum() > 30 and len(set(g[ip])) > 1: info["within_IPF_spearman_nuclei"] = stats.spearmanr(Ei[ip], g[ip])[0]
    # diffusion pseudotime rooted at the most control-like nucleus
    sc.pp.neighbors(b, n_neighbors=int(min(15, b.n_obs - 2)), use_rep="X_pca", n_pcs=npc, random_state=seed)
    sc.tl.diffmap(b, n_comps=int(min(15, b.n_obs - 2)))
    b.uns["iroot"] = int(np.argmax(P[:, 0])); sc.tl.dpt(b)
    dpt = b.obs["dpt_pseudotime"].values.astype(float); bad = ~np.isfinite(dpt)
    if bad.any(): dpt[bad] = np.nanmax(dpt[~bad]) if (~bad).any() else 0.0
    sc.tl.umap(b, min_dist=0.3, random_state=seed)
    r_cd = stats.spearmanr(E, dpt)[0]
    info.update(spearman_dpt_vs_grade=stats.spearmanr(dpt, g)[0], spearman_clf_vs_dpt=r_cd, n_dpt_nonfinite=int(bad.sum()))
    r_clf, r_dpt = rank01(E), rank01(dpt)
    if r_cd >= 0.2: axis = rank01(r_clf + r_dpt); basis = "clf + dpt"
    else: axis = r_clf.copy(); basis = "clf only (dpt disagrees)"
    info["axis_basis"] = basis
    # core-level check: median score per core vs the continuous fibrosis score of the core
    cd = pd.DataFrame({"core": o.sampleName.astype(str).values, "ax": axis, "fs": o.fibrosis_score.values, "gi": g}).groupby("core").agg(ax=("ax", "median"), fs=("fs", "first"), gi=("gi", "first"), n=("ax", "size"))
    cd = cd[cd.n >= 5]
    if len(cd) >= 6:
        rr, pp = stats.spearmanr(cd.ax, cd.fs); info.update(core_level_spearman_axis_vs_fibrosis=rr, core_level_p=pp, n_cores_with_5plus_nuclei=len(cd))
        ci = cd[cd.gi > 0]
        if len(ci) >= 8 and ci.fs.nunique() > 3:
            ri, pi = stats.spearmanr(ci.ax, ci.fs); info.update(within_IPF_core_level_rho=ri, within_IPF_core_level_p=pi, n_IPF_cores_with_5plus_nuclei=len(ci))
    # genes along the axis (uncorrected lognorm), expressed in >= 10% of nuclei
    Xl = a.X.tocsc() if sp.issparse(a.X) else sp.csc_matrix(a.X)
    det = np.asarray((Xl > 0).mean(0)).ravel() >= 0.10
    gi = np.where(det)[0]; D = Xl[:, gi].toarray()
    Rk = stats.rankdata(D, axis=0); ra = stats.rankdata(axis)
    Rk = (Rk - Rk.mean(0)) / (Rk.std(0) + 1e-12); rz = (ra - ra.mean()) / ra.std(); rho = (Rk * rz[:, None]).mean(0)
    genes = pd.DataFrame({"celltype": ct_name, "gene": a.var_names[gi], "spearman_with_axis": rho, "pct_nuclei": np.asarray((Xl[:, gi] > 0).mean(0)).ravel() * 100}).sort_values("spearman_with_axis")
    # heatmap material: top genes, nuclei ordered by axis, <= 700 columns evenly spread over the ordering
    up = genes.tail(20).gene.tolist()[::-1]; dn = genes.head(20).gene.tolist()
    ordr = np.argsort(axis, kind="stable"); cols = ordr[np.unique(np.linspace(0, len(ordr) - 1, min(700, len(ordr))).astype(int))]
    gsel = up + dn; Hm = a[:, gsel].X; Hm = Hm.toarray() if sp.issparse(Hm) else np.asarray(Hm)
    Hm = Hm[cols].T; Hm = (Hm - Hm.mean(1, keepdims=True)) / (Hm.std(1, keepdims=True) + 1e-9)
    res = dict(index=idx, clf=E, dpt=dpt, axis=axis, P=P, umap=b.obsm["X_umap"], genes=genes, heat=Hm, heat_rows=gsel, heat_cols=cols, n_up=len(up))
    return info, res

t0 = time.time(); INFO, RES = [], {}
for i, c in enumerate(scored):
    t1 = time.time()
    try: inf, res = score_celltype(c)
    except Exception as e: inf, res = dict(celltype=c, n_nuclei=int(counts_ct[c]), status=f"error: {type(e).__name__}: {e}"), None
    INFO.append(inf)
    if res is not None: RES[c] = res
    print(f"[{i + 1}/{len(scored)}] {c}: {inf.get('status')} n={inf.get('n_nuclei')} balAcc={inf.get('cv_balanced_accuracy', float('nan')):.2f} "
          f"rho(clf,grade)={inf.get('spearman_clf_vs_grade', float('nan')):.2f} rho(clf,dpt)={inf.get('spearman_clf_vs_dpt', float('nan')):.2f} ({time.time() - t1:.0f}s)")
print(f"done in {(time.time() - t0) / 60:.1f} min; {len(RES)} cell types scored")

# %% [markdown]
# ## Quality of the ordering per cell type
#
# CV accuracy and balanced accuracy are compared with chance (1 / number of grades with >= 10 nuclei). `spearman_clf_vs_grade` is the nucleus-level rank correlation of the expected grade with the true grade of the nucleus's core; `core_level_spearman_axis_vs_fibrosis` correlates the per-core median of the combined axis with the continuous fibrosis score of the core (cores with >= 5 nuclei), a more honest measure because nuclei within a core are not independent.
# Control versus IPF is confounded with patient group (disease status differs between patients, whereas grade varies within IPF patients), so a high accuracy can reflect "IPF-ness" rather than fibrosis grade: the table therefore also gives the AUC for Control vs IPF, the Spearman correlation of the within-IPF grade score (Mild < Intermediate < Advanced; nuclei of IPF cores only) and the core-level correlation **within the IPF cores only** (`within_IPF_core_level_rho`).
# `axis_supported_overall` = balanced accuracy at least 0.05 above chance and a core-level correlation > 0.3 (p < 0.05); `axis_supported_within_IPF` = within-IPF core-level correlation > 0.3 (p < 0.05); `axis_supported` requires both. The axis of cell types that fail should not be interpreted as a fibrosis gradient.

# %%
Q = pd.DataFrame(INFO)
for c_ in ("cv_balanced_accuracy", "chance_balanced_accuracy", "core_level_spearman_axis_vs_fibrosis", "core_level_p", "within_IPF_core_level_rho", "within_IPF_core_level_p", "auc_control_vs_ipf", "within_IPF_spearman_nuclei"):
    if c_ not in Q: Q[c_] = np.nan
Q["axis_supported_overall"] = (Q.cv_balanced_accuracy > Q.chance_balanced_accuracy + 0.05) & (Q.core_level_spearman_axis_vs_fibrosis > 0.3) & (Q.core_level_p < 0.05)
Q["axis_supported_within_IPF"] = (Q.within_IPF_core_level_rho > 0.3) & (Q.within_IPF_core_level_p < 0.05)
Q["axis_supported"] = Q.axis_supported_overall & Q.axis_supported_within_IPF
Q.to_csv(AXDIR / "disease_axis_quality.csv", index=False)
show(rn_tables_init())
table_show(Q.sort_values("n_nuclei", ascending=False), "disease_axis_quality", f"Per cell type: nuclei, cores, patients and nuclei per grade, classifier accuracy (patient-grouped 5-fold CV) against chance, rank correlations of the classifier score and of the diffusion pseudotime with the grade, agreement between the two scores, the basis of the combined axis and the core-level correlation ({NOTE}). Provisional: few nuclei per core on the sketch.")
okQ = Q[Q.status == "ok"]
print(f"scored {len(okQ)}; axis supported in {int(Q.axis_supported.sum())}; median balanced accuracy {okQ.cv_balanced_accuracy.median():.2f} (median chance {okQ.chance_balanced_accuracy.median():.2f}); "
      f"median Control-vs-IPF AUC {okQ.auc_control_vs_ipf.median():.2f}; median within-IPF core-level rho {okQ.within_IPF_core_level_rho.median():.2f}; supported overall {int(Q.axis_supported_overall.sum())}, within IPF {int(Q.axis_supported_within_IPF.sum())}; "
      f"median rho(clf, grade) {okQ.spearman_clf_vs_grade.median():.2f}; median rho(clf, dpt) {okQ.spearman_clf_vs_dpt.median():.2f}; dpt disagrees (rho < 0.2): {int((okQ.axis_basis != 'clf + dpt').sum())}")
print(Q[Q.status != "ok"][["celltype", "n_nuclei", "status"]].to_string(index=False))

# %%
# write the new obs columns
n = adata.n_obs
for col in ("disease_axis_clf", "disease_axis_dpt", "disease_axis", "disease_axis_rank_in_celltype"): adata.obs[col] = np.nan
cl, dp, ax_, rk = [np.full(n, np.nan) for _ in range(4)]
for c, r in RES.items():
    ix = r["index"]; cl[ix] = r["clf"]; dp[ix] = rank01(r["dpt"]); ax_[ix] = r["axis"]; rk[ix] = stats.rankdata(r["axis"], method="ordinal")
adata.obs["disease_axis_clf"] = cl; adata.obs["disease_axis_dpt"] = dp; adata.obs["disease_axis"] = ax_; adata.obs["disease_axis_rank_in_celltype"] = rk
print(adata.obs[["disease_axis_clf", "disease_axis_dpt", "disease_axis", "disease_axis_rank_in_celltype"]].describe().round(3).loc[["count", "mean", "min", "max"]])
print("disease_axis_dpt = diffusion pseudotime rank-normalised within the cell type (0..1); disease_axis_clf = expected grade (0..3)")

# %% [markdown]
# ## Overview across cell types

# %%
d = adata.obs[adata.obs.disease_axis.notna()]
med = d.groupby(["clusterName", "fibrosis_grade"], observed=True).disease_axis.median().unstack().reindex(columns=LEVELS)
nn = d.groupby(["clusterName", "fibrosis_grade"], observed=True).size().unstack().reindex(columns=LEVELS).fillna(0)
med = med.where(nn >= 10)
sel = Q.set_index("celltype")
med["rho"] = sel.loc[med.index, "spearman_clf_vs_grade"]; med = med.sort_values("rho", ascending=False)
lab = [f"{c}{'' if sel.loc[c, 'axis_supported'] else ' (not supported)'}  [n = {int(sel.loc[c, 'n_nuclei'])}]" for c in med.index]
fig, (ax, axb) = plt.subplots(1, 2, figsize=(9.5, 0.3 * len(med) + 1.8), gridspec_kw=dict(width_ratios=[3, 1.6], wspace=0.05), sharey=True)
sns.heatmap(med[LEVELS], cmap="viridis", vmin=0, vmax=1, annot=True, fmt=".2f", annot_kws=dict(fontsize=6), linewidths=0.4, linecolor="white", cbar_kws=dict(label="median disease axis", shrink=0.4), ax=ax, yticklabels=lab)
ax.set_ylabel(""); ax.set_xlabel(""); ax.tick_params(labelsize=7); ax.set_title("Median disease axis per grade", loc="left", fontsize=10)
qq = sel.loc[med.index]
axb.barh(np.arange(len(med)) + 0.5, qq.cv_balanced_accuracy.fillna(0), color="#7DD2FF", height=0.7, label="balanced accuracy")
axb.scatter(qq.chance_balanced_accuracy, np.arange(len(med)) + 0.5, marker="|", color="black", s=60, label="chance", zorder=3)
axb.set_xlim(0, 1); axb.set_xlabel("CV balanced accuracy"); axb.legend(frameon=False, fontsize=6, loc="lower right"); axb.tick_params(left=False)
fig_show(fig, "disease_axis_overview", f"Median disease axis (0 = healthiest, 1 = most diseased within the cell type) per fibrosis grade for every scored cell type, cells with < 10 nuclei in a grade blank ({NOTE}); right: patient-grouped cross-validated balanced accuracy of the grade classifier against chance. Rows ordered by the rank correlation of the expected grade with the grade; '(not supported)' = axis_supported is false.")
table_show(med.reset_index().rename(columns={"rho": "spearman_clf_vs_grade"}), "disease_axis_median_per_grade", f"Median disease axis per cell type and fibrosis grade (>= 10 nuclei) ({NOTE}).")

# %%
fig, axes = plt.subplots(1, 3, figsize=(18, 5.6))
xy = adata.obsm["X_umap"]; sz = 1.6
for a_, (col, ttl, cm) in zip(axes, [("disease_axis", "Disease axis (scored cell types)", "viridis"), ("fibrosis_score", "Fibrosis score of the core", "viridis"), (None, "Fibrosis grade of the core", None)]):
    a_.scatter(xy[:, 0], xy[:, 1], s=0.4, c="#E5E5E5", linewidths=0, rasterized=True)
    if col == "disease_axis":
        m_ = adata.obs.disease_axis.notna().values; o_ = np.argsort(adata.obs.disease_axis.values[m_]); s_ = a_.scatter(xy[m_][o_, 0], xy[m_][o_, 1], c=adata.obs.disease_axis.values[m_][o_], s=sz, cmap=cm, vmin=0, vmax=1, linewidths=0, rasterized=True); plt.colorbar(s_, ax=a_, fraction=0.04)
    elif col:
        rp = np.random.default_rng(0).permutation(len(xy)); s_ = a_.scatter(xy[rp, 0], xy[rp, 1], c=adata.obs[col].values[rp], s=sz, cmap=cm, linewidths=0, rasterized=True); plt.colorbar(s_, ax=a_, fraction=0.04)
    else:
        rp = np.random.default_rng(0).permutation(len(xy)); a_.scatter(xy[rp, 0], xy[rp, 1], c=adata.obs.fibrosis_grade_color.values[rp], s=sz, linewidths=0, rasterized=True)
        a_.legend(handles=[Patch(color=GCOL[g], label=g) for g in LEVELS], frameon=False, fontsize=8, loc="lower left")
    a_.set_xticks([]); a_.set_yticks([]); a_.set_title(ttl, loc="left", fontsize=10)
fig_show(fig, "umap_global_disease_axis", f"Global UMAP (scANVI space, default X_umap) of all nuclei ({NOTE}) coloured by the per-cell-type disease axis (grey = cell types not scored), the continuous fibrosis score and the fibrosis grade of the core. The global embedding is batch-corrected and is shown for orientation only; the axis itself comes from uncorrected per-cell-type expression.", dpi=130)

# %% [markdown]
# ## Per cell type: UMAP, distribution by grade and ordered heatmaps
#
# Drop-down menus select the cell type. **UMAP panels** use a UMAP computed within the cell type on the *uncorrected* per-cell-type PCs: disease axis (combined), diffusion pseudotime and fibrosis grade.
# **Distribution panels**: ridge plot (kernel density of the disease axis per grade) and violin / box plots.
# **Heatmaps**: nuclei ordered from healthy (left) to diseased (right) by the disease axis (at most 700 nuclei, evenly spread over the ordering); rows = the 20 genes with the highest positive and the 20 with the most negative Spearman correlation with the axis among genes detected in >= 10% of the nuclei (row z-score; the genes were selected on the same nuclei, so the heatmap illustrates the axis and is not independent evidence). Column bars: fibrosis grade, core (sampleColor) and disease axis.

# %%
items_u = []
for c, r in RES.items():
    ix = r["index"]; o = obs.iloc[ix]; U = r["umap"]
    fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.1))
    s_ = axs[0].scatter(U[:, 0], U[:, 1], c=r["axis"], s=max(2, 4000 / len(ix)), cmap="viridis", vmin=0, vmax=1, linewidths=0, rasterized=True); plt.colorbar(s_, ax=axs[0], fraction=0.04)
    s_ = axs[1].scatter(U[:, 0], U[:, 1], c=rank01(r["dpt"]), s=max(2, 4000 / len(ix)), cmap="viridis", vmin=0, vmax=1, linewidths=0, rasterized=True); plt.colorbar(s_, ax=axs[1], fraction=0.04)
    rp = np.random.default_rng(0).permutation(len(ix)); axs[2].scatter(U[rp, 0], U[rp, 1], c=o.fibrosis_grade_color.values[rp], s=max(2, 4000 / len(ix)), linewidths=0, rasterized=True)
    axs[2].legend(handles=[Patch(color=GCOL[g], label=g) for g in LEVELS], frameon=False, fontsize=7, loc="best")
    for a_, tt in zip(axs, ["disease axis (combined)", "diffusion pseudotime (rank)", "fibrosis grade"]): a_.set_xticks([]); a_.set_yticks([]); a_.set_title(f"{c}: {tt}", loc="left", fontsize=9)
    base = f"umap_axis_{safe(c)}"; rn_save_fig(fig, base, dpi=100); plt.close(fig)
    items_u.append(dict(label=f"{c} (n = {len(ix):,})", base=base, text=f"{c}: UMAP within the cell type from uncorrected expression ({NOTE}); left disease axis, middle diffusion pseudotime (rank-normalised), right fibrosis grade."))
show(rn_dropdown_figures("axis_umaps", items_u, prompt="Cell type:"))

# %%
items_d = []
for c, r in RES.items():
    o = obs.iloc[r["index"]]; dd = pd.DataFrame({"axis": r["axis"], "grade": o.fibrosis_grade.astype(str).values})
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw=dict(width_ratios=[1.3, 1]))
    xs = np.linspace(0, 1, 200)
    for i, g in enumerate(LEVELS):
        v = dd.axis[dd.grade == g].values
        if len(v) < 5: continue
        kd = stats.gaussian_kde(v, bw_method=0.3)(xs); kd = kd / kd.max() * 0.9
        a1.fill_between(xs, i, i + kd, color=GCOL[g], alpha=0.85, lw=0.8, edgecolor="#333333"); a1.text(1.01, i + 0.1, f"{g} (n = {len(v)})", fontsize=7, transform=a1.get_yaxis_transform())
    a1.set_yticks([]); a1.set_xlim(0, 1); a1.set_xlabel("disease axis (0 healthy -> 1 diseased)"); a1.set_title(f"{c}: ridge plot by grade", loc="left", fontsize=9)
    sns.violinplot(data=dd, x="grade", y="axis", order=LEVELS, hue="grade", palette=GCOL, inner="box", cut=0, linewidth=0.6, ax=a2, legend=False)
    a2.set_xlabel(""); a2.set_ylabel("disease axis"); a2.tick_params(axis="x", labelsize=7, rotation=20); a2.set_title("violin / box by grade", loc="left", fontsize=9)
    base = f"axis_distribution_{safe(c)}"; rn_save_fig(fig, base, dpi=100); plt.close(fig)
    items_d.append(dict(label=f"{c} (n = {len(o):,})", base=base, text=f"{c}: distribution of the disease axis by fibrosis grade of the core ({NOTE})."))
show(rn_dropdown_figures("axis_distributions", items_d, prompt="Cell type:"))

# %%
def axis_heatmap(c, r):
    o = obs.iloc[r["index"]]; cols = r["heat_cols"]; Hm = np.clip(r["heat"], -2.5, 2.5); nu = r["n_up"]
    fig = plt.figure(figsize=(10.5, 7.2))
    gs = fig.add_gridspec(4, 2, height_ratios=[0.4, 0.4, 0.4, 14], width_ratios=[40, 1], hspace=0.04, wspace=0.03)
    gcol = list(o.fibrosis_grade_color.values[cols]); scol = list(o.sampleColor.values[cols])
    for k, (cc_, nm) in enumerate(((gcol, "grade"), (scol, "core"))):
        a_ = fig.add_subplot(gs[k, 0]); a_.imshow([[hex2rgb(x) for x in cc_]], aspect="auto", interpolation="nearest"); a_.set_xticks([]); a_.set_yticks([0]); a_.set_yticklabels([nm], fontsize=7)
    a_ = fig.add_subplot(gs[2, 0]); a_.imshow(r["axis"][cols][None, :], aspect="auto", cmap="viridis", vmin=0, vmax=1, interpolation="nearest"); a_.set_xticks([]); a_.set_yticks([0]); a_.set_yticklabels(["axis"], fontsize=7)
    a_ = fig.add_subplot(gs[3, 0]); im = a_.imshow(Hm, aspect="auto", cmap=cmap_div, vmin=-2.5, vmax=2.5, interpolation="nearest")
    a_.set_yticks(range(len(r["heat_rows"]))); a_.set_yticklabels(r["heat_rows"], fontsize=6); a_.set_xticks([])
    a_.axhline(nu - 0.5, color="black", lw=0.8); a_.set_xlabel(f"{len(cols)} of {len(o):,} nuclei ordered from healthy (left) to diseased (right)", fontsize=8)
    cax = fig.add_subplot(gs[3, 1]); plt.colorbar(im, cax=cax); cax.set_ylabel("row z", fontsize=7); cax.tick_params(labelsize=6)
    fig.legend(handles=[Patch(color=GCOL[g], label=g) for g in LEVELS], loc="upper right", ncol=4, frameon=False, fontsize=7)
    fig.suptitle(f"{c}: top genes along the disease axis (top block rises, bottom block falls with disease)", x=0.02, ha="left", fontsize=10, y=0.97)
    return fig
def hex2rgb(h): h = h.lstrip("#"); return tuple(int(h[i:i + 2], 16) / 255 for i in (0, 2, 4))
items_h = []
for c, r in RES.items():
    fig = axis_heatmap(c, r); base = f"axis_heatmap_{safe(c)}"; rn_save_fig(fig, base, dpi=100); plt.close(fig)
    items_h.append(dict(label=f"{c} (n = {len(r['index']):,})", base=base, text=f"{c}: expression of the 20 genes most positively and the 20 most negatively correlated with the disease axis (row z-score of log-normalised decontX counts), nuclei ordered from healthy to diseased ({NOTE}). Column bars: fibrosis grade, core (sampleColor), disease axis."))
show(rn_dropdown_figures("axis_heatmaps", items_h, prompt="Cell type:"))

# %% [markdown]
# ## Genes along the axis
#
# Spearman correlation (uncorrected log-normalised decontX expression, nucleus level) of every gene detected in >= 10% of the nuclei of a cell type with its disease axis. Nucleus-level correlations ignore the nesting of nuclei in cores and are used here only for ranking and display; formal testing of trends is done on pseudobulks in the next chapter.

# %%
G = pd.concat([r["genes"] for r in RES.values()]); G.to_csv(AXDIR / "disease_axis_gene_correlations.csv", index=False)
topg = pd.concat([pd.concat([r["genes"].tail(10).iloc[::-1].assign(direction="rises with disease"), r["genes"].head(10).assign(direction="falls with disease")]) for r in RES.values()])
table_show(topg[["celltype", "direction", "gene", "spearman_with_axis", "pct_nuclei"]].reset_index(drop=True), "disease_axis_top_genes", f"The 10 genes with the highest positive and the 10 with the most negative nucleus-level Spearman correlation with the disease axis, per cell type ({NOTE}); full table with all genes: workdir disease_axis_gene_correlations.csv.")

# %% [markdown]
# ## Save to the geosketch object

# %%
adata.uns["disease_axis_params"] = json.dumps(dict(AP, min_nuclei=MIN_N, scored=list(RES), supported=[c for c in Q[Q.axis_supported].celltype]))
sec = json.loads(adata.uns.get("sections_run", "[]")); adata.uns["sections_run"] = json.dumps(sec + ["02fp_03_disease_axis_per_celltype"])
check_conventions(adata)
save_latest(adata, design, ROOT, "geosketch" if use_gs else "full", "02_fibrosis_progression/03_disease_axis_per_celltype.ipynb")
