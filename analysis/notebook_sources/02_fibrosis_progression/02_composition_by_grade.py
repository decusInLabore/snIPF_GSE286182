# title: Cell-type composition along fibrosis
# %% [markdown]
# # Cell-type composition along the fibrosis gradient
#
# Per lung core, the proportion of every cell type (`clusterName`, manuscript cell types) is computed (i) among all nuclei of the core and (ii) within its lineage (`cta_author_lineage`: Epithelial, Endothelial, Immune, Stromal).
# Cores are shown as stacked bars ordered Control -> Advanced (and by surface density), every cell type is regressed on surface density (ordinary least squares on the proportion, as in Fig. 1F of Adams, Schupp et al., bioRxiv 2025) with Benjamini-Hochberg FDR, and
# Spearman correlations with the fibrosis score and the ordinal grade are shown as heatmaps.
#
# **Sketch caveat**: the geometric sketch over-samples rare states, so proportions per core on the 50,000-nucleus sketch are *distorted* compositions (rare types up-weighted, abundant types down-weighted) and the number of nuclei per core is not the original one.
# The trends are therefore indicative. As a read-only check, the same regression is repeated at the end of the chapter with per-core proportions from the **obs table of the full object** (no expression data read, nothing written).

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Proportions are compositional: a rise of one type lowers the others. Formal differential-abundance testing (scCODA / sccomp / Milo) belongs on the full data; the regressions here are descriptive trend tests.
# - Cores are nested in patients (19 patients, 54 cores). The table reports the plain OLS p-value and a patient-clustered robust p-value; FDR is computed for both.
#
# Further reading: [Single-cell best practices: compositional analysis](https://www.sc-best-practices.org/conditions/differential_abundance.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("02_composition_by_grade.ipynb")
import matplotlib.pyplot as plt, seaborn as sns, statsmodels.api as sm_api
from scipy import stats
from statsmodels.stats.multitest import multipletests
from matplotlib.colors import LinearSegmentedColormap
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
FP = design["fibrosis_progression"]; LEVELS = list(FP["grade_levels"]); GCOL = dict(FP["grade_colors"])
obs = adata.obs[["sampleName", "clusterName", "cta_author_lineage", "fibrosis_grade", "fibrosis_score", "meta_SurfaceDensity", "meta_Subject"]].copy()
obs["sampleName"] = obs.sampleName.astype(str); obs["clusterName"] = obs.clusterName.astype(str)
core = (obs.groupby("sampleName", observed=True).agg(SD=("meta_SurfaceDensity", "first"), grade=("fibrosis_grade", "first"),
        score=("fibrosis_score", "first"), subject=("meta_Subject", "first"), n_nuclei=("clusterName", "size")))
core["SD"] = core.SD.astype(float); core["grade"] = pd.Categorical(core.grade.astype(str), LEVELS, ordered=True); core["grade_i"] = core["grade"].cat.codes.astype(int)
cp = pd.read_csv(DESIGN_YAML.parent / "sample.name.and.group.colors.csv").set_index("sampleName")
core["sampleColor"] = cp.sampleColor.reindex(core.index).values
cl_col = obs.groupby("clusterName", observed=True).size().index
cl_pal = dict(zip(adata.obs.clusterName.cat.categories, adata.uns["clusterName_colors"]))
lineage_of = obs.groupby("clusterName")["cta_author_lineage"].agg(lambda s: s.astype(str).value_counts().index[0])
print(core.groupby("grade", observed=True).size().to_dict(), "| lineage of types:", lineage_of.value_counts().to_dict())

# %% [markdown]
# ## Per-core proportions

# %%
ct = pd.crosstab(obs.sampleName, obs.clusterName).reindex(core.index)
overall = ct.div(ct.sum(1), axis=0) * 100
lin_tot = pd.DataFrame({l: ct[lineage_of.index[lineage_of == l]].sum(1) for l in lineage_of.unique()})
inlin = pd.DataFrame({c: ct[c] / lin_tot[lineage_of[c]].replace(0, np.nan) * 100 for c in ct.columns})
order_grade = core.sort_values(["grade_i", "SD"], ascending=[True, False]).index
order_sd = core.sort_values("SD", ascending=False).index
show(rn_tables_init())
table_show(ct.join(core[["grade", "SD"]]).reset_index(), "nuclei_per_core_and_celltype", f"Nuclei per core (rows) and cell type ({NOTE}).")
table_show(overall.round(3).join(core[["grade", "SD"]]).reset_index(), "proportion_overall_per_core", f"Percent of the nuclei of each core that belong to each cell type ({NOTE}; sketch-distorted composition).")
table_show(inlin.round(3).join(core[["grade", "SD"]]).reset_index(), "proportion_in_lineage_per_core", f"Percent of the nuclei of the cell type's lineage within each core ({NOTE}; sketch-distorted composition).")

# %% [markdown]
# ## Stacked bars ordered Control -> Advanced and by surface density

# %%
def stacked(prop, order, title, lineage=None):
    cols = [c for c in prop.columns if lineage is None or lineage_of[c] == lineage]
    d = prop.loc[order, cols]; d = d.div(d.sum(1), axis=0) * 100 if lineage is not None else d
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(max(11, 0.26 * len(d)), 5.6), sharex=True, gridspec_kw=dict(height_ratios=[22, 1], hspace=0.03))
    bottom = np.zeros(len(d)); xs = np.arange(len(d))
    for c in d.columns:
        ax.bar(xs, d[c].fillna(0).values, bottom=bottom, color=cl_pal[c], width=0.92, edgecolor="none", label=c); bottom += d[c].fillna(0).values
    ax.set_ylabel("% of nuclei" + (f" within {lineage}" if lineage else "")); ax.set_xlim(-0.6, len(d) - 0.4); ax.set_ylim(0, 100)
    ax.legend(frameon=False, bbox_to_anchor=(1.01, 0.5), loc="center left", fontsize=6, ncol=2 if len(cols) > 20 else 1); ax.set_title(title, loc="left")
    ax.tick_params(axis="x", bottom=False, labelbottom=False)
    ax2.bar(xs, 1, color=[GCOL[g] for g in core.loc[order, "grade"]], width=0.92); ax2.set_yticks([]); ax2.set_ylim(0, 1)
    ax2.set_xticks(xs); ax2.set_xticklabels([f"{s} ({core.SD[s]:.4f})" for s in order], rotation=90, fontsize=5.5)
    for sp in ("top", "right", "left"): ax2.spines[sp].set_visible(False)
    from matplotlib.patches import Patch
    ax2.legend(handles=[Patch(color=GCOL[g], label=g) for g in LEVELS], frameon=False, ncol=4, bbox_to_anchor=(1.01, -3), loc="upper left", fontsize=7)
    return fig
items = []
for nm, pr, lin in [("all cell types", overall, None)] + [(f"{l} lineage", inlin, l) for l in sorted(lineage_of.unique())]:
    for on, od in (("grade, then surface density", order_grade), ("surface density", order_sd)):
        base = f"stacked_{safe(nm)}_by_{safe(on.split(',')[0])}"
        fig = stacked(pr, od, f"Composition of {nm}; cores ordered by {on}", lin); rn_save_fig(fig, base, dpi=110); plt.close(fig)
        items.append(dict(label=f"{nm} | by {on}", base=base, text=f"Stacked bars of the proportion of nuclei per core ({'percent of the lineage' if lin else 'percent of all nuclei'}; {NOTE}); the bar under the plot is the fibrosis grade of the core. Cores are ordered by {on} (left = healthiest)."))
show(rn_dropdown_figures("composition_bars", items, prompt="Composition:"))

# %% [markdown]
# ## Regression of proportion on surface density (analogue of bioRxiv Fig. 1F)
#
# For every cell type with at least 50 nuclei in the sketch and nuclei in at least 10 cores: proportion (percent) ~ surface density (OLS, slope per 0.001 surface-density units; negative slope = more abundant in fibrotic cores),
# plus Spearman correlation with the fibrosis score and the ordinal grade (0..3). p-values: plain OLS, and a patient-clustered robust OLS; Benjamini-Hochberg FDR across the tested cell types, separately for overall and within-lineage proportions.

# %%
def trend_table(prop, label, min_nuclei=50, min_cores=10, cnt=ct, c=core):
    out = []
    for t in prop.columns:
        y = prop[t]; ok = y.notna()
        if cnt[t].sum() < min_nuclei or (cnt[t] > 0).sum() < min_cores or ok.sum() < min_cores: continue
        x = c.SD[ok] * 1000; yy = y[ok]
        X = sm_api.add_constant(x.values)
        f = sm_api.OLS(yy.values, X).fit()
        try: fc = sm_api.OLS(yy.values, X).fit(cov_type="cluster", cov_kwds=dict(groups=pd.factorize(c.subject[ok])[0]))
        except Exception: fc = f
        r_s, p_s = stats.spearmanr(c.score[ok], yy); r_g, p_g = stats.spearmanr(c.grade_i[ok], yy)
        out.append(dict(celltype=t, lineage=lineage_of[t], measure=label, n_cores=int(ok.sum()), n_nuclei=int(cnt[t].sum()), mean_pct=yy.mean(),
                        slope_per_0p001_SD=f.params[1], R2=f.rsquared, p_ols=f.pvalues[1], p_cluster_robust=fc.pvalues[1],
                        spearman_vs_fibrosis_score=r_s, p_spearman=p_s, spearman_vs_grade=r_g, p_spearman_grade=p_g))
    d = pd.DataFrame(out)
    if len(d):
        for pc, fc_ in (("p_ols", "FDR"), ("p_cluster_robust", "FDR_cluster_robust"), ("p_spearman", "FDR_spearman"), ("p_spearman_grade", "FDR_spearman_grade")):
            d[fc_] = multipletests(d[pc].fillna(1), method="fdr_bh")[1]
        d["direction_with_fibrosis"] = np.where(d.slope_per_0p001_SD < 0, "more in fibrotic cores", "less in fibrotic cores")
    return d.sort_values("p_ols").reset_index(drop=True)
T_all = trend_table(overall, "overall (% of all nuclei)"); T_lin = trend_table(inlin, "within lineage (% of lineage)")
T = pd.concat([T_all, T_lin]); T.to_csv(V2WORK / "composition_trend_tests.csv", index=False)
print(f"tested: {len(T_all)} types overall, {len(T_lin)} within lineage; FDR < 0.05: overall {(T_all.FDR < 0.05).sum()}, within lineage {(T_lin.FDR < 0.05).sum()}; "
      f"patient-clustered FDR < 0.05: {(T_all.FDR_cluster_robust < 0.05).sum()} / {(T_lin.FDR_cluster_robust < 0.05).sum()}")
table_show(T_all, "composition_regression_overall", f"Regression of the percentage of all nuclei in a core on surface density, per cell type ({NOTE}). Slope per 0.001 surface-density units (negative = more abundant with more fibrosis); OLS p-value, patient-clustered p-value and Benjamini-Hochberg FDR.")
table_show(T_lin, "composition_regression_in_lineage", f"Regression of the percentage of the lineage's nuclei on surface density, per cell type ({NOTE}); columns as in the previous table.")
print(T_all.head(10)[["celltype", "slope_per_0p001_SD", "R2", "p_ols", "FDR", "FDR_cluster_robust", "spearman_vs_fibrosis_score"]].round(4).to_string(index=False))

# %% [markdown]
# ## Trend plots

# %%
def trend_panels(prop, tt, names, ncol=4, ylab="% of nuclei"):
    n = len(names); nr = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nr, ncol, figsize=(3.2 * ncol, 2.9 * nr), squeeze=False)
    for ax, t in zip(axes.ravel(), names):
        d = pd.DataFrame({"SD": core.SD, "y": prop[t], "g": core.grade.astype(str)}).dropna()
        ax.scatter(d.SD, d.y, c=[GCOL[g] for g in d.g], s=22, edgecolor="#333333", linewidth=0.3, zorder=3)
        if len(d) > 3:
            sns.regplot(data=d, x="SD", y="y", scatter=False, ax=ax, color="#333333", line_kws=dict(lw=1.2), ci=95)
        r = tt[tt.celltype == t]
        sub = f"slope {r.slope_per_0p001_SD.iloc[0]:+.3g}, FDR {r.FDR.iloc[0]:.2g}" if len(r) else "not tested"
        ax.set_title(f"{t}\n{sub}", loc="left", fontsize=8); ax.set_xlabel("surface density", fontsize=7); ax.set_ylabel(ylab, fontsize=7); ax.tick_params(labelsize=6)
        ax.invert_xaxis()
    for ax in axes.ravel()[n:]: ax.axis("off")
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([0], [0], marker="o", ls="", color=GCOL[g], markeredgecolor="#333", label=g) for g in LEVELS], loc="upper right", frameon=False, ncol=4, fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.97)); return fig
epi_core = [t for t in ("ATII", "ATI", "AlvIntermediate", "AberrantBasaloid", "Basal", "Secretory", "SecretorySFTPB", "Ciliated") if t in overall.columns]
sets = [("top 12 by p-value (overall)", overall, T_all, list(T_all.sort_values("p_ols").celltype[:12]), "% of nuclei"),
        ("epithelial types of Fig. 1F (overall)", overall, T_all, epi_core, "% of nuclei"),
        ("top 12 by p-value (within lineage)", inlin, T_lin, list(T_lin.sort_values("p_ols").celltype[:12]), "% of lineage")]
items = []
for lab, pr, tt, nm, yl in sets:
    base = f"trend_{safe(lab)}"; fig = trend_panels(pr, tt, nm, ylab=yl); rn_save_fig(fig, base, dpi=110); plt.close(fig)
    items.append(dict(label=lab, base=base, text=f"Proportion per core against surface density ({lab}; {NOTE}); one point per core coloured by fibrosis grade, line = OLS fit with 95% confidence band; x axis reversed so that fibrosis increases to the right. Titles give the OLS slope per 0.001 surface-density units and the FDR."))
show(rn_dropdown_figures("composition_trends", items, prompt="Trend plots:"))

# %% [markdown]
# ## Spearman correlation heatmap

# %%
cmap = LinearSegmentedColormap.from_list("crick_div", HEATMAP_DIVERGING)
H = pd.DataFrame({"overall vs fibrosis score": T_all.set_index("celltype").spearman_vs_fibrosis_score,
                  "overall vs grade (0-3)": T_all.set_index("celltype").spearman_vs_grade,
                  "in lineage vs fibrosis score": T_lin.set_index("celltype").spearman_vs_fibrosis_score,
                  "in lineage vs grade (0-3)": T_lin.set_index("celltype").spearman_vs_grade})
Q = pd.DataFrame({"overall vs fibrosis score": T_all.set_index("celltype").FDR_spearman, "overall vs grade (0-3)": T_all.set_index("celltype").FDR_spearman_grade,
                  "in lineage vs fibrosis score": T_lin.set_index("celltype").FDR_spearman, "in lineage vs grade (0-3)": T_lin.set_index("celltype").FDR_spearman_grade})
H = H.sort_values("overall vs fibrosis score"); Q = Q.reindex(H.index)
ann = H.round(2).astype(str) + np.where(Q < 0.05, "*", "")
fig, ax = plt.subplots(figsize=(6.2, 0.27 * len(H) + 1.6))
sns.heatmap(H, cmap=cmap, center=0, vmin=-0.8, vmax=0.8, annot=ann.values, fmt="", annot_kws=dict(fontsize=6), linewidths=0.4, linecolor="white", cbar_kws=dict(label="Spearman rho (positive = more abundant in more fibrotic cores)", shrink=0.5), ax=ax)
ax.set_ylabel(""); ax.tick_params(axis="x", rotation=30, labelsize=7); ax.tick_params(axis="y", labelsize=7)
ax.set_title("Spearman correlation of cell-type proportions with fibrosis", loc="left", fontsize=10)
fig_show(fig, "spearman_heatmap_fibrosis", f"Spearman correlation of per-core cell-type proportions with the continuous fibrosis score (1 - scaled surface density) and the ordinal grade, overall and within lineage ({NOTE}). * = Benjamini-Hochberg FDR < 0.05. Rows ordered by the correlation with the fibrosis score.")
table_show(H.join(Q.add_prefix("FDR | ")).reset_index().rename(columns={"index": "celltype"}), "spearman_table", f"Spearman correlations (and FDR) behind the heatmap ({NOTE}).")

# %%
cc = overall[T_all.celltype].corr(method="spearman")
cg = sns.clustermap(cc, cmap=cmap, center=0, vmin=-1, vmax=1, figsize=(9, 9), xticklabels=True, yticklabels=True, cbar_kws=dict(label="Spearman rho"),
                    row_colors=pd.Series({t: cl_pal[t] for t in cc.index}), dendrogram_ratio=0.1)
cg.ax_heatmap.tick_params(labelsize=6); cg.fig.suptitle("Co-variation of cell-type proportions across the 54 cores", x=0.02, ha="left", y=1.0, fontsize=10)
rn_save_fig(cg.fig, "celltype_proportion_correlation"); plt.close(cg.fig); show(rn_figure("celltype_proportion_correlation", f"Spearman correlation between the per-core proportions of the cell types ({NOTE}); hierarchical clustering, row colours = cell-type colours."))

# %% [markdown]
# ## Check against the full object (obs table only, read-only)
#
# The sketch distorts proportions. For the cell types of the table above the same OLS regression is recomputed with per-core proportions from the `obs` table of the **full object** (opened backed; no expression data read, nothing written).

# %%
if use_gs:
    import anndata as ad
    fp_full = object_paths(design, ROOT)[0]
    try:
        fobs = ad.read_h5ad(fp_full, backed="r").obs[["sampleName", "clusterName"]].copy()
        fobs["sampleName"] = fobs.sampleName.astype(str); fobs["clusterName"] = fobs.clusterName.astype(str)
        ctf = pd.crosstab(fobs.sampleName, fobs.clusterName).reindex(core.index).fillna(0)
        for c_ in ct.columns:
            if c_ not in ctf: ctf[c_] = 0
        ctf = ctf[ct.columns]; ov_f = ctf.div(ctf.sum(1), axis=0) * 100
        lin_f = pd.DataFrame({l: ctf[lineage_of.index[lineage_of == l]].sum(1) for l in lineage_of.unique()})
        in_f = pd.DataFrame({c_: ctf[c_] / lin_f[lineage_of[c_]].replace(0, np.nan) * 100 for c_ in ctf.columns})
        Tf = trend_table(ov_f, "overall, full object", min_nuclei=500, cnt=ctf); Tf_l = trend_table(in_f, "within lineage, full object", min_nuclei=500, cnt=ctf)
        cmpf = (T_all[["celltype", "slope_per_0p001_SD", "FDR", "spearman_vs_fibrosis_score"]].merge(
            Tf[["celltype", "n_nuclei", "slope_per_0p001_SD", "R2", "FDR", "FDR_cluster_robust", "spearman_vs_fibrosis_score"]], on="celltype", suffixes=("_sketch", "_full")))
        cmpf["sign_agrees"] = np.sign(cmpf.slope_per_0p001_SD_sketch) == np.sign(cmpf.slope_per_0p001_SD_full)
        cmpf["proportion_rho_sketch_vs_full"] = [stats.spearmanr(overall[t], ov_f[t])[0] for t in cmpf.celltype]
        cmpf.to_csv(V2WORK / "composition_trend_sketch_vs_full.csv", index=False)
        print(f"full-object obs: {len(fobs):,} nuclei; sign of slope agrees for {cmpf.sign_agrees.mean():.0%} of {len(cmpf)} types; full-object FDR < 0.05: overall {(Tf.FDR < 0.05).sum()}, in lineage {(Tf_l.FDR < 0.05).sum()}")
        table_show(cmpf.sort_values("FDR_full"), "composition_sketch_vs_full", "Regression slopes and FDR of the overall proportions on surface density from the sketch and from the obs table of the full object (read-only), with the Spearman correlation between the per-core proportions of the two objects. The full-object numbers are the better estimate of the true composition trend; the sketch numbers are the ones used for the rest of the book.")
        table_show(pd.concat([Tf, Tf_l]), "composition_regression_full_object", "Full-object (obs-only) regression table for overall and within-lineage proportions; columns as in the sketch tables.")
    except Exception as e:
        print("full-object obs check not available:", type(e).__name__, e)
else:
    print("running on the full object: no separate check needed")
