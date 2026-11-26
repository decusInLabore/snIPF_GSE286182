# title: MOFAcell: interpretation of the factors
# %% [markdown]
# # MOFAcell 3: interpretation of the multicellular factors
#
# Input: the MOFAcell model from the previous chapter.
#
# 1. **Variance explained** per view (cell type or composition) and factor. A factor counts as active if its R²,
#    summed over views, is at least `min_factor_r2` %.
# 2. **Factor-covariate associations** (as in the article): Kruskal-Wallis for categorical covariates, Spearman for
#    continuous ones, all P values BH-adjusted together. Diagnosis and dataset are the key covariates. A factor that
#    tracks the dataset reflects study or batch, not disease.
# 3. **Factor scores** by diagnosis, with points coloured by dataset.
# 4. **Loadings:** top genes per cell type and factor (multicellular programmes), and loadings of the composition view.
# 5. **Enrichment of loadings** with decoupler `ulm`: PROGENy pathways (top 500 genes), CollecTRI TF regulons and
#    MSigDB Hallmark. One test per cell type and factor.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Interpret factors through their association with sample metadata, and check that a disease-associated factor is not explained by study, sex or QC covariates.
# - Read loadings across cell types together: a multicellular programme is a set of coordinated changes, not one marker.
#
# Further reading: [Multicellular factor analysis (Ramirez Flores et al. 2023)](https://doi.org/10.7554/eLife.93161){target="_blank"} · [LIANA+ MOFAcell tutorial](https://liana-py.readthedocs.io/en/latest/notebooks/mofacellular.html){target="_blank"}
# :::

# %%
USE_GEOSKETCH = None    # central switch: design objects.use_geosketch / env SNIPF632_USE_GEOSKETCH
design, samples = setup_chapter("13_mofa_interpretation.ipynb")
import mudata as md, decoupler as dc, matplotlib.pyplot as plt, seaborn as sns
from scipy import stats
from statsmodels.stats.multitest import multipletests
use_gs = geosketch_mode(design, USE_GEOSKETCH); NOTE = "geosketch" if use_gs else "full object"
P = design["mofa"]                     # parameters: SNIPF632.design.yaml, section mofa
MOFA_DIR = V2WORK / "mofa" / ("geosketch" if use_gs else "full"); VIEW_SEP, ALPHA, NTOP = ":", 0.05, 10
mdata = md.read_h5mu(MOFA_DIR / "mofacell_mdata.h5mu"); VIEWS = list(mdata.mod.keys())
ctcol = dict(mdata.uns["clusterColor"]); ctcol["composition"] = "#707173"
Z = pd.DataFrame(mdata.obsm["X_mofa"], index=mdata.obs_names); Z.columns = [f"Factor{i + 1}" for i in range(Z.shape[1])]
r2 = pd.read_csv(MOFA_DIR / "r2_per_view_factor.csv", index_col=0); ACTIVE = r2.columns[r2.sum(0) >= P["min_factor_r2"]].tolist()
covs = pd.read_csv(MOFA_DIR / "sample_covariates.csv").set_index(P["sample"])
scores = Z.join(covs); scores.to_csv(MOFA_DIR / "factor_scores.csv")
L = pd.DataFrame(mdata.varm["LFs"], index=mdata.var_names, columns=Z.columns).dropna(how="all")
L["view"] = L.index.str.split(VIEW_SEP, n=1).str[0]; L["gene"] = L.index.str.split(VIEW_SEP, n=1).str[1]
L.to_csv(MOFA_DIR / "loadings_long.csv.gz")
print(f"{len(VIEWS)} views | {Z.shape[1]} factors | active (R2 >= {P['min_factor_r2']}%): {ACTIVE} | {NOTE}")

# %% [markdown]
# ## Variance explained

# %%
show(rn_tables_init())
fig, axs = plt.subplots(1, 2, figsize=(11, max(4, 0.32 * len(r2))), gridspec_kw=dict(width_ratios=[3, 1]), sharey=True)
sns.heatmap(r2, cmap="Reds", annot=r2.round(0).where(r2 >= 5), fmt="g", linewidths=0.3, cbar_kws=dict(label="R2 (%)", shrink=0.6), ax=axs[0])
axs[0].set_title("Variance explained per view and factor (active factors bold)", loc="left")
for t in axs[0].get_xticklabels(): t.set_fontweight("bold" if t.get_text() in ACTIVE else "normal")
axs[1].barh(np.arange(len(r2)) + 0.5, r2.sum(1).values, color=[ctcol.get(v, "#707173") for v in r2.index]); axs[1].set_xlabel("total R2 (%)")
fig_show(fig, "mofa_r2_heatmap", f"Variance explained (R²) per view and factor, and summed per view; active factors (R² summed over views >= {P['min_factor_r2']}%) in bold ({NOTE}).", dpi=120)

# %% [markdown]
# ## Factor-covariate associations

# %%
CAT, NUM = [c for c in P["categorical_covariates"] if c in scores], [c for c in P["numeric_covariates"] if c in scores]
rows = []
for f in Z.columns:
    for c in CAT + NUM:
        d = scores[[f, c]].replace("nan", np.nan).dropna()
        if c in CAT:
            grp = [g[f].values for _, g in d.groupby(c) if len(g) >= 2]
            if len(grp) < 2: continue
            try: stat, p = stats.kruskal(*grp)
            except ValueError: continue            # all values identical: not testable
            test = "Kruskal-Wallis"
        else:
            if d[c].astype(float).nunique() < 3: continue
            stat, p = stats.spearmanr(d[f], d[c].astype(float)); test = "Spearman"
            if not np.isfinite(p): continue
        rows.append(dict(factor=f, covariate=c, test=test, statistic=stat, p=p, n=len(d), active=f in ACTIVE))
assoc = pd.DataFrame(rows); assoc["padj"] = multipletests(assoc.p, method="fdr_bh")[1]
assoc.sort_values("p").to_csv(MOFA_DIR / "factor_covariate_association.csv", index=False)
M = assoc.pivot(index="covariate", columns="factor", values="p").reindex(columns=Z.columns); Pa = assoc.pivot(index="covariate", columns="factor", values="padj").reindex(columns=Z.columns)
lab = np.where(Pa < 0.05, "**", np.where(M < 0.05, "*", ""))
fig, ax = plt.subplots(figsize=(1 + 0.8 * Z.shape[1], 0.45 * len(M) + 1.5))
sns.heatmap(-np.log10(M), cmap="Blues", annot=lab, fmt="", linewidths=0.3, cbar_kws=dict(label="-log10 p", shrink=0.6), ax=ax)
ax.set_title("Factor-covariate association (* p < 0.05, ** BH < 0.05)", loc="left")
fig_show(fig, "mofa_factor_covariate_association", f"Association of factor scores with sample covariates: Kruskal-Wallis (categorical) or Spearman (numeric); * p < 0.05, ** BH-adjusted p < 0.05 ({NOTE}).", dpi=120)
table_show(assoc.sort_values("p"), "mofa_factor_covariate_association", f"Factor-covariate association tests, BH-adjusted over all tests ({NOTE}).")

# %% [markdown]
# ## Factor scores by diagnosis

# %%
GRPCOL = {"Control": "#3264B9", "IPF": "#C669FF"}; dscol = categorical_colors(sorted(scores.meta_Dataset.astype(str).unique()))
items = []
for f in Z.columns:
    fig, ax = plt.subplots(figsize=(4.6, 4))
    sns.boxplot(data=scores, x="meta_Diagnosis", y=f, order=["Control", "IPF"], palette=GRPCOL, fliersize=0, linewidth=0.8, ax=ax, boxprops=dict(alpha=0.35))
    sns.stripplot(data=scores, x="meta_Diagnosis", y=f, order=["Control", "IPF"], hue="meta_Dataset", palette=dscol, size=4, edgecolor="black", linewidth=0.3, ax=ax)
    a = assoc.query("factor == @f and covariate in ['meta_Diagnosis', 'meta_Dataset']").set_index("covariate")
    ttl = f"{f} (R2 {r2[f].sum():.1f}%)" + "".join(f"\n{c.replace('meta_', '')}: KW BH = {a.loc[c, 'padj']:.2g}" for c in a.index)
    ax.set_title(ttl, fontsize=8, loc="left"); ax.set_xlabel(""); ax.set_ylabel("factor score"); ax.legend(fontsize=6, frameon=False, title=None)
    base = f"mofa_scores_{f}"; rn_save_fig(fig, base, dpi=120); plt.close(fig)
    items.append(dict(label=f, base=base, text=f"{f} scores per sample by diagnosis; points coloured by dataset ({NOTE})."))
show(rn_dropdown_figures("mofa_scores", items, prompt="Factor:"))

# %% [markdown]
# ## Loadings: top genes per cell type and composition

# %%
cviews = [v for v in VIEWS if v != "composition"]; top_all, items, items_c = [], [], []
for f in Z.columns:
    top = []
    for v in cviews:
        lv = L.loc[L.view == v, ["gene", f]].dropna(); lv = lv.reindex(lv[f].abs().sort_values(ascending=False).index).head(NTOP)
        top.append(lv.assign(view=v, factor=f).rename(columns={f: "loading"}))
    top = pd.concat(top); top_all.append(top)
    genes = list(dict.fromkeys(top.gene)); Mx = L[L.view.isin(cviews) & L.gene.isin(genes)].pivot_table(index="gene", columns="view", values=f, aggfunc="first").reindex(index=genes, columns=cviews)
    lim = np.nanmax(np.abs(Mx.values)) or 1
    fig, ax = plt.subplots(figsize=(1.5 + 0.45 * len(cviews), 1.5 + 0.11 * len(genes)))
    sns.heatmap(Mx, cmap="RdBu_r", vmin=-lim, vmax=lim, mask=Mx.isna(), linewidths=0.1, cbar_kws=dict(label="loading", shrink=0.4), ax=ax)
    ax.set_facecolor("#F2F2F2"); ax.tick_params(axis="y", labelsize=5); ax.set_ylabel(""); ax.set_title(f"{f}: top {NTOP} genes per cell type", loc="left", fontsize=9)
    base = f"mofa_loadings_{f}"; rn_save_fig(fig, base, dpi=120); plt.close(fig)
    items.append(dict(label=f, base=base, text=f"Loadings of the top {NTOP} genes (|loading|) per cell-type view for {f}; grey = not an HVG in that view ({NOTE})."))
    c = L.loc[L.view == "composition", ["gene", f]].sort_values(f)
    fig, ax = plt.subplots(figsize=(4.5, max(4, 0.16 * len(c))))
    ax.barh(c.gene, c[f], color=np.where(c[f] > 0, "#E3001A", "#4066AA")); ax.axvline(0, color="black", lw=0.6); ax.tick_params(axis="y", labelsize=6)
    ax.set_xlabel(f"{f} loading"); ax.set_title(f"{f}: cell-type composition", loc="left", fontsize=9)
    base = f"mofa_composition_{f}"; rn_save_fig(fig, base, dpi=120); plt.close(fig)
    items_c.append(dict(label=f, base=base, text=f"Loadings of the composition view (CLR of cell-type proportions) for {f} ({NOTE})."))
show("### Gene loadings"); show(rn_dropdown_figures("mofa_loadings", items, prompt="Factor:"))
show("### Composition loadings"); show(rn_dropdown_figures("mofa_composition", items_c, prompt="Factor:"))
top_all = pd.concat(top_all); top_all.to_csv(MOFA_DIR / "top_loadings.csv", index=False)
table_show(top_all, "mofa_top_loadings", f"Top {NTOP} genes per cell type and factor by absolute loading ({NOTE}).")

# %% [markdown]
# ## Enrichment of loadings (decoupler ulm)

# %%
nets = {"PROGENy": dc.op.progeny(organism="human", top=P["progeny_top"]), "CollecTRI": dc.op.collectri(organism="human"), "Hallmark": dc.op.hallmark(organism="human")}
for n in nets.values():
    if "weight" not in n: n["weight"] = 1.0
enr = []
for f in Z.columns:
    mat = L[L.view != "composition"].pivot_table(index="view", columns="gene", values=f, aggfunc="first").fillna(0)
    for k, n in nets.items():
        try: es, pv = dc.mt.ulm(data=mat, net=n, tmin=5)
        except AssertionError: continue          # no source with >= tmin targets among the loading genes
        e = es.stack().rename("score").to_frame().join(pv.stack().rename("p")); e.index.names = ["view", "source"]
        enr.append(e.reset_index().assign(factor=f, resource=k))
enr = pd.concat(enr) if enr else pd.DataFrame(columns=["view", "source", "score", "p", "factor", "resource"]); enr["padj"] = enr.groupby(["resource", "factor", "view"]).p.transform(lambda p: multipletests(p, method="fdr_bh")[1])
enr.to_csv(MOFA_DIR / "loading_enrichment.csv.gz", index=False)
show(enr.query("padj < 0.05").groupby(["resource", "factor"]).size().unstack(fill_value=0).to_markdown() if len(enr) else "_No enrichment testable at this depth._")
items = []
for k, ntop in [("PROGENy", None), ("CollecTRI", 25), ("Hallmark", 25)]:
    for f in Z.columns:
        d = enr[(enr.resource == k) & (enr.factor == f)]
        if not len(d): continue
        keep = d.groupby("source").p.min().sort_values().index[: (ntop or d.source.nunique())]
        Ms = d[d.source.isin(keep)].pivot(index="source", columns="view", values="score"); Pm = d[d.source.isin(keep)].pivot(index="source", columns="view", values="padj")
        lim = np.nanmax(np.abs(Ms.values)) or 1
        fig, ax = plt.subplots(figsize=(1.5 + 0.45 * Ms.shape[1], 1.2 + 0.16 * len(Ms)))
        sns.heatmap(Ms, cmap="RdBu_r", vmin=-lim, vmax=lim, annot=np.where(Pm < 0.05, "*", ""), fmt="", linewidths=0.2, cbar_kws=dict(label="ulm score", shrink=0.5), ax=ax)
        ax.tick_params(axis="y", labelsize=6); ax.set_ylabel(""); ax.set_title(f"{f} loadings: {k} (* BH < 0.05 within cell type)", loc="left", fontsize=9)
        base = f"mofa_enrichment_{k}_{f}"; rn_save_fig(fig, base, dpi=120); plt.close(fig)
        items.append(dict(label=f"{k} - {f}", base=base, text=f"decoupler ulm enrichment of {f} loadings per cell type with {k}; * BH-adjusted p < 0.05 within cell type ({NOTE})."))
show(rn_dropdown_figures("mofa_enrichment", items, prompt="Resource and factor:"))
table_show(enr.query("padj < 0.05").sort_values("p"), "mofa_loading_enrichment", f"Significant enrichments of factor loadings (BH < 0.05 within resource, factor and cell type; {NOTE}).")
