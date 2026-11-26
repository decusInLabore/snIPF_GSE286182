# title: METAFlux 3: compartment fluxes and interaction modes
# %% [markdown]
# # METAFlux 3: compartment fluxes and interaction modes
#
# Within each sample's community model, every compartment has its own exchange reactions with the shared nutrient
# reservoir (`internal_medium` reactions) and its own internal reactions. This chapter compares, between IPF and
# Control,
#
# 1. the **nutrient exchange of each compartment** (per-cell flux scores; negative = uptake, positive = release),
# 2. the **activity of Human1 pathways** per compartment (mean absolute flux score of the pathway's reactions),
#
# and describes the **metabolic interaction modes** of the article per condition: *competition* (two or more
# compartments take up a metabolite and none releases it), *cooperation* (at least one compartment releases a metabolite
# that another takes up) and *release* (two or more compartments release it and none takes it up).
#
# Tests: per compartment and feature, `flux ~ diagnosis + dataset` over the samples in which the compartment was
# modelled (at least 3 per group), Benjamini-Hochberg within compartment.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("03_metaflux_compartments.ipynb")
import matplotlib.pyplot as plt, seaborn as sns
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
MF = design["metaflux"]; COMPS = list(MF["compartments"])
use_gs = geosketch_mode(design, USE_GEOSKETCH); MODE = "geosketch" if use_gs else "full"
RUN = V2WORK / "metaflux" / MODE; NOTE = "geosketch, technical run" if use_gs else "full data"
EX = pd.read_csv(RUN / "agg_exchange.csv.gz"); PW = pd.read_csv(RUN / "agg_pathway.csv.gz")
medium = pd.read_csv(RUN / "medium_human_blood.csv"); MEDIUM_NAME = medium.set_index("reaction_name").metabolite
meta = pd.read_csv(RUN / "samples.csv").set_index("sample")[["diagnosis", "dataset"]]
EPS = 1e-3     # |mean cube-root flux| below this counts as no exchange (interaction modes)

def test_one(y, meta):
    d = meta.join(y.rename("y")).dropna()
    if d.y.std() == 0 or (d.groupby("diagnosis").size().reindex(["Control", "IPF"]).fillna(0) < 3).any(): return None
    m = smf.ols("y ~ C(diagnosis, Treatment('Control')) + C(dataset)", data=d).fit()
    k = [p for p in m.params.index if p.startswith("C(diagnosis")][0]
    return dict(n=len(d), mean_Control=d.y[d.diagnosis == "Control"].mean(), mean_IPF=d.y[d.diagnosis == "IPF"].mean(),
                effect_IPF=m.params[k], t=m.tvalues[k], p=m.pvalues[k])

def test_matrix(long, value, feature):
    rows = []
    for c in COMPS:
        mat = long[long.group == c].pivot_table(index="sample", columns=feature, values=value)
        mat = mat.loc[:, (mat.abs() > 1e-6).mean() >= 0.5]
        rr = [dict(compartment=c, feature=f, **r) for f in mat.columns if (r := test_one(mat[f], meta)) is not None]
        rr = pd.DataFrame(rr)
        if len(rr): rr["padj"] = multipletests(rr.p, method="fdr_bh")[1]
        rows.append(rr)
    out = pd.concat(rows, ignore_index=True)
    out["direction"] = np.where(out.padj < MF["padj_cut"], np.where(out.effect_IPF > 0, "higher in IPF", "lower in IPF"), "n.s.")
    return out.sort_values("p")

# %% [markdown]
# ## Nutrient exchange per compartment

# %%
cx = EX[EX.group.isin(COMPS)]
res_ex = test_matrix(cx, "cbrt_mean", "exchange")
res_ex.insert(2, "metabolite", res_ex.feature.map(cx.drop_duplicates("exchange").set_index("exchange").metabolite))
res_ex.insert(3, "in_medium", res_ex.feature.isin(medium.reaction_name))
res_ex.to_csv(RUN / "compartment_exchange_tests.csv", index=False)
print(pd.crosstab(res_ex.compartment, res_ex.direction).to_string())
table_show(res_ex.rename(columns={"feature": "exchange reaction"}), "metaflux_compartment_exchange_tests",
           f"Exchange flux per compartment and metabolite, IPF vs Control (lm flux ~ diagnosis + dataset over the samples with the "
           f"compartment; effect on the cube-root flux scale, negative = more uptake / less release in IPF; BH within compartment; {NOTE}).", init=True)

# %%
med = res_ex[res_ex.in_medium].copy(); med["name"] = med.feature.map(MEDIUM_NAME)
tm = med.pivot_table(index="name", columns="compartment", values="t").reindex(columns=COMPS)
sig = med.pivot_table(index="name", columns="compartment", values="padj").reindex(index=tm.index, columns=COMPS)
tm = tm.loc[tm.abs().max(axis=1).sort_values(ascending=False).index]; sig = sig.loc[tm.index]
fig, ax = plt.subplots(figsize=(5.8, max(4, 0.22 * len(tm))))
lim = np.nanmax(np.abs(tm.values)) if tm.size else 1
sns.heatmap(tm, cmap="RdBu_r", center=0, vmin=-lim, vmax=lim, annot=np.where(sig < MF["padj_cut"], "*", ""), fmt="",
            cbar_kws=dict(label="t (IPF vs Control)"), ax=ax)
ax.set_xlabel(""); ax.set_ylabel("")
fig_show(fig, "metaflux_compartment_medium_t", f"IPF vs Control effect (t statistic) on the exchange flux of the medium nutrients per compartment; "
         f"red: higher flux score in IPF (less uptake / more release), blue: lower (more uptake / less release); * padj < {MF['padj_cut']} ({NOTE}).")

# %%
items = []
for _, r in res_ex[res_ex.in_medium].head(12).iterrows():
    d = cx[(cx.group == r.compartment) & (cx.exchange == r.feature)].set_index("sample")[["cbrt_mean"]].join(meta).reset_index()
    fig, ax = plt.subplots(figsize=(4.2, 3.6))
    sns.boxplot(data=d, x="diagnosis", y="cbrt_mean", order=["Control", "IPF"], palette={"Control": "#7AB51D", "IPF": "#E3001A"}, showfliers=False, ax=ax)
    sns.stripplot(data=d, x="diagnosis", y="cbrt_mean", order=["Control", "IPF"], color="black", size=3, ax=ax)
    ax.axhline(0, color="grey", lw=0.6); ax.set_xlabel(""); ax.set_ylabel("flux score (cube root)")
    nm = MEDIUM_NAME.get(r.feature, r.metabolite); ax.set_title(f"{r.compartment}: {nm}\npadj = {r.padj:.2g}", loc="left", fontsize=9)
    base = f"metaflux_cx_box_{safe(r.compartment)}_{safe(nm)}"; rn_save_fig(fig, base, dpi=120); plt.close(fig)
    items.append(dict(label=f"{r.compartment}: {nm}", base=base, text=f"Exchange flux of {nm} by the {r.compartment} compartment per sample "
                      f"(negative: uptake; {NOTE})."))
if items: show(rn_dropdown_figures("metaflux_compartment_boxplots", items, prompt="Compartment / nutrient:"))

# %% [markdown]
# ## Pathway activity per compartment

# %%
res_pw = test_matrix(PW, "mean_abs_cbrt", "pathway")
res_pw.to_csv(RUN / "compartment_pathway_tests.csv", index=False)
print(pd.crosstab(res_pw.compartment, res_pw.direction).to_string())
table_show(res_pw.rename(columns={"feature": "pathway"}), "metaflux_compartment_pathway_tests",
           f"Human1 pathway activity (mean absolute flux score of the pathway's reactions) per compartment, IPF vs Control "
           f"(lm ~ diagnosis + dataset; BH within compartment; {NOTE}).")

# %%
top = res_pw.groupby("feature").p.min().sort_values().head(30).index
tp = res_pw[res_pw.feature.isin(top)].pivot_table(index="feature", columns="compartment", values="t").reindex(index=top, columns=COMPS)
sp_ = res_pw[res_pw.feature.isin(top)].pivot_table(index="feature", columns="compartment", values="padj").reindex(index=top, columns=COMPS)
fig, ax = plt.subplots(figsize=(6.5, 8))
lim = np.nanmax(np.abs(tp.values)) if tp.size else 1
sns.heatmap(tp, cmap="RdBu_r", center=0, vmin=-lim, vmax=lim, annot=np.where(sp_ < MF["padj_cut"], "*", ""), fmt="",
            cbar_kws=dict(label="t (IPF vs Control)"), ax=ax)
ax.set_xlabel(""); ax.set_ylabel("")
fig_show(fig, "metaflux_pathway_t", f"Pathway activity, IPF vs Control: t statistics of the 30 pathways with the smallest p value in any "
         f"compartment; * padj < {MF['padj_cut']} ({NOTE}).")

# %% [markdown]
# ## Metabolic interaction modes
#
# Per condition, the mean exchange flux of each compartment over the samples is classified as uptake (< −ε), release
# (> ε) or none (ε = 0.001 on the cube-root scale). Metabolites exchanged by at least two compartments are assigned a
# mode. Modes describe the average sample of each condition.

# %%
avg = cx.merge(meta, left_on="sample", right_index=True).groupby(["diagnosis", "exchange", "group"]).cbrt_mean.mean().reset_index()
def mode(v):
    up, rel = (v < -EPS).sum(), (v > EPS).sum()
    if up + rel < 2: return "none"
    if up >= 1 and rel >= 1: return "cooperation"
    return "competition" if up >= 2 else "release"
modes = (avg.groupby(["diagnosis", "exchange"]).cbrt_mean.apply(lambda v: mode(v.values)).unstack("diagnosis")
         .reindex(columns=["Control", "IPF"]).fillna("none"))
modes["metabolite"] = modes.index.map(cx.drop_duplicates("exchange").set_index("exchange").metabolite)
modes["in_medium"] = modes.index.isin(medium.reaction_name)
modes = modes[(modes.Control != "none") | (modes.IPF != "none")]
print(pd.crosstab(modes.Control, modes.IPF).to_string())
wide = avg.pivot_table(index=["exchange"], columns=["diagnosis", "group"], values="cbrt_mean")
wide.columns = [f"{d}_{g}" for d, g in wide.columns]
mt = modes.join(wide).reset_index().rename(columns={"exchange": "exchange reaction", "Control": "mode_Control", "IPF": "mode_IPF"})
mt.to_csv(RUN / "interaction_modes.csv", index=False)
table_show(mt, "metaflux_interaction_modes", f"Metabolic interaction modes per condition (competition, cooperation, release) with the mean "
           f"exchange flux of each compartment ({NOTE}).")

# %%
ch = mt[(mt.mode_Control != mt.mode_IPF) & mt.in_medium].head(20)
show_m = ch if len(ch) else mt[mt.in_medium].head(20)
if len(show_m):
    d = avg[avg.exchange.isin(show_m["exchange reaction"])].copy(); d["metabolite"] = d.exchange.map(MEDIUM_NAME)
    g = sns.catplot(data=d, x="group", y="cbrt_mean", hue="diagnosis", col="metabolite", col_wrap=5, kind="bar", order=COMPS,
                    palette={"Control": "#7AB51D", "IPF": "#E3001A"}, height=2.3, aspect=1.1, sharey=False)
    for ax in g.axes.flat: ax.axhline(0, color="grey", lw=0.6); ax.tick_params(axis="x", rotation=60, labelsize=7); ax.set_xlabel("")
    g.set_titles("{col_name}", size=8); g.set_ylabels("mean flux score")
    fig_show(g.figure, "metaflux_interaction_modes_bars", "Mean exchange flux per compartment and condition for medium nutrients whose "
             f"interaction mode differs between Control and IPF (or the first 20 nutrients if none differ); negative: uptake ({NOTE}).")
