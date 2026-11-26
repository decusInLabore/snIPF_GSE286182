# title: Compartment fluxes and interaction modes
# %% [markdown]
# # METAFlux 3: compartment fluxes and interaction modes
#
# Within each core's community model, every compartment exchanges metabolites with the shared nutrient reservoir
# (`internal_medium` reactions) and has its own internal reactions. This chapter compares between IPF and Control
#
# 1. the **nutrient exchange of each compartment** (negative = uptake, positive = release),
# 2. the **activity of the Human1 pathways** per compartment (mean absolute flux score of the pathway's reactions),
#
# and describes the **metabolic interaction modes** of the article per condition: *competition* (two or more compartments
# take up a metabolite and none releases it), *cooperation* (at least one compartment releases a metabolite that another takes
# up) and *release* (two or more compartments release it and none takes it up).
#
# **Tests** per compartment and feature (features with non-zero flux in at least half of the cores with that compartment):
# primary **subject level** (cores averaged per subject, OLS `flux ~ sample_group`, at least 3 subjects per group) and
# **core level** as sensitivity; Benjamini-Hochberg within compartment and level.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("03_metaflux_compartments.ipynb")
import matplotlib.pyplot as plt, seaborn as sns
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from matplotlib.colors import LinearSegmentedColormap
MF = design["metaflux"]; COMPS = list(MF["compartments"]); REF = MF["reference"]; PCUT = MF["padj_cut"]; EPS = MF["eps_mode"]
use_gs = geosketch_mode(design, USE_GEOSKETCH); MODE = "geosketch" if use_gs else "full"
RUN = ROOT / MF["run_dir"] / (MODE + ("_dev" if DEV else "")); NOTE = "geosketch, technical run" if use_gs else "full object"
GRP_COL = dict(design["conventions"]["group_colors"]); CMAP = LinearSegmentedColormap.from_list("crick_div", HEATMAP_DIVERGING)
EX = pd.read_csv(RUN / "agg_exchange.csv.gz", dtype={"sample": str}); PW = pd.read_csv(RUN / "agg_pathway.csv.gz", dtype={"sample": str})
medium = pd.read_csv(RUN / "medium_human_blood.csv"); MEDIUM_NAME = medium.set_index("reaction_name").metabolite
smp = pd.read_csv(RUN / "samples.csv", dtype={"sample": str, "subject": str})
meta = smp.set_index("sample")[["condition", "subject", "grade"]].loc[lambda d: d.index.isin(EX["sample"].unique())]
OTHER = [c for c in meta.condition.unique() if c != REF][0]
print(MODE, "| cores with results:", len(meta), "| subjects:", meta.groupby("condition").subject.nunique().to_dict())

def lm_tests(mat, meta, level, min_n=3):
    """mat: cores x features; level 'subject' averages the cores of each subject first (n = subjects)."""
    if level == "subject":
        mat = mat.groupby(meta.subject.reindex(mat.index)).mean(); cond = meta.groupby("subject").condition.first().reindex(mat.index)
    else:
        cond = meta.condition.reindex(mat.index)
    rows = []
    for f in mat.columns:
        d = pd.DataFrame({"y": mat[f], "condition": cond}).dropna()
        n = d.condition.value_counts().reindex([REF, OTHER]).fillna(0)
        if d.y.std() == 0 or n.min() < min_n: continue
        m = smf.ols(f"y ~ C(condition, Treatment('{REF}'))", data=d).fit()
        k = [p for p in m.params.index if p.startswith("C(condition")][0]
        rows.append(dict(feature=f, level=level, **{f"n_{REF}": int(n[REF]), f"n_{OTHER}": int(n[OTHER])},
                         **{f"mean_{REF}": d.y[d.condition == REF].mean(), f"mean_{OTHER}": d.y[d.condition == OTHER].mean()},
                         effect=m.params[k], t=m.tvalues[k], p=m.pvalues[k]))
    r = pd.DataFrame(rows)
    if len(r):
        r["padj"] = multipletests(r.p, method="fdr_bh")[1]
        r["direction"] = np.where(r.padj < PCUT, np.where(r.effect > 0, f"higher in {OTHER}", f"lower in {OTHER}"), "n.s.")
    return r

def test_by_compartment(long, value, feature):
    out = []
    for c in COMPS:
        mat = long[long.group == c].pivot_table(index="sample", columns=feature, values=value)
        mat = mat.loc[:, (mat.abs() > 1e-6).mean() >= 0.5]
        for lvl in ("subject", "core"):
            r = lm_tests(mat, meta, lvl)
            if len(r): out.append(r.assign(compartment=c))
    res = pd.concat(out, ignore_index=True)
    wide = res[res.level == "subject"].merge(res[res.level == "core"][["compartment", "feature", "effect", "p", "padj", "direction"]],
                                             on=["compartment", "feature"], how="outer", suffixes=("", "_core"))
    return wide.drop(columns="level").sort_values("p").reset_index(drop=True)

# %% [markdown]
# ## Nutrient exchange per compartment

# %%
cx = EX[EX.group.isin(COMPS)]
res_ex = test_by_compartment(cx, "cbrt_mean", "exchange")
res_ex.insert(2, "metabolite", res_ex.feature.map(cx.drop_duplicates("exchange").set_index("exchange").metabolite))
res_ex.insert(3, "in_medium", res_ex.feature.isin(medium.reaction_name))
res_ex.to_csv(RUN / "compartment_exchange_tests.csv", index=False)
print("subject level:\n" + pd.crosstab(res_ex.compartment, res_ex.direction).to_string())
print("core level:\n" + pd.crosstab(res_ex.compartment, res_ex.direction_core).to_string())
table_show(res_ex[["compartment", "feature"] + [c for c in res_ex.columns if c not in ("compartment", "feature")]].rename(columns={"feature": "exchange reaction"}),
           "metaflux_compartment_exchange_tests",
           f"Exchange flux per compartment and metabolite, {OTHER} vs {REF}: primary subject-level test (OLS flux ~ sample_group on subject means; effect on the cube-root "
           f"flux scale, negative = more uptake / less release in {OTHER}; BH within compartment) and core-level sensitivity (suffix _core) ({NOTE}).", init=True)

# %%
med = res_ex[res_ex.in_medium].copy(); med["name"] = med.feature.map(MEDIUM_NAME)
tm = med.pivot_table(index="name", columns="compartment", values="t").reindex(columns=COMPS)
sig = med.pivot_table(index="name", columns="compartment", values="padj").reindex(index=tm.index, columns=COMPS)
if tm.size:
    tm = tm.loc[tm.abs().max(axis=1).sort_values(ascending=False).index]; sig = sig.loc[tm.index]
    fig, ax = plt.subplots(figsize=(5.8, max(4, 0.22 * len(tm))))
    lim = np.nanmax(np.abs(tm.values))
    sns.heatmap(tm, cmap=CMAP, center=0, vmin=-lim, vmax=lim, annot=np.where(sig < PCUT, "*", ""), fmt="", cbar_kws=dict(label=f"t ({OTHER} vs {REF}, subject level)"), ax=ax)
    ax.set_xlabel(""); ax.set_ylabel("")
    fig_show(fig, "metaflux_compartment_medium_t", f"{OTHER} vs {REF} effect (subject-level t statistic) on the exchange flux of the medium nutrients per compartment; red: higher flux score in {OTHER} "
             f"(less uptake / more release), blue: lower (more uptake / less release); * padj < {PCUT} ({NOTE}).")

# %%
items = []
for _, r in res_ex[res_ex.in_medium].head(12).iterrows():
    d = cx[(cx.group == r.compartment) & (cx.exchange == r.feature)].set_index("sample")[["cbrt_mean"]].join(meta).reset_index()
    ds = d.groupby(["subject", "condition"], as_index=False).cbrt_mean.mean()
    fig, ax = plt.subplots(figsize=(4.4, 3.8))
    sns.boxplot(data=ds, x="condition", y="cbrt_mean", order=[REF, OTHER], palette=GRP_COL, showfliers=False, ax=ax, boxprops=dict(alpha=0.5))
    sns.stripplot(data=d, x="condition", y="cbrt_mean", order=[REF, OTHER], color="#BEBEBE", size=2.5, ax=ax, jitter=0.25)
    sns.stripplot(data=ds, x="condition", y="cbrt_mean", order=[REF, OTHER], color="black", size=4, ax=ax, jitter=0.1)
    ax.axhline(0, color="#999999", lw=0.6, ls="--"); ax.set_xlabel(""); ax.set_ylabel("flux score (cube root)")
    nm = MEDIUM_NAME.get(r.feature, r.metabolite); ax.set_title(f"{r.compartment}: {nm}\nsubject-level padj = {r.padj:.2g}", loc="left", fontsize=9)
    base = f"metaflux_cx_box_{safe(r.compartment)}_{safe(nm)}"; rn_save_fig(fig, base, dpi=120); plt.close(fig)
    items.append(dict(label=f"{r.compartment}: {nm}", base=base, text=f"Exchange flux of {nm} by the {r.compartment} compartment (negative: uptake); boxes and black points = subject means, grey points = cores ({NOTE})."))
if items: show(rn_dropdown_figures("metaflux_compartment_boxplots", items, prompt="Compartment / nutrient:"))

# %% [markdown]
# ## Pathway activity per compartment

# %%
res_pw = test_by_compartment(PW, "mean_abs_cbrt", "pathway")
res_pw.to_csv(RUN / "compartment_pathway_tests.csv", index=False)
print("subject level:\n" + pd.crosstab(res_pw.compartment, res_pw.direction).to_string())
table_show(res_pw[["compartment", "feature"] + [c for c in res_pw.columns if c not in ("compartment", "feature")]].rename(columns={"feature": "pathway"}),
           "metaflux_compartment_pathway_tests",
           f"Human1 pathway activity (mean absolute flux score of the pathway's reactions) per compartment, {OTHER} vs {REF}: subject-level test (primary) and core-level "
           f"sensitivity (suffix _core); BH within compartment ({NOTE}).")

# %%
top = res_pw.groupby("feature").p.min().sort_values().head(30).index
tp = res_pw[res_pw.feature.isin(top)].pivot_table(index="feature", columns="compartment", values="t").reindex(index=top, columns=COMPS)
sp_ = res_pw[res_pw.feature.isin(top)].pivot_table(index="feature", columns="compartment", values="padj").reindex(index=top, columns=COMPS)
if tp.size:
    fig, ax = plt.subplots(figsize=(6.5, 8))
    lim = np.nanmax(np.abs(tp.values))
    sns.heatmap(tp, cmap=CMAP, center=0, vmin=-lim, vmax=lim, annot=np.where(sp_ < PCUT, "*", ""), fmt="", cbar_kws=dict(label=f"t ({OTHER} vs {REF}, subject level)"), ax=ax)
    ax.set_xlabel(""); ax.set_ylabel("")
    fig_show(fig, "metaflux_pathway_t", f"Pathway activity, {OTHER} vs {REF}: subject-level t statistics of the 30 pathways with the smallest p-value in any compartment; * padj < {PCUT} ({NOTE}).")

# %% [markdown]
# ## Metabolic interaction modes
#
# Per condition, the exchange flux of each compartment is averaged over the cores of each subject and then over the
# subjects; values below −ε are uptake, above ε release (ε = 0.001 on the cube-root scale). Metabolites exchanged by at least
# two compartments are assigned a mode. Modes describe the average subject of each condition.

# %%
avg = (cx.merge(meta, left_on="sample", right_index=True).groupby(["condition", "subject", "exchange", "group"]).cbrt_mean.mean()
         .groupby(["condition", "exchange", "group"]).mean().reset_index())
def mode(v):
    up, rel = (v < -EPS).sum(), (v > EPS).sum()
    if up + rel < 2: return "none"
    if up >= 1 and rel >= 1: return "cooperation"
    return "competition" if up >= 2 else "release"
modes = (avg.groupby(["condition", "exchange"]).cbrt_mean.apply(lambda v: mode(v.values)).unstack("condition")
         .reindex(columns=[REF, OTHER]).fillna("none"))
modes["metabolite"] = modes.index.map(cx.drop_duplicates("exchange").set_index("exchange").metabolite)
modes["in_medium"] = modes.index.isin(medium.reaction_name)
modes = modes[(modes[REF] != "none") | (modes[OTHER] != "none")]
print(pd.crosstab(modes[REF], modes[OTHER]).to_string())
wide = avg.pivot_table(index=["exchange"], columns=["condition", "group"], values="cbrt_mean")
wide.columns = [f"{d}_{g}" for d, g in wide.columns]
mt = modes.join(wide).reset_index().rename(columns={"exchange": "exchange reaction", REF: f"mode_{REF}", OTHER: f"mode_{OTHER}"})
mt.to_csv(RUN / "interaction_modes.csv", index=False)
table_show(mt, "metaflux_interaction_modes", f"Metabolic interaction modes per condition (competition, cooperation, release) with the mean exchange flux of each compartment "
           f"(subject means averaged per condition) ({NOTE}).")

# %%
ch = mt[(mt[f"mode_{REF}"] != mt[f"mode_{OTHER}"]) & mt.in_medium].head(20)
show_m = ch if len(ch) else mt[mt.in_medium].head(20)
if len(show_m):
    d = avg[avg.exchange.isin(show_m["exchange reaction"])].copy(); d["metabolite"] = d.exchange.map(MEDIUM_NAME)
    g = sns.catplot(data=d, x="group", y="cbrt_mean", hue="condition", col="metabolite", col_wrap=5, kind="bar", order=COMPS,
                    hue_order=[REF, OTHER], palette=GRP_COL, height=2.3, aspect=1.1, sharey=False)
    for ax in g.axes.flat: ax.axhline(0, color="#999999", lw=0.6); ax.tick_params(axis="x", rotation=60, labelsize=7); ax.set_xlabel("")
    g.set_titles("{col_name}", size=8); g.set_ylabels("mean flux score")
    fig_show(g.figure, "metaflux_interaction_modes_bars", f"Mean exchange flux per compartment and condition for medium nutrients whose interaction mode differs between {REF} and {OTHER} "
             f"(or the first 20 nutrients if none differ); negative: uptake ({NOTE}).")
