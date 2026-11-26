# title: Fluxes along the fibrosis grades
# %% [markdown]
# # METAFlux 4: fluxes along the microCT fibrosis grades
#
# The lung cores of this dataset carry a local fibrosis measure (microCT surface density) and the fibrosis grades of the
# progression book (Control, Mild, Intermediate, Advanced; `fibrosis_grade`). Because grade varies **between cores of the
# same IPF patient**, per-core METAFlux scores can be related to local fibrosis with the subject as a random effect.
#
# Models per feature (linear mixed model, random intercept per subject, REML):
#
# 1. **grade, all cores**: `flux ~ grade + (1 | subject)`, grade coded 0 (Control) to 3 (Advanced);
# 2. **grade, IPF cores only**: same model on the IPF cores (grades 1-3): within-patient differences along fibrosis,
#    independent of the IPF vs Control contrast;
# 3. **surface density, all cores**: `flux ~ fibrosis_z + (1 | subject)`, `fibrosis_z` = z-scored negative surface density
#    (positive = more fibrotic).
#
# Features: community exchange (chapter 2), compartment exchange and compartment pathway activity (chapter 3), each with
# non-zero flux in at least half of the cores. If a mixed model does not converge (typically a subject variance at the boundary
# zero), an OLS fit with subject-clustered standard errors and t-distributed p-values (G - 1 degrees of freedom, G = subjects)
# is used (column `method`). Mixed-model p-values are Wald (normal) p-values and can be optimistic with 19 subjects; treat
# trends as hypotheses. Benjamini-Hochberg FDR within each family and model. Positive slope = higher flux score
# with more fibrosis (for exchange: less uptake / more release).

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("04_metaflux_fibrosis_trend.ipynb")
import os, warnings
import matplotlib.pyplot as plt, seaborn as sns
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from matplotlib.colors import LinearSegmentedColormap
from joblib import Parallel, delayed
MF = design["metaflux"]; T = MF["tests"]; COMPS = list(MF["compartments"]); PCUT = MF["padj_cut"]
use_gs = geosketch_mode(design, USE_GEOSKETCH); MODE = "geosketch" if use_gs else "full"
RUN = ROOT / MF["run_dir"] / (MODE + ("_dev" if DEV else "")); NOTE = "geosketch, technical run" if use_gs else "full object"
LV = list(T["grade_levels"]); GCOL = dict(design["fibrosis_progression"]["grade_colors"])
CMAP = LinearSegmentedColormap.from_list("crick_div", HEATMAP_DIVERGING)
EX = pd.read_csv(RUN / "agg_exchange.csv.gz", dtype={"sample": str}); PW = pd.read_csv(RUN / "agg_pathway.csv.gz", dtype={"sample": str})
medium = pd.read_csv(RUN / "medium_human_blood.csv"); MEDIUM_NAME = medium.set_index("reaction_name").metabolite
MET = EX.drop_duplicates("exchange").set_index("exchange").metabolite
smp = pd.read_csv(RUN / "samples.csv", dtype={"sample": str, "subject": str})
meta = smp.set_index("sample")[["condition", "subject", "grade", "grade_i", "fibrosis_z", "surface_density"]].loc[lambda d: d.index.isin(EX["sample"].unique())]
NJ = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
print(MODE, "| cores:", len(meta), "| cores per grade:", meta.grade.value_counts().reindex(LV).to_dict(), "| workers:", NJ)

def fit_one(y, x, g):
    d = pd.DataFrame({"y": y, "x": x, "g": g}).dropna()
    if len(d) < 8 or d.y.std() == 0 or d.x.nunique() < 2 or d.g.nunique() < 3: return None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            m = smf.mixedlm("y ~ x", d, groups=d.g).fit(reml=True, method=["lbfgs", "powell"])
            if not m.converged or not np.isfinite(m.bse["x"]): raise ValueError("not converged")
            return dict(n_cores=len(d), n_subjects=d.g.nunique(), slope=m.params["x"], se=m.bse["x"], z=m.tvalues["x"], p=m.pvalues["x"], method="mixedlm")
        except Exception:
            m = smf.ols("y ~ x", d).fit(cov_type="cluster", cov_kwds=dict(groups=pd.factorize(d.g)[0]), use_t=True)   # t with G-1 df (few clusters)
            return dict(n_cores=len(d), n_subjects=d.g.nunique(), slope=m.params["x"], se=m.bse["x"], z=m.tvalues["x"], p=m.pvalues["x"], method="ols_cluster")

MODELS = {"grade_all": ("grade_i", None), "grade_IPF_only": ("grade_i", "IPF"), "fibrosis_z_all": ("fibrosis_z", None)}
def trend_tests(mat, family, group=None):
    mat = mat.loc[:, (mat.abs() > 1e-6).mean() >= 0.5]
    out = []
    for mname, (xcol, cond) in MODELS.items():
        mm = meta if cond is None else meta[meta.condition == cond]
        M = mat.reindex(mm.index)
        res = Parallel(n_jobs=NJ)(delayed(fit_one)(M[f].values, mm[xcol].values, mm.subject.values) for f in M.columns)
        r = pd.DataFrame([dict(feature=f, **x) for f, x in zip(M.columns, res) if x is not None])
        if len(r):
            r["padj"] = multipletests(r.p, method="fdr_bh")[1]
            r["direction"] = np.where(r.padj < PCUT, np.where(r.slope > 0, "up with fibrosis", "down with fibrosis"), "n.s.")
            out.append(r.assign(model=mname, family=family, compartment=group or "community"))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()

# %% [markdown]
# ## Community exchange

# %%
com = EX[EX.group == "community"].pivot_table(index="sample", columns="exchange", values="cbrt_mean")
R_com = trend_tests(com, "community exchange")
R_com.insert(1, "metabolite", R_com.feature.map(MET)); R_com.insert(2, "in_medium", R_com.feature.isin(medium.reaction_name))
print(pd.crosstab(R_com.model, R_com.direction).to_string()); print("methods:", R_com.method.value_counts().to_dict())
table_show(R_com.sort_values(["model", "p"]), "metaflux_trend_community",
           f"Community exchange flux along fibrosis: slope per grade step (grade models) or per SD of fibrosis_z, linear mixed model with random intercept per subject; BH within model ({NOTE}).", init=True)

# %% [markdown]
# ## Compartment exchange and pathway activity

# %%
cx = EX[EX.group.isin(COMPS)]
R_cx = pd.concat([trend_tests(cx[cx.group == c].pivot_table(index="sample", columns="exchange", values="cbrt_mean"), "compartment exchange", c) for c in COMPS], ignore_index=True)
R_cx.insert(1, "metabolite", R_cx.feature.map(MET)); R_cx.insert(2, "in_medium", R_cx.feature.isin(medium.reaction_name))
R_pw = pd.concat([trend_tests(PW[PW.group == c].pivot_table(index="sample", columns="pathway", values="mean_abs_cbrt"), "compartment pathway", c) for c in COMPS], ignore_index=True)
ALL = pd.concat([R_com, R_cx, R_pw], ignore_index=True); ALL.to_csv(RUN / "fibrosis_trend_tests.csv", index=False)
summ = ALL.groupby(["family", "compartment", "model"]).agg(tested=("feature", "size"), up=("direction", lambda s: (s == "up with fibrosis").sum()),
                                                            down=("direction", lambda s: (s == "down with fibrosis").sum())).reset_index()
print(summ.to_string(index=False))
table_show(summ, "metaflux_trend_summary", f"Number of features tested and significant (padj < {PCUT}) per family, compartment and trend model ({NOTE}).")
table_show(R_cx.sort_values(["model", "p"]), "metaflux_trend_compartment_exchange", f"Compartment exchange flux along fibrosis (models as above; BH within compartment and model) ({NOTE}).")
table_show(R_pw.sort_values(["model", "p"]), "metaflux_trend_compartment_pathway", f"Compartment pathway activity along fibrosis (models as above; BH within compartment and model) ({NOTE}).")

# %% [markdown]
# ## Heatmaps of the trend statistics

# %%
items = []
for fam, R, lab in (("community", R_com[R_com.in_medium], "metabolite"), ("pathway", R_pw, "feature")):
    if not len(R): continue
    R = R.assign(row=(R[lab].astype(str) if fam == "community" else R.compartment + ": " + R.feature))
    top = R.groupby("row").p.min().sort_values().head(30).index
    Z = R[R.row.isin(top)].pivot_table(index="row", columns="model", values="z").reindex(index=top, columns=list(MODELS))
    Q = R[R.row.isin(top)].pivot_table(index="row", columns="model", values="padj").reindex(index=top, columns=list(MODELS))
    fig, ax = plt.subplots(figsize=(6.2, 0.26 * len(Z) + 1.8)); lim = np.nanmax(np.abs(Z.values))
    sns.heatmap(Z, cmap=CMAP, center=0, vmin=-lim, vmax=lim, annot=np.where(Q < PCUT, "*", ""), fmt="", cbar_kws=dict(label="z (slope / SE)"), ax=ax)
    ax.set_xlabel(""); ax.set_ylabel(""); ax.tick_params(axis="x", rotation=20)
    base = f"metaflux_trend_heatmap_{fam}"; rn_save_fig(fig, base, dpi=120); plt.close(fig)
    what = "community exchange of the medium nutrients" if fam == "community" else "compartment pathway activity"
    items.append(dict(label=what, base=base, text=f"Trend statistics (z = slope / SE) of the {what} for the 30 features with the smallest p-value in any model; red: higher flux score with more fibrosis; * padj < {PCUT} ({NOTE})."))
if items: show(rn_dropdown_figures("metaflux_trend_heatmaps", items, prompt="Features:"))

# %% [markdown]
# ## Trend plots
#
# Flux score per core against the fibrosis grade; lines connect the cores of each subject.

# %%
def trend_plot(y, title, base, text):
    d = meta.join(y.rename("y")).dropna(subset=["y"])
    fig, ax = plt.subplots(figsize=(4.8, 3.8))
    for s_, dd in d.groupby("subject"):
        dd = dd.sort_values("grade_i"); ax.plot(dd.grade_i + np.random.default_rng(0).uniform(-0.08, 0.08, len(dd)), dd.y, color="#BEBEBE", lw=0.6, zorder=1)
    ax.scatter(d.grade_i, d.y, c=[GCOL[g] for g in d.grade], s=22, edgecolor="#333333", linewidth=0.3, zorder=3)
    ax.set_xticks(range(len(LV))); ax.set_xticklabels(LV, fontsize=8); ax.axhline(0, color="#999999", lw=0.6, ls="--")
    ax.set_ylabel("flux score (cube root)"); ax.set_title(title, loc="left", fontsize=9)
    rn_save_fig(fig, base, dpi=120); plt.close(fig)
    return dict(label=title.split("\n")[0], base=base, text=text)
items = []
g_all = ALL[ALL.model == "grade_all"].sort_values("p")
for _, r in g_all[(g_all.family != "compartment pathway") & g_all.in_medium.fillna(False).astype(bool)].head(8).iterrows():
    src = com if r.family == "community exchange" else cx[cx.group == r.compartment].pivot_table(index="sample", columns="exchange", values="cbrt_mean")
    nm = MEDIUM_NAME.get(r.feature, r.metabolite)
    items.append(trend_plot(src[r.feature], f"{r.compartment}: {nm}\nslope {r.slope:+.3g} per grade, padj {r.padj:.2g}", f"metaflux_trend_{safe(r.compartment)}_{safe(nm)}",
                            f"Exchange flux of {nm} ({r.compartment}) per core against the fibrosis grade (negative: uptake); grey lines connect the cores of one subject ({NOTE})."))
for _, r in g_all[g_all.family == "compartment pathway"].head(6).iterrows():
    src = PW[PW.group == r.compartment].pivot_table(index="sample", columns="pathway", values="mean_abs_cbrt")
    items.append(trend_plot(src[r.feature], f"{r.compartment}: {r.feature}\nslope {r.slope:+.3g} per grade, padj {r.padj:.2g}", f"metaflux_trend_pw_{safe(r.compartment)}_{safe(r.feature)}",
                            f"Activity of the {r.feature} pathway in the {r.compartment} compartment (mean absolute flux score) per core against the fibrosis grade; grey lines connect the cores of one subject ({NOTE})."))
if items: show(rn_dropdown_figures("metaflux_trend_plots", items, prompt="Feature:"))
