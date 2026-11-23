# title: Fibrosis grades from surface density
# %% [markdown]
# # Fibrosis grades from alveolar surface density
#
# Every lung core carries a microCT **surface density** (alveolar surface per tissue volume); low values mean fibrotic remodelling. Zheng, Schupp et al. (Nat Biomed Eng 2025, UNAGI)
# binned the 54 cores into four tissue-fibrosis grades with a Gaussian density estimator: none / control (30 cores from 10 patients), mild (7 cores, 5 patients), intermediate (7 cores, 5 patients) and advanced (10 cores, 6 patients).
# Here the binning is re-fitted: a **Gaussian mixture on the surface density of the 24 IPF cores** (scikit-learn `GaussianMixture`, k = 1..5 compared by BIC, and k = 3 forced to mirror the paper), the 30 control cores are **grade 0 (Control)**.
# IPF components are ordered by decreasing mean surface density: **Mild** (highest density) -> **Intermediate** -> **Advanced** (lowest density).
# **Result of the re-fit (see below)**: a 1-D Gaussian mixture on 24 cores does not reproduce the published 7 / 7 / 10 split: BIC prefers a single component, and k = 3 gives a very unbalanced 16 / 6 / 2 split (only 2 Advanced cores).
# The published counts correspond to a split of the IPF cores sorted by surface density into the **10 lowest (Advanced), the next 7 (Intermediate) and the 7 highest (Mild)**, which falls on natural gaps of the data.
# The chapter therefore keeps **both gradings** (`fibrosis_grade_gmm_k3` and `fibrosis_grade_paper_matched`) and uses the **count-matched** one as `fibrosis_grade` for the rest of the book (design yaml `fibrosis_progression.grade_scheme`; set it to `gmm_k3` and re-run to switch). The cut-offs are inferred from the published *counts*, not taken from the paper; this is a pilot choice **pending analyst confirmation**.
# The continuous axis is kept as well: `fibrosis_score = 1 - scaled surface density` (0 = healthiest control core, 1 = most fibrotic core).
#
# The grade is a property of the core; all nuclei of a core inherit it. The grading uses the core table only, so it is identical on the geosketch and on the full object.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - A mixture with few observations (24 cores) is unstable for k > 3: report the BIC over k, check the stability of the assignment and state the choice as a recommendation for the analyst.
# - Cores nested in patients are not independent: grades are assigned per core, but tests in the following chapters note this nesting.
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("01_fibrosis_grades.ipynb")
import matplotlib.pyplot as plt, seaborn as sns, re, yaml
from sklearn.mixture import GaussianMixture
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
FP = design["fibrosis_progression"]
LEVELS = list(FP["grade_levels"]); GCOL = dict(FP["grade_colors"]); EXPECT = dict(FP["expected"])
print("grade colours (design yaml):", GCOL)

# %% [markdown]
# ## Per-core surface density

# %%
sm = samples.copy()
sm["SD"] = sm["meta_SurfaceDensity"].astype(float)
ipf = sm[sm.sample_group == "IPF"].reset_index(drop=True); ctl = sm[sm.sample_group == "Control"].reset_index(drop=True)
print(f"{len(sm)} cores: {len(ctl)} Control ({ctl.meta_Subject.nunique()} patients), {len(ipf)} IPF ({ipf.meta_Subject.nunique()} patients)")
desc = sm.groupby("sample_group").SD.describe().round(5).reset_index()
show(rn_tables_init())
table_show(desc, "surface_density_summary", "Surface density (mm^-1 scale of the GEO metadata) of the control and IPF cores.")

# %% [markdown]
# ## Gaussian mixture on the IPF cores: BIC over k

# %%
x = ipf[["SD"]].to_numpy() * 1000          # x1000 for numerical convenience; densities are rescaled back for plotting
rows, fits = [], {}
for k in range(1, 6):
    gm = GaussianMixture(n_components=k, covariance_type="full", n_init=50, random_state=0, reg_covar=1e-6).fit(x)
    fits[k] = gm
    rows.append(dict(k=k, BIC=gm.bic(x), AIC=gm.aic(x), loglik=gm.score(x) * len(x), converged=gm.converged_,
                     min_component_weight=gm.weights_.min()))
bic = pd.DataFrame(rows); k_bic = int(bic.loc[bic.BIC.idxmin(), "k"])
bic["delta_BIC_to_best"] = bic.BIC - bic.BIC.min()
print(bic.round(2).to_string(index=False)); print(f"BIC-selected k = {k_bic}")
table_show(bic, "gmm_bic_over_k", f"Gaussian mixture on the {len(ipf)} IPF cores: BIC and AIC for k = 1..5 (lower is better; BIC-selected k = {k_bic}).")

# %% [markdown]
# ## Grade assignment (k = 3, as in the paper)

# %%
K = 3
gm = fits[K]
order = np.argsort(-gm.means_.ravel())                       # decreasing mean surface density
names = ["Mild", "Intermediate", "Advanced"]
comp2grade = {int(c): n for c, n in zip(order, names)}
ipf["component"] = gm.predict(x); ipf["post_max"] = gm.predict_proba(x).max(1)
ipf["fibrosis_grade"] = ipf.component.map(comp2grade)
ctl["fibrosis_grade"] = "Control"; ctl["component"] = -1; ctl["post_max"] = 1.0
cores = pd.concat([ctl, ipf]).set_index("sampleName").loc[sm.sampleName]
cores["grade_gmm"] = cores.fibrosis_grade
# count-matched binning: IPF cores sorted by decreasing surface density -> Mild (n = 7), Intermediate (7), Advanced (10); cut-offs at the midpoints of the gaps
srt = np.sort(ipf.SD.values)[::-1]; n_i, n_a = EXPECT["Intermediate"], EXPECT["Advanced"]; n_m = len(ipf) - n_i - n_a
cut_mi = (srt[n_m - 1] + srt[n_m]) / 2; cut_ia = (srt[n_m + n_i - 1] + srt[n_m + n_i]) / 2
cores["grade_paper"] = np.where(cores.sample_group == "Control", "Control", np.where(cores.SD > cut_mi, "Mild", np.where(cores.SD > cut_ia, "Intermediate", "Advanced")))
print(f"count-matched cut-offs: Mild > {cut_mi:.5f} >= Intermediate > {cut_ia:.5f} >= Advanced")
SCHEME = FP.get("grade_scheme", "paper_count_matched")
cores["fibrosis_grade"] = cores.grade_paper if SCHEME == "paper_count_matched" else cores.grade_gmm
ipf["fibrosis_grade"] = cores.fibrosis_grade.reindex(ipf.sampleName).values
print("grade scheme used for fibrosis_grade:", SCHEME)
comp_tab = pd.DataFrame([dict(grade=comp2grade[int(c)], weight=gm.weights_[c], mean_SD=gm.means_[c, 0] / 1000,
                              sd_SD=np.sqrt(gm.covariances_[c, 0, 0]) / 1000) for c in order])
table_show(comp_tab, "gmm_k3_components", "Mixture components (k = 3) of the IPF cores, ordered by decreasing mean surface density.")
cnt = (cores.groupby("fibrosis_grade").agg(cores=("SD", "size"), patients=("meta_Subject", "nunique"), mean_SD=("SD", "mean"),
        min_SD=("SD", "min"), max_SD=("SD", "max")).reindex(LEVELS))
cnt["paper_cores"] = [EXPECT[g] for g in LEVELS]; cnt["difference_to_paper"] = cnt.cores - cnt.paper_cores
cnt["paper_patients"] = [10, 5, 5, 6]
sch = pd.DataFrame({"paper (Zheng, Schupp et al.)": pd.Series(EXPECT)})
for nm_, col_ in (("GMM k=3 on IPF cores", "grade_gmm"), ("count-matched cut-offs", "grade_paper")):
    sch[nm_] = cores.groupby(col_).size().reindex(LEVELS).values
    sch[nm_ + " | patients"] = cores.groupby(col_).meta_Subject.nunique().reindex(LEVELS).values
sch = sch.reindex(LEVELS).reset_index().rename(columns={"index": "grade"})
print(cnt.round(5).to_string()); print(sch.to_string(index=False))
table_show(sch, "grade_schemes_vs_paper", "Cores (and patients) per fibrosis grade for the two gradings against the published counts (Zheng, Schupp et al. 2025: 30 / 7 / 7 / 10 cores): the Gaussian mixture on the IPF cores (k = 3) and the count-matched cut-offs on the sorted surface density. Patients can contribute cores to several grades.")
table_show(cnt.reset_index(), "grade_counts_vs_paper", f"Grade actually used (scheme: {SCHEME}): cores, patients and surface-density range per fibrosis grade with the published counts and the difference.")

# %%
# robustness: assignment under other k and under a mixture on all 54 cores (k = 4, the paper's 4 grades)
alt = {}
for k in (2, 3, 4):
    g_ = fits[k]; o_ = np.argsort(-g_.means_.ravel()); rank = {int(c): r for r, c in enumerate(o_)}
    alt[f"IPF-only k={k}"] = pd.Series([rank[c] for c in g_.predict(x)], index=ipf.sampleName)
xa = sm[["SD"]].to_numpy() * 1000
ga = GaussianMixture(n_components=4, n_init=50, random_state=0, reg_covar=1e-6).fit(xa)
oa = np.argsort(-ga.means_.ravel()); ra = {int(c): r for r, c in enumerate(oa)}
all4 = pd.Series([ra[c] for c in ga.predict(xa)], index=sm.sampleName)
cmp_ = pd.DataFrame({"fibrosis_grade (used)": cores.fibrosis_grade, "grade_gmm_k3": cores.grade_gmm, "grade_count_matched": cores.grade_paper, "SD": cores.SD, **{k: v for k, v in alt.items()}, "all-cores k=4 component (0 = highest SD)": all4}).reset_index()
table_show(cmp_.sort_values("SD", ascending=False), "grade_assignment_alternatives", "Per-core grade used, the two gradings, and alternative mixtures (component rank, 0 = highest surface density): IPF-only k = 2 / 3 / 4 and a mixture with k = 4 on all 54 cores.")
ct_all4 = pd.crosstab(cores.fibrosis_grade.reindex(sm.sampleName), all4.reindex(sm.sampleName)).reindex(LEVELS)
print(ct_all4)
control_overlap = int((ctl.SD < ipf.SD.max()).sum()); print(f"controls with SD below the highest IPF core: {(ctl.SD < ipf.SD.max()).sum()}; IPF cores above the lowest control: {(ipf.SD > ctl.SD.min()).sum()}")

# %% [markdown]
# ## Histogram and mixture densities (analogue of Extended Data Fig. 1c)

# %%
fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), gridspec_kw=dict(width_ratios=[1.6, 1]))
ax = axes[0]
bins = np.linspace(sm.SD.min() * 0.95, sm.SD.max() * 1.03, 28)
ax.hist(ctl.SD, bins=bins, color=GCOL["Control"], alpha=0.85, label=f"Control (n = {len(ctl)})", edgecolor="white")
for g in names:
    ax.hist(ipf.SD[ipf.fibrosis_grade == g], bins=bins, color=GCOL[g], alpha=0.95, edgecolor="white", label=f"{g} (n = {(ipf.fibrosis_grade == g).sum()})")
xs = np.linspace(bins[0], bins[-1], 600); binw = bins[1] - bins[0]
tot = np.zeros_like(xs)
from scipy.stats import norm
for c in order:
    d_ = gm.weights_[c] * norm.pdf(xs * 1000, gm.means_[c, 0], np.sqrt(gm.covariances_[c, 0, 0])) * 1000 * len(ipf) * binw
    ax.plot(xs, d_, color=GCOL[comp2grade[int(c)]], lw=1.8, ls="-"); tot += d_
ax.plot(xs, tot, color="#333333", lw=1.2, ls="--", label="IPF mixture (k = 3; curves coloured by GMM grade)")
for cu in (cut_mi, cut_ia): ax.axvline(cu, color="black", lw=1, ls=":")
ax.plot([], [], color="black", ls=":", lw=1, label="count-matched cut-offs (10 / 7 / 7)")
ax.set_xlabel("surface density"); ax.set_ylabel("number of cores"); ax.legend(frameon=False, fontsize=8)
ax.set_title(f"Core surface density; bars coloured by the grade used ({SCHEME})", loc="left", fontsize=10)
ax = axes[1]
ax.plot(bic.k, bic.BIC, "o-", color="#333333"); ax.axvline(k_bic, color="#C669FF", ls=":", lw=1.2)
ax.axvline(3, color="#BEBEBE", ls="--", lw=1)
ax.set_xlabel("number of mixture components k (IPF cores)"); ax.set_ylabel("BIC"); ax.set_xticks(range(1, 6))
ax.set_title(f"BIC (best k = {k_bic}); dashed = k = 3", loc="left")
fig_show(fig, "gmm_histogram_bic", f"Surface density of the {len(sm)} cores: histogram coloured by the fibrosis grade used (scheme {SCHEME}) with the Gaussian-mixture components fitted to the IPF cores (k = 3, scaled to counts per bin; analogue of Extended Data Fig. 1c of Zheng, Schupp et al.) and BIC over k = 1..5. Grades are per core, so the figure is independent of the sketch ({NOTE} is used only for the nuclei counts below).")

# %%
fig, ax = plt.subplots(figsize=(7.5, 4))
d_ = cores.reset_index().assign(fibrosis_grade=lambda d: pd.Categorical(d.fibrosis_grade, LEVELS, ordered=True))
sns.stripplot(data=d_, x="fibrosis_grade", y="SD", hue="fibrosis_grade", palette=GCOL, size=7, jitter=0.15, ax=ax, legend=False, edgecolor="white", linewidth=0.5)
ax.set_xlabel(""); ax.set_ylabel("surface density"); ax.set_title("Surface density per core by fibrosis grade", loc="left")
fig_show(fig, "surface_density_by_grade", "Per-core surface density by fibrosis grade (one point per core).")

# %% [markdown]
# ## Grades, colours and the continuous fibrosis score
#
# `fibrosis_grade` is an ordered categorical (Control < Mild < Intermediate < Advanced) with its colour column `fibrosis_grade_color` (Control = Control group colour `#3264B9`, then three increasingly intense purple shades towards and beyond the IPF group colour `#C669FF`; recorded in the design yaml, `fibrosis_progression.grade_colors`).
# `fibrosis_score = 1 - (SD - SD_min) / (SD_max - SD_min)` over all 54 cores (0 = healthiest control core, 1 = most fibrotic core). The per-core grade is also written into the sample sheet (`meta_FibrosisGrade`, `meta_FibrosisScore`).

# %%
smin, smax = sm.SD.min(), sm.SD.max()
cores["fibrosis_score"] = 1 - (cores.SD - smin) / (smax - smin)
g_map = cores.fibrosis_grade.to_dict(); s_map = cores.fibrosis_score.to_dict()
sn = adata.obs.sampleName.astype(str)
adata.obs["fibrosis_grade"] = pd.Categorical(sn.map(g_map), categories=LEVELS, ordered=True)
adata.obs["fibrosis_grade_color"] = adata.obs.fibrosis_grade.astype(str).map(GCOL).values
adata.obs["fibrosis_score"] = sn.map(s_map).astype(float).values
for nm_, col_ in (("fibrosis_grade_gmm_k3", "grade_gmm"), ("fibrosis_grade_paper_matched", "grade_paper")):
    adata.obs[nm_] = pd.Categorical(sn.map(cores[col_].to_dict()), categories=LEVELS, ordered=True)
    adata.obs[nm_ + "_color"] = adata.obs[nm_].astype(str).map(GCOL).values
adata.uns["fibrosis_grade_colors"] = [GCOL[g] for g in LEVELS]
assert adata.obs.fibrosis_grade.notna().all()
print(adata.obs.groupby("fibrosis_grade", observed=True).agg(nuclei=("sampleName", "size"), cores=("sampleName", "nunique")))

# sample sheet: add the per-core grade (design/ sample sheet is the single record)
sheet = DESIGN_YAML.parent / design["samples_sheet"]
raw = pd.read_csv(sheet, dtype=str, keep_default_na=False)
raw["meta_FibrosisGrade"] = raw.sampleName.map(g_map).fillna("")
raw["meta_FibrosisGrade_gmm_k3"] = raw.sampleName.map(cores.grade_gmm.to_dict()).fillna("")
raw["meta_FibrosisGrade_paper_matched"] = raw.sampleName.map(cores.grade_paper.to_dict()).fillna("")
raw["meta_FibrosisScore"] = raw.sampleName.map(lambda s: f"{s_map[s]:.4f}" if s in s_map else "")
raw.to_csv(sheet, index=False); print("sample sheet updated:", sheet.name, "->", [c for c in raw.columns if c.startswith("meta_Fibrosis")])

# record the fit in the design yaml (single line, text replace keeps the comments of the file)
txt = DESIGN_YAML.read_text()
res = ("gmm_result: \"" + f"{len(ipf)} IPF cores, BIC-selected k = {k_bic} (BIC {', '.join(f'k{r.k}: {r.BIC:.1f}' for r in bic.itertuples())}); GMM k = 3 cores per grade "
       + ", ".join(f"{g} {int(cores.groupby('grade_gmm').size().get(g, 0))}" for g in LEVELS) + "; count-matched cut-offs "
       + f"Mild > {cut_mi:.5f} >= Intermediate > {cut_ia:.5f} >= Advanced give " + ", ".join(f"{g} {int(cores.groupby('grade_paper').size().get(g, 0))}" for g in LEVELS)
       + f"; grade used: {SCHEME}; fitted {datetime.date.today().isoformat()}, status pending analyst confirmation\"")
txt2 = re.sub(r'^(  )gmm_result:.*$', lambda m: m.group(1) + res, txt, flags=re.M)
DESIGN_YAML.write_text(txt2); print(res)

# %%
# nuclei per grade on the sketch and per-core table
per_core = (adata.obs.groupby("sampleName", observed=True).size().rename("nuclei_in_sketch").to_frame()
            .join(cores[["sample_group", "meta_Subject", "SD", "fibrosis_grade", "fibrosis_score", "post_max"]]).reset_index()
            .sort_values("SD", ascending=False))
table_show(per_core.rename(columns={"SD": "surface_density", "post_max": "mixture_posterior"}), "per_core_grades",
           f"Per-core surface density, fibrosis grade, continuous fibrosis score (0 = healthiest, 1 = most fibrotic), mixture posterior of the assigned component and nuclei in the sketch ({NOTE}).")
per_core.to_csv(V2WORK / "fibrosis_grades_per_core.csv", index=False)

# %% [markdown]
# ## Save to the geosketch object

# %%
adata.uns["fibrosis_grade_fit"] = json.dumps(dict(k_bic=k_bic, k_gmm=3, scheme=SCHEME, cutoffs=[float(cut_mi), float(cut_ia)], n_ipf_cores=int(len(ipf)),
        counts={g: int(cnt.cores[g]) for g in LEVELS}, counts_gmm={g: int(cores.groupby("grade_gmm").size().get(g, 0)) for g in LEVELS}, paper_counts=EXPECT, bic={int(r.k): float(r.BIC) for r in bic.itertuples()}))
sec = json.loads(adata.uns.get("sections_run", "[]")); adata.uns["sections_run"] = json.dumps(sec + ["02fp_01_fibrosis_grades"])
check_conventions(adata)
save_latest(adata, design, ROOT, "geosketch" if use_gs else "full", "02_fibrosis_progression/01_fibrosis_grades.ipynb")
