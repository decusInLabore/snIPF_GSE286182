# title: Community nutrient exchange
# %% [markdown]
# # METAFlux 2: community nutrient exchange
#
# One METAFlux community model was solved per lung core (Slurm array `slurm/metaflux_array.sh`; functions in
# `R/metaflux_tools.R`). This chapter collects the results, reports run statistics and analyses the **exchange of
# metabolites between each core's community and the medium** (`external_medium` reactions of Human1). Negative flux scores
# mean **uptake**, positive scores **release**. Flux scores are relative, cube-root normalised means over 50 bootstraps.
#
# **Tests** (IPF vs Control, per exchange reaction with non-zero flux in at least half of the cores):
#
# * **primary, subject level**: core flux scores averaged per subject, OLS `flux ~ sample_group` (n = subjects, 10 Control vs 9 IPF);
# * **sensitivity, core level**: OLS `flux ~ sample_group` with cores as replicates (cores of one subject are correlated, so
#   p-values are optimistic).
#
# Benjamini-Hochberg FDR over metabolites, separately for each level. No batch term (one dataset).

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("02_metaflux_community.ipynb")
import json
import matplotlib.pyplot as plt, seaborn as sns
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from matplotlib.colors import LinearSegmentedColormap
MF = design["metaflux"]; REF = MF["reference"]; PCUT = MF["padj_cut"]
use_gs = geosketch_mode(design, USE_GEOSKETCH); MODE = "geosketch" if use_gs else "full"
RUN = ROOT / MF["run_dir"] / (MODE + ("_dev" if DEV else ""))
NOTE = "geosketch, technical run" if use_gs else "full object"
GRP_COL = dict(design["conventions"]["group_colors"]); CMAP = LinearSegmentedColormap.from_list("crick_div", HEATMAP_DIVERGING)
smp = pd.read_csv(RUN / "samples.csv", dtype={"sample": str, "subject": str}); RUN_REF = str(RUN)
OTHER = [c for c in smp.condition.unique() if c != REF][0]
print(MODE, "|", len(smp), "cores with inputs |", RUN)

def lm_tests(mat, meta, level, min_n=3):
    """mat: cores x features; meta: index core, columns condition, subject. level 'subject' averages cores per subject first."""
    if level == "subject":
        sub = meta.subject.reindex(mat.index)
        mat = mat.groupby(sub).mean(); cond = meta.groupby("subject").condition.first().reindex(mat.index)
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
    return r.sort_values("p").reset_index(drop=True)

# %% [markdown]
# ## Reference tables (Human1 in METAFlux)

# %%
%%R -i RUN_REF
suppressMessages(library(METAFlux))
H <- METAFlux:::Hgem
data(nutrient_lookup_files); data(human_blood)
write.csv(data.frame(reaction = H$Reaction, pathway = H$pathway), file.path(RUN_REF, "reference_reactions.csv"), row.names = FALSE)
ex <- data.frame(reaction = nutrient_lookup_files$ID, equation = nutrient_lookup_files$EQUATION)
write.csv(ex, file.path(RUN_REF, "reference_exchange.csv"), row.names = FALSE)
write.csv(human_blood, file.path(RUN_REF, "medium_human_blood.csv"), row.names = FALSE)
cat("METAFlux", as.character(packageVersion("METAFlux")), "| reactions:", length(H$Reaction), "| pathways:", length(unique(H$pathway)),
    "| exchange:", nrow(ex), "| medium:", nrow(human_blood), "\n")

# %%
rref = pd.read_csv(RUN / "reference_reactions.csv")
exref = pd.read_csv(RUN / "reference_exchange.csv")
exref["metabolite"] = exref.equation.str.replace(r"\[s\]\s*<=>.*$", "", regex=True).str.strip()
medium = pd.read_csv(RUN / "medium_human_blood.csv")
exref["in_medium"] = exref.reaction.isin(medium.reaction_name)
MET = exref.set_index("reaction").metabolite; MEDIUM_NAME = medium.set_index("reaction_name").metabolite
print(int(exref.in_medium.sum()), "exchange reactions are in the medium")

# %% [markdown]
# ## Runs

# %%
info, missing = [], []
for s in smp["sample"]:
    f = RUN / "samples" / s / "run_info.json"
    if not f.exists(): missing.append(s); continue
    j = json.load(open(f)); info.append(dict(sample=s, compartments=len(j["groups"]), groups=";".join(j["groups"]),
                                            nuclei=sum(j["n_cells"].values()), bootstraps=j["n_boot"], minutes=round(j["minutes"], 1),
                                            metabolic_genes_found_pct=j["metabolic_genes_found"]))
info = pd.DataFrame(info).merge(smp[["sample", "condition", "subject", "grade"]], on="sample")
print(f"models solved: {len(info)} of {len(smp)}; missing (not finished / failed): {missing}")
print(f"run time per core: median {info.minutes.median():.0f} min (range {info.minutes.min():.0f}-{info.minutes.max():.0f}); "
      f"metabolic genes found: {info.metabolic_genes_found_pct.min():.1f}-{info.metabolic_genes_found_pct.max():.1f} %")
print("median minutes by number of compartments:", info.groupby("compartments").minutes.median().round(0).to_dict())
table_show(info, "metaflux_runs", f"METAFlux runs: one community model per lung core with its compartments, nuclei, bootstraps, run time and the share of Human1 metabolic genes found ({NOTE}). "
           f"Cores without a finished model: {', '.join(missing) if missing else 'none'}.", init=True)

# %% [markdown]
# ## Collect fluxes
#
# Exchange reactions of the community and of each compartment, and per compartment the mean absolute flux score of the
# reactions of each Human1 pathway (used in chapters 3 and 4).

# %%
pw = rref.set_index("reaction").pathway
ex_rows, pw_rows = [], []
for s in info["sample"]:
    d = pd.read_csv(RUN / "samples" / s / "flux_summary.csv.gz")
    e = d[(d.group == "community") | d.reaction.str.startswith("internal_medium ")].copy()
    e["exchange"] = e.reaction.str.replace(r"^internal_medium ", "", regex=True)
    ex_rows.append(e[["sample", "group", "exchange", "flux_mean", "cbrt_mean", "cbrt_sd"]])
    r = d[(d.group != "community") & ~d.reaction.str.startswith("internal_medium ")].copy()
    r["pathway"] = r.reaction.map(pw)
    r = r[r.pathway.notna() & (r.pathway != "Exchange/demand reactions")]
    pw_rows.append(r.assign(abs_cbrt=r.cbrt_mean.abs()).groupby(["sample", "group", "pathway"], as_index=False)
                   .agg(mean_abs_cbrt=("abs_cbrt", "mean"), n_reactions=("abs_cbrt", "size")))
EX = pd.concat(ex_rows); PW = pd.concat(pw_rows)
EX["sample"] = EX["sample"].astype(str); PW["sample"] = PW["sample"].astype(str)
EX["metabolite"] = EX.exchange.map(MET); EX["in_medium"] = EX.exchange.isin(medium.reaction_name)
EX.to_csv(RUN / "agg_exchange.csv.gz", index=False); PW.to_csv(RUN / "agg_pathway.csv.gz", index=False)
print("exchange rows:", EX.shape, "| pathway rows:", PW.shape)

# %% [markdown]
# ## Community uptake and release of the medium nutrients

# %%
meta = info.set_index("sample")[["condition", "subject", "grade"]]
com = EX[EX.group == "community"].pivot_table(index="sample", columns="exchange", values="cbrt_mean")
active = com.columns[(com.abs() > 1e-6).mean() >= 0.5]
print(f"exchange reactions with non-zero community flux in >= 50% of cores: {len(active)} of {com.columns.size}")
LV = design["metaflux"]["tests"]["grade_levels"]
order = meta.assign(g=pd.Categorical(meta.grade, LV, ordered=True)).sort_values(["condition", "g", "subject"]).index
med_active = [r for r in active if r in MEDIUM_NAME.index]
hm = com.loc[order, med_active].T; hm.index = [MEDIUM_NAME[r] for r in hm.index]
hm = hm.loc[hm.abs().mean(axis=1).sort_values(ascending=False).index]
lim = np.nanpercentile(np.abs(hm.values), 98)
fig, ax = plt.subplots(figsize=(13, max(4, 0.22 * len(hm))))
sns.heatmap(hm, cmap=CMAP, center=0, vmin=-lim, vmax=lim, xticklabels=False, cbar_kws=dict(label="flux score (cube root)"), ax=ax)
n_c = (meta.loc[order].condition == REF).sum(); ax.axvline(n_c, color="black", lw=1.2)
ax.set_title(f"{REF} (n = {n_c} cores) | {OTHER} (n = {len(order) - n_c} cores)", loc="left", fontsize=10); ax.set_xlabel("lung cores")
fig_show(fig, "metaflux_community_medium_heatmap", f"Community exchange of the medium nutrients per lung core (blue: uptake, red: release); cores ordered by diagnosis, fibrosis grade "
         f"and subject; nutrients ordered by mean absolute flux ({NOTE}).")

# %% [markdown]
# ## IPF vs Control

# %%
res_s = lm_tests(com[active], meta, "subject"); res_c = lm_tests(com[active], meta, "core")
res = res_s.merge(res_c[["feature", "effect", "p", "padj", "direction"]], on="feature", how="outer", suffixes=("", "_core"))
res.insert(1, "metabolite", res.feature.map(MET)); res.insert(2, "in_medium", res.feature.isin(medium.reaction_name))
res = res.sort_values("p").reset_index(drop=True)
res.to_csv(RUN / "community_exchange_tests.csv", index=False)
print("subject level:", res_s.direction.value_counts().to_dict(), "| core level:", res_c.direction.value_counts().to_dict())
table_show(res.rename(columns={"feature": "exchange reaction"}), "metaflux_community_tests",
           f"Community exchange flux per metabolite, {OTHER} vs {REF}: primary subject-level test (cores averaged per subject; OLS flux ~ sample_group; effect = {OTHER} - {REF} "
           f"on the cube-root flux scale, negative = more uptake / less release in {OTHER}; BH) and the core-level sensitivity test (suffix _core) ({NOTE}).")

# %%
def volcano(r, title, base, text, lab="metabolite"):
    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    col = r.direction.map({f"higher in {OTHER}": DE_UP, f"lower in {OTHER}": DE_DOWN}).fillna(NS_GREY)
    ax.scatter(r.effect, -np.log10(r.p), c=col, s=14, lw=0)
    for _, x in r.head(15).iterrows(): ax.annotate(str(x[lab])[:28], (x.effect, -np.log10(x.p)), fontsize=6.5, xytext=(3, 2), textcoords="offset points")
    ax.axvline(0, color="#999999", lw=0.6, ls="--"); ax.set_xlabel(f"effect {OTHER} - {REF} (cube-root flux score)"); ax.set_ylabel("-log10 p")
    ax.set_title(title, loc="left")
    fig_show(fig, base, text)
rs = res_s.assign(metabolite=res_s.feature.map(MET)); rc = res_c.assign(metabolite=res_c.feature.map(MET))
volcano(rs, f"Community exchange, {OTHER} vs {REF} (subject level)", "metaflux_community_volcano_subject",
        f"Community exchange fluxes, {OTHER} vs {REF}, primary subject-level test: effect and p-value per metabolite; red / blue: padj < {PCUT} (higher / lower in {OTHER}); top 15 labelled ({NOTE}).")
volcano(rc, f"Community exchange, {OTHER} vs {REF} (core level, sensitivity)", "metaflux_community_volcano_core",
        f"Community exchange fluxes, {OTHER} vs {REF}, core-level sensitivity test (cores as replicates; optimistic p-values): effect and p-value per metabolite; red / blue: padj < {PCUT}; top 15 labelled ({NOTE}).")

# %%
key = ["Glucose", "Lactate", "Glutamine", "O2", "Arginine", "Serine", "Glycine", "Proline"]
inv = {v: k for k, v in MEDIUM_NAME.items()}
feats = [inv[k] for k in key if k in inv and inv[k] in com.columns]
feats += [f for f in res.feature.head(8) if f not in feats]
subj = com.groupby(meta.subject.reindex(com.index)).mean(); scond = meta.groupby("subject").condition.first()
items = []
for f in feats:
    d = meta.join(com[f].rename("flux")).reset_index()
    ds = pd.DataFrame({"flux": subj[f], "condition": scond.reindex(subj.index)}).reset_index()
    fig, ax = plt.subplots(figsize=(4.4, 3.8))
    sns.boxplot(data=ds, x="condition", y="flux", order=[REF, OTHER], palette=GRP_COL, showfliers=False, ax=ax, boxprops=dict(alpha=0.5))
    sns.stripplot(data=d, x="condition", y="flux", order=[REF, OTHER], color="#BEBEBE", size=2.5, ax=ax, jitter=0.25)
    sns.stripplot(data=ds, x="condition", y="flux", order=[REF, OTHER], color="black", size=4, ax=ax, jitter=0.1)
    ax.axhline(0, color="#999999", lw=0.6, ls="--"); name = MET.get(f, f)
    r = res.set_index("feature").reindex([f]).iloc[0]
    ax.set_title(f"{name}\nsubject-level padj = {r.padj:.2g}" if pd.notna(r.padj) else name, loc="left", fontsize=9); ax.set_xlabel(""); ax.set_ylabel("flux score (cube root)")
    base = f"metaflux_community_box_{safe(name)}"; rn_save_fig(fig, base, dpi=120); plt.close(fig)
    items.append(dict(label=name, base=base, text=f"Community exchange flux of {name} (negative: uptake): boxes and black points = subject means, grey points = cores ({NOTE})."))
show(rn_dropdown_figures("metaflux_community_boxplots", items, prompt="Metabolite:"))

# %% [markdown]
# ## Community glucose uptake and compartment composition
#
# In the METAFlux article, glucose uptake of the tumour micro-environment correlated with myeloid infiltration. Here the
# community glucose flux of each core is plotted against the compartment fractions of its model (on the geosketch these
# fractions are distorted).

# %%
fr = pd.read_csv(RUN / "sample_compartments.csv", dtype={MF["sample_col"]: str}).set_index(MF["sample_col"])
gl = inv.get("Glucose")
if gl in com.columns:
    comps = list(MF["compartments"])
    fig, axs = plt.subplots(1, len(comps), figsize=(3.1 * len(comps), 3.1), sharey=True)
    for ax, c in zip(axs, comps):
        d = meta.join(com[gl].rename("glucose")).join(fr[f"fraction_{c}"].rename("fraction"))
        for dx in (REF, OTHER):
            dd = d[d.condition == dx]; ax.scatter(dd.fraction, dd.glucose, s=12, color=GRP_COL[dx], label=dx)
        rho = d[["fraction", "glucose"]].corr(method="spearman").iloc[0, 1]
        ax.set_title(f"{c} (rho {rho:.2f})", fontsize=9, loc="left"); ax.set_xlabel("fraction")
    axs[0].set_ylabel("community glucose flux"); axs[0].legend(fontsize=7, frameon=False)
    fig_show(fig, "metaflux_glucose_vs_fractions", f"Community glucose exchange flux (negative: uptake) against the compartment fractions of each core's model; Spearman rho over cores ({NOTE}).")
