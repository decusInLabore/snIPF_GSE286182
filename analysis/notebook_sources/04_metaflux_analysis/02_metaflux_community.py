# title: METAFlux 2: community nutrient exchange
# %% [markdown]
# # METAFlux 2: community nutrient exchange
#
# One METAFlux community model was solved per sample (Slurm array, `R/run_metaflux_sample.R`, functions in
# `R/metaflux_tools.R`). This chapter collects the results, reports run statistics and analyses the **exchange of
# metabolites between each sample's community and the medium** (`external_medium` reactions; 1,648 exchange
# reactions of Human1). Negative flux scores mean **uptake**, positive scores **release**. Flux scores are relative and
# cube-root normalised (mean over 50 bootstraps per sample).
#
# Per metabolite, the per-sample scores are compared between IPF and Control with a linear model
# `flux ~ diagnosis + dataset` (Benjamini-Hochberg over metabolites).

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("02_metaflux_community.ipynb")
import json, glob
import matplotlib.pyplot as plt, seaborn as sns
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
MF = design["metaflux"]
use_gs = geosketch_mode(design, USE_GEOSKETCH); MODE = "geosketch" if use_gs else "full"
RUN = V2WORK / "metaflux" / MODE
NOTE = "geosketch, technical run" if use_gs else "full data"
smp = pd.read_csv(RUN / "samples.csv"); RUN_REF = str(RUN)
print(MODE, len(smp), "samples with inputs")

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
cat("reactions:", length(H$Reaction), "| pathways:", length(unique(H$pathway)), "| exchange:", nrow(ex), "| medium:", nrow(human_blood), "\n")

# %%
rref = pd.read_csv(RUN / "reference_reactions.csv")
exref = pd.read_csv(RUN / "reference_exchange.csv")
exref["metabolite"] = exref.equation.str.replace(r"\[s\]\s*<=>.*$", "", regex=True).str.strip()
medium = pd.read_csv(RUN / "medium_human_blood.csv")
exref["in_medium"] = exref.reaction.isin(medium.reaction_name)
MET = exref.set_index("reaction").metabolite; MEDIUM_NAME = medium.set_index("reaction_name").metabolite
print(exref.in_medium.sum(), "exchange reactions are in the medium")

# %% [markdown]
# ## Runs

# %%
info, missing = [], []
for s in smp["sample"]:
    f = RUN / "samples" / s / "run_info.json"
    if not f.exists(): missing.append(s); continue
    j = json.load(open(f)); info.append(dict(sample=s, compartments=len(j["groups"]), groups=";".join(j["groups"]),
                                            cells=sum(j["n_cells"].values()), bootstraps=j["n_boot"], minutes=round(j["minutes"], 1),
                                            metabolic_genes_found_pct=j["metabolic_genes_found"]))
info = pd.DataFrame(info).merge(smp[["sample", "diagnosis", "dataset"]], on="sample")
print(f"models solved: {len(info)} of {len(smp)}; missing: {missing}")
print(f"run time per sample: median {info.minutes.median():.0f} min (range {info.minutes.min():.0f}-{info.minutes.max():.0f})")
table_show(info, "metaflux_runs", f"METAFlux runs: one community model per sample with its compartments, cells, bootstraps and run time ({NOTE}).", init=True)

# %% [markdown]
# ## Collect fluxes
#
# Exchange reactions of the community and of each compartment, and per compartment the mean absolute flux score of the
# reactions of each Human1 pathway (used in chapter 3).

# %%
pw = rref.set_index("reaction").pathway
ex_rows, pw_rows = [], []
for s in info["sample"]:
    d = pd.read_csv(RUN / "samples" / s / "flux_summary.csv.gz")
    # community rows: group "community", reaction = exchange id; compartment rows: "internal_medium <exchange id>"
    e = d[(d.group == "community") | d.reaction.str.startswith("internal_medium ")].copy()
    e["exchange"] = e.reaction.str.replace(r"^internal_medium ", "", regex=True)
    ex_rows.append(e[["sample", "group", "exchange", "flux_mean", "cbrt_mean", "cbrt_sd"]])
    r = d[(d.group != "community") & ~d.reaction.str.startswith("internal_medium ")].copy()
    r["pathway"] = r.reaction.map(pw)
    r = r[r.pathway.notna() & (r.pathway != "Exchange/demand reactions")]
    pw_rows.append(r.assign(abs_cbrt=r.cbrt_mean.abs()).groupby(["sample", "group", "pathway"], as_index=False)
                   .agg(mean_abs_cbrt=("abs_cbrt", "mean"), n_reactions=("abs_cbrt", "size")))
EX = pd.concat(ex_rows); PW = pd.concat(pw_rows)
EX["metabolite"] = EX.exchange.map(MET); EX["in_medium"] = EX.exchange.isin(medium.reaction_name)
EX.to_csv(RUN / "agg_exchange.csv.gz", index=False); PW.to_csv(RUN / "agg_pathway.csv.gz", index=False)
print(EX.shape, PW.shape)

# %% [markdown]
# ## Community uptake and release

# %%
com = EX[EX.group == "community"].pivot_table(index="sample", columns="exchange", values="cbrt_mean")
active = com.columns[(com.abs() > 1e-6).mean() >= 0.5]
print(f"exchange metabolites with non-zero community flux in >= 50% of samples: {len(active)} ({com.columns.size} total)")
meta = info.set_index("sample")[["diagnosis", "dataset"]]
order = meta.sort_values(["diagnosis", "dataset"]).index
med_active = [r for r in active if r in MEDIUM_NAME.index]
hm = com.loc[order, med_active].T; hm.index = [MEDIUM_NAME[r] for r in hm.index]
hm = hm.loc[hm.abs().mean(axis=1).sort_values(ascending=False).index]
lim = np.nanpercentile(np.abs(hm.values), 98)
fig, ax = plt.subplots(figsize=(13, max(4, 0.22 * len(hm))))
sns.heatmap(hm, cmap="RdBu_r", center=0, vmin=-lim, vmax=lim, xticklabels=False, cbar_kws=dict(label="flux score (cube root)"), ax=ax)
n_c = (meta.loc[order].diagnosis == "Control").sum(); ax.axvline(n_c, color="black", lw=1.2)
ax.set_title(f"Control (n={n_c}) | IPF (n={len(order) - n_c})", loc="left", fontsize=10); ax.set_xlabel("samples")
fig_show(fig, "metaflux_community_medium_heatmap", f"Community exchange of the medium nutrients per sample (blue: uptake, red: release), "
         f"samples ordered by diagnosis and dataset; nutrients ordered by mean absolute flux ({NOTE}).")

# %% [markdown]
# ## IPF vs Control

# %%
def test_flux(mat, meta, label):
    rows = []
    for c in mat.columns:
        d = meta.join(mat[c].rename("y")).dropna()
        if d.y.std() == 0 or d.diagnosis.nunique() < 2 or (d.groupby("diagnosis").size() < 3).any(): continue
        m = smf.ols("y ~ C(diagnosis, Treatment('Control')) + C(dataset)", data=d).fit()
        k = [p for p in m.params.index if p.startswith("C(diagnosis")][0]
        rows.append(dict(feature=c, n=len(d), mean_Control=d.y[d.diagnosis == "Control"].mean(), mean_IPF=d.y[d.diagnosis == "IPF"].mean(),
                         effect_IPF=m.params[k], t=m.tvalues[k], p=m.pvalues[k]))
    r = pd.DataFrame(rows)
    r["padj"] = multipletests(r.p, method="fdr_bh")[1] if len(r) else []
    return r.sort_values("p")
res = test_flux(com[active], meta, "community")
res.insert(1, "metabolite", res.feature.map(MET)); res.insert(2, "in_medium", res.feature.isin(medium.reaction_name))
res["direction"] = np.where(res.padj < MF["padj_cut"], np.where(res.effect_IPF > 0, "higher in IPF", "lower in IPF"), "n.s.")
res.to_csv(RUN / "community_exchange_tests.csv", index=False)
print(res.direction.value_counts().to_dict())
table_show(res.rename(columns={"feature": "exchange reaction"}), "metaflux_community_tests",
           f"Community exchange flux per metabolite, IPF vs Control (lm flux ~ diagnosis + dataset; effect = IPF - Control on the "
           f"cube-root flux scale, negative = more uptake / less release in IPF; BH adjusted; {NOTE}).")

# %%
fig, ax = plt.subplots(figsize=(7.5, 5.5))
col = res.direction.map({"higher in IPF": "#B2182B", "lower in IPF": "#2166AC", "n.s.": "#BDBDBD"})
ax.scatter(res.effect_IPF, -np.log10(res.p), c=col, s=14, lw=0)
for _, r in res.head(15).iterrows(): ax.annotate(str(r.metabolite)[:28], (r.effect_IPF, -np.log10(r.p)), fontsize=6.5, xytext=(3, 2), textcoords="offset points")
ax.axvline(0, color="grey", lw=0.6); ax.set_xlabel("effect IPF - Control (cube-root flux score)"); ax.set_ylabel("-log10 p")
fig_show(fig, "metaflux_community_volcano", f"Community exchange fluxes, IPF vs Control: effect and p value per metabolite; red/blue: "
         f"padj < {MF['padj_cut']} (higher / lower in IPF); top 15 labelled ({NOTE}).")

# %%
key = ["Glucose", "Lactate", "Glutamine", "O2", "Arginine", "Serine", "Glycine", "Proline"]
inv = {v: k for k, v in MEDIUM_NAME.items()}
feats = [inv[k] for k in key if k in inv and inv[k] in com.columns] + [f for f in res.feature.head(8) if f not in [inv.get(k) for k in key]]
items = []
for f in feats:
    d = meta.join(com[f].rename("flux")).reset_index()
    fig, ax = plt.subplots(figsize=(4.2, 3.6))
    sns.boxplot(data=d, x="diagnosis", y="flux", order=["Control", "IPF"], palette={"Control": "#7AB51D", "IPF": "#E3001A"}, showfliers=False, ax=ax)
    sns.stripplot(data=d, x="diagnosis", y="flux", order=["Control", "IPF"], hue="dataset", size=3, dodge=False, ax=ax)
    ax.axhline(0, color="grey", lw=0.6); ax.legend(fontsize=6, frameon=False); name = MET.get(f, f)
    r = res.set_index("feature").reindex([f]).iloc[0]
    ax.set_title(f"{name}\npadj = {r.padj:.2g}" if pd.notna(r.padj) else name, loc="left", fontsize=9); ax.set_xlabel(""); ax.set_ylabel("flux score (cube root)")
    base = f"metaflux_community_box_{safe(name)}"; rn_save_fig(fig, base, dpi=120); plt.close(fig)
    items.append(dict(label=name, base=base, text=f"Community exchange flux of {name} per sample (negative: uptake), coloured by dataset ({NOTE})."))
show(rn_dropdown_figures("metaflux_community_boxplots", items, prompt="Metabolite:"))

# %% [markdown]
# ## Community glucose uptake and compartment composition
#
# In the article, glucose uptake of the tumour micro-environment correlated with myeloid infiltration. Here the
# community glucose flux is plotted against the compartment fractions of the models (on the geosketch these fractions
# are distorted).

# %%
fr = pd.read_csv(RUN / "sample_compartments.csv").set_index("sampleName")
gl = inv.get("Glucose")
if gl in com.columns:
    comps = list(MF["compartments"])
    fig, axs = plt.subplots(1, len(comps), figsize=(3.1 * len(comps), 3.1), sharey=True)
    for ax, c in zip(axs, comps):
        d = meta.join(com[gl].rename("glucose")).join(fr[f"fraction_{c}"].rename("fraction"))
        for dx, cc in [("Control", "#7AB51D"), ("IPF", "#E3001A")]:
            dd = d[d.diagnosis == dx]; ax.scatter(dd.fraction, dd.glucose, s=12, color=cc, label=dx)
        rho = d[["fraction", "glucose"]].corr(method="spearman").iloc[0, 1]
        ax.set_title(f"{c}  (rho {rho:.2f})", fontsize=9, loc="left"); ax.set_xlabel("fraction")
    axs[0].set_ylabel("community glucose flux"); axs[0].legend(fontsize=7, frameon=False)
    fig_show(fig, "metaflux_glucose_vs_fractions", f"Community glucose exchange flux (negative: uptake) against the compartment fractions "
             f"of each sample's model; Spearman rho ({NOTE}).")
