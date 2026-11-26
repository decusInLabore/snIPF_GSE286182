# title: Compartments and model inputs
# %% [markdown]
# # METAFlux 1: compartments, fractions and model inputs
#
# **METAFlux** (Huang et al. 2023, *Nat Commun* 14:4883) turns gene expression into metabolic reaction activity scores
# (Human1 gene-protein-reaction rules) that bound the reaction fluxes; a quadratic program (OSQP) then predicts the fluxes
# under a nutrient profile (**medium**). In single-cell data the **community model** merges the networks of several cell
# groups, which share one nutrient reservoir and are weighted by their **fractions**. Stratified bootstrap resampling of the
# nuclei gives the uncertainty of each group's mean expression.
#
# Design (analyst decisions 2026-11-24, design file section `metaflux`; skill `sc-metaflux-community-flux`):
#
# * **one community model per lung core** (54 cores from 19 subjects); per-core flux scores are compared between IPF and
#   Control at **subject level** (primary) and core level (sensitivity), and along the fibrosis grades (chapter 4);
# * **five compartments** as cell groups: Epithelial, Endothelial and Stromal from the author lineage, the immune lineage
#   split into Myeloid and Lymphoid; the cycling mixed immune cluster `Assorted_CC` is excluded. A compartment with fewer
#   than 10 nuclei in a core is left out of that core's model; cores with fewer than 100 nuclei are not modelled;
# * medium **human_blood** (package profile for human tissue), 50 stratified bootstraps per core, cube-root normalised
#   flux scores, log-normalised expression (layer `lognorm`, shifted log of the DecontX-corrected counts).
#
# This chapter assigns the compartments, computes the fractions per core and writes the model inputs. The models are solved by
# a Slurm array (`slurm/metaflux_array.sh`, one task per core; R code in `05_metaflux_analysis/R/`).

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Community models need tissue-representative fractions: the geosketch over-samples rare states, so sketch runs are labelled
#   *technical*; fluxes for interpretation come from the full object.
# - METAFlux matches Human1 gene symbols; the share of Human1 metabolic genes found in the data (`metabolic_genes_found`)
#   is checked per core in chapter 2 (expected > 90 %).
#
# Further reading: [METAFlux tutorial](https://github.com/KChen-lab/METAFlux){target="_blank"}
# :::

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("01_metaflux_inputs.ipynb")
import json, gzip, scipy.io, scipy.sparse as sp
import matplotlib.pyplot as plt
MF = design["metaflux"]; T = MF["tests"]
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH)
MODE = "geosketch" if use_gs else "full"
NOTE = (f"geosketch, {adata.n_obs:,} nuclei, technical run" if use_gs else f"full object, {adata.n_obs:,} nuclei")
RUN = ROOT / MF["run_dir"] / (MODE + ("_dev" if DEV else "")); (RUN / "inputs").mkdir(parents=True, exist_ok=True)
COMPS = list(MF["compartments"]); comp_map = {ct: c for c, cts in MF["compartments"].items() for ct in cts}
COMP_COL = dict(zip(COMPS, GROUP_BASE[:len(COMPS)]))
GRP_COL = dict(design["conventions"]["group_colors"])
o = adata.obs
o["mf_compartment"] = o[MF["group_col"]].astype(str).map(comp_map)
unmapped = sorted(set(o[MF["group_col"]].astype(str)) - set(comp_map))
print("run directory:", RUN); print("cell types without compartment (excluded):", unmapped, "| nuclei excluded:", int(o.mf_compartment.isna().sum()))

# %% [markdown]
# ## Compartments

# %%
ct = (o.groupby([MF["group_col"], "mf_compartment"], observed=True).size().rename("nuclei").reset_index()
      .rename(columns={MF["group_col"]: "cell type", "mf_compartment": "compartment"}))
ct["compartment"] = pd.Categorical(ct.compartment, COMPS); ct = ct[ct.nuclei > 0].sort_values(["compartment", "cell type"])
table_show(ct, "metaflux_compartment_map", f"Manuscript cell types (clusterName) of each METAFlux compartment and their number of nuclei ({NOTE}). "
           f"Excluded cell types: {', '.join(unmapped) if unmapped else 'none'}.", init=True)

# %% [markdown]
# ## Compartment fractions per core
#
# Fractions are the observed shares of the compartments among a core's nuclei; compartments with fewer than
# `min_cells_group` nuclei are dropped and the remaining fractions renormalised. Cores with fewer than `min_cells_sample`
# nuclei are not modelled.

# %%
sc, cc, uc = MF["sample_col"], MF["condition_col"], MF["subject_col"]
cnt = pd.crosstab(o[sc].astype(str), o.mf_compartment).reindex(columns=COMPS, fill_value=0)
core = o.groupby(sc, observed=True).agg(condition=(cc, "first"), subject=(uc, "first"), grade=(T["grade_col"], "first"),
                                         surface_density=("meta_SurfaceDensity", "first"))
core.index = core.index.astype(str)
for c_ in ("condition", "subject", "grade"): core[c_] = core[c_].astype(str)
core["surface_density"] = core.surface_density.astype(float)
core["grade_i"] = core.grade.map({g: i for i, g in enumerate(T["grade_levels"])}).astype(int)
core["fibrosis_z"] = -(core.surface_density - core.surface_density.mean()) / core.surface_density.std()   # positive = more fibrotic
keep = cnt.where(cnt >= MF["min_cells_group"], 0)
ok = keep.sum(axis=1) >= MF["min_cells_sample"]
frac = keep.div(keep.sum(axis=1).replace(0, np.nan), axis=0)
summary = (cnt.add_prefix("nuclei_").join(frac.round(4).add_prefix("fraction_")).join(core)
           .assign(modelled=ok, compartments=(keep > 0).sum(axis=1)).reset_index().rename(columns={"index": sc}))
summary.to_csv(RUN / "sample_compartments.csv", index=False)
print(f"cores modelled: {int(ok.sum())} of {len(ok)}; compartments per core:", (keep[ok] > 0).sum(axis=1).value_counts().sort_index().to_dict())
print("modelled cores without each compartment:", (keep[ok] == 0).sum().to_dict())
print("subjects with modelled cores:", core.loc[ok[ok].index].groupby("condition").subject.nunique().to_dict())
table_show(summary, "metaflux_core_fractions", f"Nuclei and model fractions of the compartments per lung core, with diagnosis, subject and fibrosis grade ({NOTE}); "
           f"compartments with < {MF['min_cells_group']} nuclei get fraction 0 (left out of that core's model); cores with < {MF['min_cells_sample']} nuclei are not modelled.")

# %%
fs = frac[ok].join(core).sort_values(["grade_i", "surface_density"], ascending=[True, False])
fig, (ax, ax2) = plt.subplots(2, 1, figsize=(13, 4.8), sharex=True, gridspec_kw=dict(height_ratios=[20, 1], hspace=0.04))
bottom = np.zeros(len(fs))
for c in COMPS:
    ax.bar(range(len(fs)), fs[c].fillna(0), bottom=bottom, color=COMP_COL[c], width=0.9, label=c, edgecolor="none"); bottom += fs[c].fillna(0).values
ax.set_ylabel("compartment fraction"); ax.set_xlim(-0.6, len(fs) - 0.4); ax.set_ylim(0, 1)
ax.legend(ncol=len(COMPS), frameon=False, bbox_to_anchor=(0, 0.995), loc="lower left", borderaxespad=0.2)
ax.set_title("Community weights per lung core", loc="left", pad=30)
GCOL = dict(design["fibrosis_progression"]["grade_colors"])
ax2.bar(range(len(fs)), 1, color=[GCOL[g] for g in fs.grade], width=0.9); ax2.set_yticks([])
ax2.set_xticks(range(len(fs))); ax2.set_xticklabels(fs.index, rotation=90, fontsize=5.5)
fig_show(fig, "metaflux_fractions_per_core", f"Compartment fractions used as METAFlux community weights, one bar per modelled core, ordered by fibrosis grade and surface density "
         f"(left = healthiest); the bar below gives the grade (Control, Mild, Intermediate, Advanced) ({NOTE}).")

# %% [markdown]
# ## Model inputs
#
# Per core: the log-normalised expression (layer `lognorm`) of the nuclei of the modelled compartments (`X.mtx.gz`, genes x
# nuclei), the compartment of each nucleus and the compartment order of the model. `samples.csv` lists the cores for the Slurm
# array with condition, subject and fibrosis grade (inputs of the tests).

# %%
L = adata.layers[MF["layer"]]
X = L.tocsr() if sp.issparse(L) else sp.csr_matrix(L)
genes = adata.var_names.astype(str).tolist(); rows = []
for s in keep.index[ok]:
    present = [c for c in COMPS if keep.loc[s, c] > 0]
    m = ((o[sc].astype(str) == s) & o.mf_compartment.isin(present)).values
    d = RUN / "inputs" / s; d.mkdir(parents=True, exist_ok=True)
    with gzip.open(d / "X.mtx.gz", "wb") as fh:
        scipy.io.mmwrite(fh, X[m].T.tocoo())
    (d / "genes.txt").write_text("\n".join(genes) + "\n")
    (d / "groups.txt").write_text("\n".join(present) + "\n")
    pd.DataFrame({"cell": adata.obs_names[m], "group": o.mf_compartment.values[m]}).to_csv(d / "cells.csv", index=False)
    rows.append(dict(sample=s, condition=core.loc[s, "condition"], batch="", subject=core.loc[s, "subject"], grade=core.loc[s, "grade"],
                     grade_i=int(core.loc[s, "grade_i"]), surface_density=core.loc[s, "surface_density"], fibrosis_z=core.loc[s, "fibrosis_z"],
                     n_cells=int(m.sum()), groups=";".join(present)))
smp = pd.DataFrame(rows); smp.to_csv(RUN / "samples.csv", index=False)
json.dump(dict(medium=MF["medium"], n_bootstrap=MF["n_bootstrap"], seed=MF["seed"], mode=MODE, compartments=COMPS, layer=MF["layer"],
               min_cells_group=MF["min_cells_group"], min_cells_sample=MF["min_cells_sample"], group_col=MF["group_col"],
               sample_col=sc, condition_col=cc, reference=MF["reference"], batch_col=MF["batch_col"], subject_col=uc),
          open(RUN / "run_params.json", "w"), indent=1)
print(f"inputs written for {len(rows)} cores -> {RUN}")
print("array job (from the analysis folder): sbatch --array=1-%d%%%d --export=ALL,RUN_DIR=%s slurm/metaflux_array.sh" % (len(rows), MF["array_parallel"], RUN))
table_show(smp, "metaflux_samples", f"Cores passed to the METAFlux Slurm array (one community model per core) with their compartments ({NOTE}).")
