# title: METAFlux 1: compartments, fractions and model inputs
# %% [markdown]
# # METAFlux 1: compartments, fractions and model inputs
#
# **METAFlux** (Huang et al. 2023, *Nat Commun* 14:4883; github.com/KChen-lab/METAFlux) estimates metabolic fluxes from
# RNA-seq data by flux balance analysis on the human genome-scale model Human1 (13,082 reactions, 8,378 metabolites).
# Gene expression is turned into **metabolic reaction activity scores (MRAS)**, which bound the reaction fluxes; a
# quadratic program (OSQP) maximises biomass under a nutrient-availability profile (**medium**).
#
# In single-cell data METAFlux builds a **community model**: the networks of several cell groups are merged and share
# one nutrient reservoir (the tissue micro-environment), weighted by the **fractions** of the groups. Stratified
# bootstrap resampling of cells gives the uncertainty of the group mean expression.
#
# Design of this analysis (analyst decisions, design file section `metaflux`):
#
# * **one community model per sample** (79 samples: 45 Control, 34 IPF), as in the package's multi-patient pipeline;
#   per-sample flux scores are compared between IPF and Control, adjusted for dataset;
# * **five compartments** as cell groups (Epithelial, Endothelial, Myeloid, Lymphoid, Stromal), the scale used in the
#   article (four groups); a compartment with fewer than 10 cells in a sample is left out of that sample's model;
# * medium **human_blood** (package profile for human tissue), 50 stratified bootstraps per sample, cube-root normalised
#   flux scores (package tutorial).
#
# This chapter assigns compartments, computes their fractions per sample and writes the model inputs. The models are
# solved by a Slurm array (one task per sample, `R/run_metaflux_sample.R`); chapter 2 reports the results.

# %% [markdown]
# ::: {.callout-warning}
# **Technical run on the geosketch.** The 50,000-cell geometric sketch over-samples rare cell states, so the compartment
# fractions used as model weights deviate from the tissue composition. These results test the pipeline; fluxes for
# interpretation come from the full-object run (switch `objects.use_geosketch`, after transfer of the scANVI cell types to
# all cells).
# :::

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("01_metaflux_inputs.ipynb")
import json, gzip, scipy.io, scipy.sparse as sp
import matplotlib.pyplot as plt
MF = design["metaflux"]
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
MODE = "geosketch" if use_gs else "full"
RUN = V2WORK / "metaflux" / MODE; (RUN / "inputs").mkdir(parents=True, exist_ok=True)
comp_map = {ct: comp for comp, cts in MF["compartments"].items() for ct in cts}
COMPS = list(MF["compartments"])
o = adata.obs
unmapped = sorted(set(o[MF["group_col"]].astype(str)) - set(comp_map))
print("cell types without compartment (excluded):", unmapped)
o["mf_compartment"] = o[MF["group_col"]].astype(str).map(comp_map)
COMP_COL = dict(zip(COMPS, ["#E3001A", "#7AB51D", "#3264B9", "#F7A600", "#8A4F9E"]))

# %% [markdown]
# ## Compartments

# %%
ct = (o.groupby([MF["group_col"], "mf_compartment"], observed=True).size().rename("cells").reset_index()
      .rename(columns={MF["group_col"]: "cell type", "mf_compartment": "compartment"}).sort_values(["compartment", "cell type"]))
table_show(ct, "metaflux_compartment_map", f"Cell types of each METAFlux compartment and their number of cells ({NOTE}).", init=True)

# %% [markdown]
# ## Compartment fractions per sample
#
# Fractions are the observed shares of the compartments among a sample's cells; compartments with fewer than
# `min_cells_group` cells are dropped and the remaining fractions renormalised. Samples with fewer than
# `min_cells_sample` cells are not modelled.

# %%
cnt = pd.crosstab(o.sampleName, o.mf_compartment).reindex(columns=COMPS, fill_value=0)
meta = o.groupby("sampleName", observed=True)[["meta_Diagnosis", "meta_Dataset"]].first()
keep = cnt.where(cnt >= MF["min_cells_group"], 0)
ok = keep.sum(axis=1) >= MF["min_cells_sample"]
frac = keep.div(keep.sum(axis=1), axis=0)
summary = (cnt.add_prefix("cells_").join(frac.round(4).add_prefix("fraction_")).join(meta)
           .assign(modelled=ok, compartments=(keep > 0).sum(axis=1)).reset_index())
summary.to_csv(RUN / "sample_compartments.csv", index=False)
print(f"samples modelled: {ok.sum()} of {len(ok)}; compartments per sample:", (keep[ok] > 0).sum(axis=1).value_counts().sort_index().to_dict())
print("samples without each compartment:", (keep[ok] == 0).sum().to_dict())
table_show(summary, "metaflux_sample_fractions", f"Cells and model fractions of the compartments per sample ({NOTE}); "
           f"compartments with < {MF['min_cells_group']} cells get fraction 0 (left out of that sample's model).")

# %%
fs = frac[ok].join(meta).sort_values(["meta_Diagnosis", "Myeloid"])
fig, ax = plt.subplots(figsize=(13, 4.2))
bottom = np.zeros(len(fs))
for c in COMPS:
    ax.bar(range(len(fs)), fs[c], bottom=bottom, color=COMP_COL[c], width=0.9, label=c); bottom += fs[c].values
n_c = (fs.meta_Diagnosis == "Control").sum()
ax.axvline(n_c - 0.5, color="black", lw=1); ax.text(n_c / 2, 1.02, "Control", ha="center"); ax.text(n_c + (len(fs) - n_c) / 2, 1.02, "IPF", ha="center")
ax.set_xticks([]); ax.set_ylabel("compartment fraction"); ax.set_xlim(-0.6, len(fs) - 0.4); ax.set_ylim(0, 1.08)
ax.legend(ncol=5, frameon=False, bbox_to_anchor=(0.5, -0.04), loc="upper center")
fig_show(fig, "metaflux_fractions_per_sample", f"Compartment fractions used as METAFlux community weights, one bar per sample, "
         f"ordered by diagnosis and myeloid fraction ({NOTE}).")

# %% [markdown]
# ## Model inputs
#
# Per sample: the log-normalised expression (CP10K + log1p, layer `lognorm`) of the cells of the modelled compartments
# (`X.mtx.gz`, genes x cells), the compartment of each cell, and the compartment order of the model.

# %%
X = adata.layers["lognorm"].tocsr() if sp.issparse(adata.layers["lognorm"]) else sp.csr_matrix(adata.layers["lognorm"])
genes = adata.var_names.astype(str).tolist()
rows = []
for s in keep.index[ok]:
    present = [c for c in COMPS if keep.loc[s, c] > 0]
    m = ((o.sampleName == s) & o.mf_compartment.isin(present)).values
    d = RUN / "inputs" / s; d.mkdir(parents=True, exist_ok=True)
    with gzip.open(d / "X.mtx.gz", "wb") as fh:
        scipy.io.mmwrite(fh, X[m].T.tocoo())
    (d / "genes.txt").write_text("\n".join(genes) + "\n")
    (d / "groups.txt").write_text("\n".join(present) + "\n")
    pd.DataFrame({"cell": adata.obs_names[m], "group": o.mf_compartment.values[m]}).to_csv(d / "cells.csv", index=False)
    rows.append(dict(sample=s, diagnosis=meta.loc[s, "meta_Diagnosis"], dataset=meta.loc[s, "meta_Dataset"], n_cells=int(m.sum()),
                     groups=";".join(present)))
pd.DataFrame(rows).to_csv(RUN / "samples.csv", index=False)
json.dump(dict(medium=MF["medium"], n_bootstrap=MF["n_bootstrap"], seed=MF["seed"], mode=MODE, compartments=COMPS,
               min_cells_group=MF["min_cells_group"], min_cells_sample=MF["min_cells_sample"]), open(RUN / "run_params.json", "w"), indent=1)
print(f"inputs written for {len(rows)} samples -> {RUN}")
print("array job: sbatch --array=1-%d%%%d --export=ALL,RUN_DIR=%s slurm/metaflux_array.sh" % (len(rows), MF["array_parallel"], RUN))
