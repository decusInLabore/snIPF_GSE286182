# title: Design, samples and patient metadata
# %% [markdown]
# # Design, samples and patient metadata
#
# This chapter loads the design file `design/SNIPF632.design.yaml`, the sample sheet `design/SNIPF632.samples.csv`
# (one row per lung core, with the patient metadata and the microCT surface density of each core) and the sample colour sheet.
# It also shows the full source of the project helper functions used in every chapter.
#
# **Dataset**: GEO GSE286182, 514,988 nuclei from 54 lung cores (30 control cores from 10 donors, 24 IPF cores from 9 patients),
# 10x Chromium 3' v3.1 single-nucleus RNA-seq (Adams, Schupp et al., bioRxiv 2025.06.10.658504). A **core** is the unit of analysis
# (`sampleName`, one core = one batch). The counts are re-extracted from the GEO Seurat object in chapter 03.

# %% [markdown]
# ## Project helper functions
#
# The cell below contains the complete helper library (`lib/snipf632.py`): the house report helpers (numbering, legends,
# drop-downs, tables), the figure style, the single-cell base functions and the project utilities. Running it writes
# the library file used by all other chapters.

# %%
%%writefile ../lib/snipf632.py
#@@SNIPF632_LIB@@

# %%
import importlib, snipf632; importlib.reload(snipf632); from snipf632 import *
design, samples = setup_chapter("01_setup_design.ipynb")

# %% [markdown]
# ## Design parameters

# %%
import yaml
flat = pd.DataFrame([(k, json.dumps(v) if isinstance(v, (list, dict)) else v) for k, v in __import__("snipf632")._walk(design)
                     if not k.startswith("decisions")], columns=["parameter", "value"])
show(rn_tables_init())
table_show(flat, "design_parameters", "Parameters of the design file <code>SNIPF632.design.yaml</code> (flattened). "
           "Every analysis chapter records the parameters it actually used.")
table_show(pd.DataFrame(design["decisions"]), "design_decisions", "Analyst decisions recorded in the design file.")

# %% [markdown]
# ## Sample sheet and patient metadata
#
# One row per core: `limsID` is the GEO `Sample.ID`, `meta_Libraries` the sequencing libraries of the core, `meta_SurfaceDensity` and
# `meta_PercentTissue` the microCT measures (surface density is the local fibrosis measure used for the fibrosis grades), `meta_GEO_nuclei`
# the number of nuclei in the GEO object.

# %%
sheet_all = pd.read_csv(REPO / "design" / "SNIPF632.samples.csv")
table_show(sheet_all.drop(columns=[c for c in ["path"] if c in sheet_all]), "sample_sheet",
           f"Sample sheet: {len(sheet_all)} cores, {int(sheet_all['include'].sum())} included. Columns <code>meta_*</code> are the patient and core metadata.")
sm = samples.assign(meta_Age=pd.to_numeric(samples["meta_Age"], errors="coerce"), meta_SurfaceDensity=pd.to_numeric(samples["meta_SurfaceDensity"]),
                    meta_GEO_nuclei=pd.to_numeric(samples["meta_GEO_nuclei"]))
summ = (sm.groupby("sample_group").agg(cores=("sampleName", "size"), subjects=("meta_Subject", "nunique"),
        female=("meta_Sex", lambda x: int((x == "female").sum())), male=("meta_Sex", lambda x: int((x == "male").sum())),
        median_age=("meta_Age", "median"), min_age=("meta_Age", "min"), max_age=("meta_Age", "max"),
        median_surface_density=("meta_SurfaceDensity", "median"), nuclei_GEO=("meta_GEO_nuclei", "sum")).reset_index())
table_show(summ, "cohort_summary", "Cohort summary of the included cores per sample group.")

# %%
import seaborn as sns, matplotlib.pyplot as plt
cols = pd.read_csv(design["conventions"]["colour_sheet"] if Path(design["conventions"]["colour_sheet"]).is_absolute()
                   else ROOT / design["conventions"]["colour_sheet"])
gcol = cols.drop_duplicates("sample_group").set_index("sample_group")["groupColor"]
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
sm_ = sm.sort_values("meta_SurfaceDensity", ascending=False)
axes[0].bar(range(len(sm_)), sm_.meta_SurfaceDensity, color=[gcol[g] for g in sm_.sample_group])
axes[0].set_xticks(range(len(sm_))); axes[0].set_xticklabels(sm_.sampleName, rotation=90, fontsize=5)
axes[0].set_ylabel("microCT surface density"); axes[0].set_title("Surface density per core", loc="left")
sns.stripplot(data=sm, x="sample_group", y="meta_Age", hue="meta_Sex", palette={"female": "#C669FF", "male": "#3264B9"}, ax=axes[1], size=6, jitter=0.2)
axes[1].set_title("Age and sex per core", loc="left"); axes[1].set_xlabel(""); axes[1].set_ylabel("age (years)")
fig_show(fig, "cohort_overview", "Left: microCT surface density of the 54 cores, coloured by sample group. Right: age and sex of the donors (one point per core).")

# %% [markdown]
# ## Sample colours
#
# Each sample group has one base colour from the Crick palette; every sample is a shade of its group colour
# (`design/sample.name.and.group.colors.csv`).

# %%
cs = cols.copy()
fig, ax = plt.subplots(figsize=(14, 3.2))
for gi, (g, d) in enumerate(cs.groupby("sample_group", sort=False)):
    for i, r in enumerate(d.itertuples()):
        ax.add_patch(plt.Rectangle((i, -gi), 0.95, 0.9, color=r.sampleColor))
    ax.text(-0.5, -gi + 0.45, g, ha="right", va="center", fontsize=10)
ax.set_xlim(-6, cs.groupby("sample_group").size().max() + 1); ax.set_ylim(-len(cs.sample_group.unique()) + 0.8, 1.1)
ax.axis("off"); ax.set_title("Sample colours (shades of the group colour)", loc="left")
fig_show(fig, "sample_colours", "Sample colours: one tile per sample, ordered as in the colour sheet; each group uses shades of "
         "its base colour (Control #3264B9, IPF #C669FF).")
table_show(cs, "sample_colours_table", "Sample and group colours (hex) used in all figures.")
