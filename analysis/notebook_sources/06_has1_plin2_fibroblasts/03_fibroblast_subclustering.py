# title: Fibroblast compartment subclustering
# %% [markdown]
# # Fibroblast compartment: subset, re-embedding and subclusters
#
# The four manuscript fibroblast types (`Fibroblast_Alveolar`, `_Adventitial`, `_Airway`, `_Fibrotic`) are taken from the project object, with
# `Pericyte_Alveolar`, `SMC_Vascular` and `SMC_Airway` as a mural **outgroup** (used for reference in marker and score plots only).
# A kNN graph is built on the integrated latent space `X_scANVI_none` **of the fibroblast nuclei only**, Leiden is swept over resolutions 0.2–1.5,
# and a fibroblast sub-UMAP is computed **for display only**. The project object is read only: `X_umap` and all other `obsm` entries stay untouched,
# and no column is written to the h5ad. Results are written as tables keyed by cell id.
#
# The question for this chapter: does any subcluster (at any resolution) carry a HAS1-high / subpleural, PLIN2+ / lipofibroblast,
# inflammatory-adventitial or NF-kB/AP-1 programme, and is it supported by several subjects rather than one donor?
#
# | step | method |
# |---|---|
# | graph | `sc.pp.neighbors` on `X_scANVI_none`, 15 neighbours, fibroblasts only |
# | clusters | Leiden (igraph), resolutions 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5 |
# | selected resolution | finest resolution <= 1.0 at which every subcluster has >= 30 nuclei and >= 3 subjects with >= 5 nuclei each |
# | markers | Wilcoxon on log1p(CP10k) of `decontX_counts`, subcluster vs other fibroblasts, genes detected in >= 1 % of fibroblast nuclei |
# | programmes | `sc.tl.score_genes` (expression-binned control genes) for curated panels; PROGENy and CollecTRI (decoupler ULM) |
# | QC | `scDblFinder_score` / class and `decontX_contamination` per subcluster |
#
# ::: {.callout-important title="Key framing (geosketch pilot)"}
# Discrete **HAS1-high / PLIN2+ fibroblasts** (Habermann et al. 2020) are **not resolvable** in these single-nucleus data: HAS1 is detected in 0.05 % of
# fibroblast nuclei, PLIN2 is partly ambient, no nucleus passes all three evidence lines (0 consensus nuclei) and the reference HAS1-high population comes from
# one donor. The annotation `cta_celltypes_including_HAS1_and_PLIN2_Fibs` carries the top-decile reference-**programme** states `HAS1prog_high_Fibroblast` and
# `PLIN2prog_high_Fibroblast` (analyst decision 2026-11-25), not the published cell types.
# :::

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Re-cluster a compartment on the integrated latent space of that compartment only; global graphs merge rare states into large neighbours.
# - Check every subcluster for donor dominance, doublets and ambient RNA before giving it a biological name.
#
# Further reading: [Clustering](https://www.sc-best-practices.org/cellular_structure/clustering.html){target="_blank"} · [Annotation](https://www.sc-best-practices.org/cellular_structure/annotation.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("03_fibroblast_subclustering.ipynb")
import time, warnings, yaml, hashlib
import scipy.sparse as sp, scanpy as sc, anndata as ad
import matplotlib.pyplot as plt, seaborn as sns
from sklearn.metrics import silhouette_score, adjusted_rand_score
warnings.filterwarnings("ignore")
T0 = time.time()
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
MOD = WORK / "06_has1_plin2_fibroblasts"
OUT = MOD / ("geosketch" if use_gs else "full") / "identification"; OUT.mkdir(parents=True, exist_ok=True)
FIB = ["Fibroblast_Alveolar", "Fibroblast_Adventitial", "Fibroblast_Airway", "Fibroblast_Fibrotic"]
OUTG = ["Pericyte_Alveolar", "SMC_Vascular", "SMC_Airway"]
RES = [0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5]
N_NEIGH, MIN_N, MIN_SUBJ, MIN_PER_SUBJ, RES_MAX = 15, 30, 3, 5, 1.0
DET_DX = 0.5
OBS_KEEP = ["sampleName", "sampleColor", "sample_group", "groupColor", "Subject.ID", "Sex", "Age", "clusterName", "clusterColor", "fibrosis_grade",
            "fibrosis_grade_color", "Surface.Density", "nUMI", "nGene", "percMito", "percUnspliced.v", "total_counts", "n_genes_by_counts",
            "decontX_contamination", "scDblFinder_score", "scDblFinder_class", "Phase", "cta_celltypist_GSE135893", "cta_celltypist_GSE135893_conf",
            "cta_celltypist_HLCA", "cta_celltypist_HLCA_conf", "disease_axis"]
OBS_KEEP = [c for c in OBS_KEEP if c in adata.obs.columns]
ct = adata.obs.clusterName.astype(str)
keep = ct.isin(FIB + OUTG).values
comp = ad.AnnData(X=adata.layers["decontX_counts"][keep].tocsr().astype(np.float32), obs=adata.obs.loc[keep, OBS_KEEP].copy(), var=pd.DataFrame(index=adata.var_names))
comp.layers["counts"] = adata.layers["counts"][keep].tocsr().astype(np.float32)
comp.layers["decontX_counts"] = comp.X.copy()
for k in ["X_scANVI_none", "X_umap"]: comp.obsm[k] = np.asarray(adata.obsm[k])[keep].copy()
comp.obs["compartment"] = np.where(comp.obs.clusterName.astype(str).isin(FIB), "fibroblast", "mural_outgroup")
OBJ = object_paths(design, ROOT)[1 if use_gs else 0]
del adata
sc.pp.normalize_total(comp, target_sum=1e4); sc.pp.log1p(comp)     # X = log1p(CP10k) of decontX counts
cl_col = comp.obs.drop_duplicates("clusterName").set_index("clusterName").clusterColor.astype(str).to_dict()
print(f"compartment: {comp.n_obs:,} nuclei ({NOTE}); " + ", ".join(f"{k} {v:,}" for k, v in comp.obs.clusterName.value_counts().items()))

# %% [markdown]
# ## Graph, Leiden sweep and display UMAP (fibroblasts only)
#
# Per resolution: number of subclusters, smallest subcluster, number of subclusters supported by fewer than 3 subjects (>= 5 nuclei each),
# silhouette width on `X_scANVI_none`, and adjusted Rand index to the next coarser resolution and to the manuscript `clusterName`.

# %%
fib = comp[comp.obs.compartment == "fibroblast"].copy()
sc.pp.neighbors(fib, use_rep="X_scANVI_none", n_neighbors=N_NEIGH, random_state=0)
rows = []; prev = None
for r in RES:
    k = f"fsub_r{r}"
    sc.tl.leiden(fib, resolution=r, key_added=k, flavor="igraph", n_iterations=2, directed=False, random_state=0)
    lab = fib.obs[k].astype(str)
    tab = pd.crosstab(lab, fib.obs["Subject.ID"].astype(str))
    n_subj_ok = (tab >= MIN_PER_SUBJ).sum(1)
    sil = silhouette_score(fib.obsm["X_scANVI_none"], lab, sample_size=min(6000, fib.n_obs), random_state=0) if lab.nunique() > 1 else np.nan
    rows.append(dict(resolution=r, n_subclusters=lab.nunique(), smallest=int(lab.value_counts().min()), n_small_lt30=int((lab.value_counts() < MIN_N).sum()),
                     n_lt3_subjects=int((n_subj_ok < MIN_SUBJ).sum()), max_single_subject_share=round(float((tab.max(1) / tab.sum(1)).max()), 3),
                     silhouette_scANVI=round(float(sil), 4), ARI_vs_coarser=round(adjusted_rand_score(prev, lab), 3) if prev is not None else np.nan,
                     ARI_vs_clusterName=round(adjusted_rand_score(fib.obs.clusterName.astype(str), lab), 3)))
    prev = lab
sweep = pd.DataFrame(rows)
ok = sweep[(sweep.resolution <= RES_MAX) & (sweep.n_small_lt30 == 0) & (sweep.n_lt3_subjects == 0)]
RES_SEL = float(ok.resolution.max()) if len(ok) else RES[0]
sweep["selected"] = sweep.resolution == RES_SEL
fib.obs["fsub"] = pd.Categorical("F" + fib.obs[f"fsub_r{RES_SEL}"].astype(str), categories=[f"F{i}" for i in sorted(fib.obs[f"fsub_r{RES_SEL}"].astype(int).unique())])
FSUB = list(fib.obs.fsub.cat.categories)
fib.obsm["X_umap_project"] = fib.obsm.pop("X_umap")      # project UMAP kept under its own name in this subset copy
sc.tl.umap(fib, min_dist=0.3, random_state=0); fib.obsm["X_umap_fibsub"] = fib.obsm.pop("X_umap")
print(sweep.to_string(index=False)); print(f"selected resolution {RES_SEL} -> {len(FSUB)} subclusters")
show(rn_tables_init())
table_show(sweep, "fib_leiden_sweep", f"Leiden resolution sweep on the fibroblast-only kNN graph (X_scANVI_none, {N_NEIGH} neighbours; {fib.n_obs:,} fibroblast nuclei, {NOTE}). Selected = finest resolution <= {RES_MAX} with every subcluster >= {MIN_N} nuclei and >= {MIN_SUBJ} subjects contributing >= {MIN_PER_SUBJ} nuclei.")

# %%
pal_f = categorical_colors(FSUB)
fig, axs = plt.subplots(1, 3, figsize=(19, 5.6))
embedding_plot(fib, "X_umap_fibsub", "clusterName", "Manuscript fibroblast types", NOTE, palette=cl_col, ax=axs[0])
embedding_plot(fib, "X_umap_fibsub", "fsub", f"Fibroblast subclusters (Leiden r = {RES_SEL})", f"{len(FSUB)} subclusters", palette=pal_f, ax=axs[1])
embedding_plot(fib, "X_umap_fibsub", "sample_group", "Disease", "", palette={"Control": "#3264B9", "IPF": "#C669FF"}, ax=axs[2])
for a in axs: a.set_xlabel("fibroblast sub-UMAP 1"); a.set_ylabel("fibroblast sub-UMAP 2")
xy = fib.obsm["X_umap_fibsub"]
for f_ in FSUB:
    m = (fib.obs.fsub == f_).values; axs[1].text(np.median(xy[m, 0]), np.median(xy[m, 1]), f_, fontsize=8, ha="center", weight="bold")
fig.tight_layout()
fig_show(fig, "fib_subUMAP_clusterName_subclusters", f"Fibroblast sub-UMAP (display only; kNN on X_scANVI_none of the {fib.n_obs:,} fibroblast nuclei, {NOTE}), coloured by manuscript type (clusterColor), Leiden subcluster and disease. The project X_umap is unchanged.")

# %% [markdown]
# ## Subcluster composition: subjects, cores, disease and fibrosis grade

# %%
obs = fib.obs
subj_grp = obs.drop_duplicates("Subject.ID").set_index("Subject.ID").sample_group.astype(str)
comp_rows = []
for f_ in FSUB:
    o = obs[obs.fsub == f_]; vc = o["Subject.ID"].astype(str).value_counts()
    comp_rows.append(dict(subcluster=f_, n_nuclei=len(o), n_subjects=int((vc > 0).sum()), n_subjects_ge5=int((vc >= 5).sum()), n_cores=o.sampleName.nunique(),
                          top_subject=vc.index[0], top_subject_share=round(vc.iloc[0] / len(o), 3), pct_IPF=round(100 * (o.sample_group == "IPF").mean(), 1),
                          **{f"pct_{g}": round(100 * (o.fibrosis_grade.astype(str) == g).mean(), 1) for g in ["Control", "Mild", "Intermediate", "Advanced"]},
                          main_clusterName=o.clusterName.astype(str).value_counts().index[0], pct_main_clusterName=round(100 * o.clusterName.astype(str).value_counts(normalize=True).iloc[0], 1),
                          median_decontX_contamination=round(o.decontX_contamination.median(), 3), mean_decontX_contamination=round(o.decontX_contamination.mean(), 3),
                          median_scDblFinder_score=round(o.scDblFinder_score.median(), 3), pct_scDblFinder_doublet=round(100 * (o.scDblFinder_class.astype(str) == "doublet").mean(), 2),
                          median_nUMI=int(o.nUMI.median()), median_nGene=int(o.nGene.median()), median_percMito=round(o.percMito.median(), 3)))
csum = pd.DataFrame(comp_rows)
for col in ["Subject.ID", "sampleName", "sample_group", "fibrosis_grade", "clusterName"]:
    t = pd.crosstab(obs.fsub, obs[col].astype(str)); t.to_csv(OUT / f"subcluster_by_{safe(col)}_counts.csv")
csum.to_csv(OUT / "subcluster_summary_composition_qc.csv", index=False)
print(csum.to_string(index=False))
table_show(csum, "fib_subcluster_summary", f"Fibroblast subclusters (r = {RES_SEL}, {NOTE}): nuclei, subjects (any / >= 5 nuclei), cores, largest single-subject share, % IPF, % per fibrosis grade, main manuscript type, decontX contamination, scDblFinder score / % doublet calls and library size.")

# %%
tab = pd.crosstab(obs["Subject.ID"].astype(str), obs.fsub, normalize="index")
order = sorted(tab.index, key=lambda s: (subj_grp.get(s), s)); tab = tab.loc[order]
fig, axs = plt.subplots(1, 2, figsize=(16, 5.2), gridspec_kw={"width_ratios": [1.3, 1]})
bot = np.zeros(len(tab))
for f_ in FSUB:
    axs[0].bar(range(len(tab)), tab[f_], bottom=bot, color=pal_f[f_], label=f_, width=0.85); bot += tab[f_].values
axs[0].set_xticks(range(len(tab))); axs[0].set_xticklabels([f"{s} ({subj_grp[s][0]})" for s in tab.index], rotation=70, ha="right", fontsize=7)
axs[0].set_ylabel("fraction of subject's fibroblast nuclei"); axs[0].legend(frameon=False, fontsize=7, bbox_to_anchor=(1.0, 1), loc="upper left")
axs[0].set_title("Subcluster composition per subject", loc="left", fontsize=11)
sh = pd.crosstab(obs.fsub, obs["Subject.ID"].astype(str), normalize="index")[order]
sns.heatmap(sh, cmap="Blues", ax=axs[1], cbar_kws={"label": "share of subcluster"}, xticklabels=True, yticklabels=True)
axs[1].set_xticklabels(axs[1].get_xticklabels(), fontsize=6); axs[1].set_title("Subject share of each subcluster", loc="left", fontsize=11); axs[1].set_xlabel("")
fig.tight_layout()
fig_show(fig, "fib_subcluster_subject_composition", f"Left: subcluster composition per subject (C = Control, I = IPF). Right: share of each subcluster contributed by each subject; a subcluster carried by one subject appears as a single dark cell ({NOTE}).")

# %% [markdown]
# ## Subcluster markers
#
# Wilcoxon rank-sum, each subcluster vs the other fibroblast nuclei, on log1p(CP10k) of the decontX counts (genes detected in >= 1 % of fibroblast nuclei).

# %%
detf = np.asarray((fib.layers["decontX_counts"] >= DET_DX).mean(0)).ravel()
fg = fib[:, detf >= 0.01].copy()
sc.tl.rank_genes_groups(fg, "fsub", method="wilcoxon", pts=True, use_raw=False)
mk = sc.get.rank_genes_groups_df(fg, None)
mk = mk.rename(columns={"group": "subcluster", "names": "gene", "logfoldchanges": "log2FC", "pvals_adj": "padj", "pct_nz_group": "pct_in", "pct_nz_reference": "pct_out"})
mk.to_csv(OUT / "subcluster_markers_wilcoxon.csv.gz", index=False, float_format="%.4g")
top = mk[(mk.padj < 0.05) & (mk.log2FC > 0.5)].sort_values(["subcluster", "scores"], ascending=[True, False]).groupby("subcluster").head(12)
top_str = top.groupby("subcluster").gene.apply(lambda x: ", ".join(x)).reindex(FSUB)
print(top_str.to_string())
del fg
table_show(mk[(mk.padj < 0.05) & (mk.log2FC > 0.5)].sort_values(["subcluster", "scores"], ascending=[True, False]).groupby("subcluster").head(50).round(4),
           "fib_subcluster_markers", f"Top 50 positive markers per fibroblast subcluster (Wilcoxon vs other fibroblasts, padj < 0.05, log2FC > 0.5; pct_in / pct_out = fraction of nuclei with a non-zero value; {NOTE}).")

# %% [markdown]
# ## Programme panels: HAS1/subpleural, PLIN2/lipofibroblast, inflammatory-adventitial, NF-kB/AP-1
#
# Panels from the user table and the literature file (`design/HAS1_PLIN2_fib_markers.csv`, `literature_summary.md`). Each panel is scored per nucleus with
# `sc.tl.score_genes` (control genes drawn from 25 expression bins, gene pool = genes detected in >= 1 % of fibroblast nuclei). Genes absent from the project are dropped and listed.
# The score is compared across subclusters at **every** sweep resolution, so a small state that only separates at a fine resolution is not missed.

# %%
PANELS = {
    "HAS1_subpleural": "HAS1 HAS2 FBN1 CXCL14 TWIST1 TWIST2 WT1 MSLN UPK3B APOC1 MMP23B CD44 VCAN SNAI1 CRABP2".split(),
    "PLIN2_lipofibroblast": "PLIN2 FST APOE LIMCH1 INMT TCF21 PIEZO2 CES1 G0S2 ROBO2 LPL FABP5".split(),
    "inflammatory_adventitial": "PLA2G2A IGF2 SFRP1 RSPO3 PI16 MFAP5 SFRP2 SCARA5 CCL2 CXCL12 CXCL2 DPT".split(),
    "NFkB_AP1_genes": "NFKB1 NFKB2 REL RELB NFKBIA TNFAIP3 FOS FOSB JUN JUNB ATF3 EGR1".split(),
    "CTHRC1_myofibroblast": "CTHRC1 POSTN COL1A1 COL3A1 TNC ASPN ADAM12 ACTA2 MYLK".split(),
    "alveolar_fibroblast": "NPNT ITGA8 SCN7A NEGR1 ADH1B GPC3 FGFR4".split()}
gene_set = set(fib.var_names)
PANELS = {k: [g for g in v if g in gene_set] for k, v in PANELS.items()}
pool = list(fib.var_names[detf >= 0.01])
for k, v in PANELS.items():
    sc.tl.score_genes(fib, v, score_name=f"panel_{k}", gene_pool=pool + [g for g in v if g not in pool], ctrl_size=50, n_bins=25, random_state=0, use_raw=False)
PCOLS = [f"panel_{k}" for k in PANELS]
zs = (fib.obs[PCOLS] - fib.obs[PCOLS].mean()) / fib.obs[PCOLS].std()
sw_rows = []
for r in RES:
    k = f"fsub_r{r}"
    for c_, o in zs.groupby(fib.obs[k].astype(str)):
        vc = fib.obs.loc[o.index, "Subject.ID"].astype(str).value_counts()
        sw_rows.append(dict(resolution=r, cluster=c_, n_nuclei=len(o), n_subjects_ge5=int((vc >= 5).sum()), top_subject_share=round(vc.iloc[0] / len(o), 3),
                            **{c.replace("panel_", "z_"): round(o[c].mean(), 3) for c in PCOLS}))
swp = pd.DataFrame(sw_rows); swp.to_csv(OUT / "sweep_cluster_panel_enrichment.csv", index=False)
best = {c.replace("panel_", "z_"): swp.loc[swp[c.replace("panel_", "z_")].idxmax(), ["resolution", "cluster", "n_nuclei", "n_subjects_ge5", "top_subject_share", c.replace("panel_", "z_")]].to_dict() for c in PCOLS}
print("highest cluster mean panel z (nucleus-level SD units) over all resolutions:"); print(pd.DataFrame(best).T.to_string())
gene_pct = pd.DataFrame({f_: 100 * np.asarray((fib.layers["decontX_counts"][(fib.obs.fsub == f_).values] >= DET_DX).mean(0)).ravel() for f_ in FSUB}, index=fib.var_names)
allg = sorted({g for v in PANELS.values() for g in v})
gene_pct.loc[allg].round(2).to_csv(OUT / "subcluster_panel_gene_detection_pct.csv")
pm = fib.obs.groupby("fsub")[PCOLS].mean().round(4); pm.to_csv(OUT / "subcluster_panel_scores_mean.csv")
print(pm.to_string())
table_show(swp[(swp.n_nuclei >= 20)].sort_values("z_HAS1_subpleural", ascending=False).head(60), "fib_sweep_panel_enrichment",
           f"Programme panel scores per cluster at every Leiden resolution (mean z of the per-nucleus score, fibroblasts only; clusters with >= 20 nuclei; sorted by the HAS1/subpleural panel; {NOTE}). Panels: " +
           "; ".join(f"{k}: {', '.join(v)}" for k, v in PANELS.items()) + ".")

# %% [markdown]
# ### Pathway and TF activities (PROGENy, CollecTRI)
#
# decoupler ULM on log1p(CP10k) decontX expression. PROGENy (top 500 genes per pathway) gives NF-kB, TNFa, TGFb, hypoxia and other pathway scores;
# CollecTRI is restricted to the TFs named in the literature (NF-kB/AP-1, EMT, mesothelial/subpleural, lipofibroblast). The networks are downloaded
# from OmniPath at run time and cached as CSV next to the outputs.

# %%
import decoupler as dc
def _net(name, fn):
    p = OUT / f"net_{name}.csv"
    if p.exists(): return pd.read_csv(p)
    n = fn(); n.to_csv(p, index=False); return n
try:
    prog = _net("progeny_human_top500", lambda: dc.op.progeny(organism="human", top=500))
    coll = _net("collectri_human", lambda: dc.op.collectri(organism="human"))
    TFS = ["NFKB1", "NFKB2", "RELA", "RELB", "REL", "JUN", "JUNB", "FOS", "FOSL1", "FOSL2", "ATF3", "EGR1", "TWIST1", "TWIST2", "SNAI1", "SNAI2", "WT1", "TCF21", "PPARG", "CEBPA", "SMAD3", "STAT3", "HIF1A"]
    coll = coll[coll.source.isin(TFS)]
    tmp = ad.AnnData(X=fib.X.copy(), obs=fib.obs[["fsub"]].copy(), var=pd.DataFrame(index=fib.var_names))
    dc.mt.ulm(tmp, net=prog, tmin=5, verbose=False); pw = tmp.obsm["score_ulm"].copy()
    dc.mt.ulm(tmp, net=coll, tmin=5, verbose=False); tf = tmp.obsm["score_ulm"].copy()
    pw.columns = [f"progeny_{c}" for c in pw.columns]; tf.columns = [f"collectri_{c}" for c in tf.columns]
    acts = pd.concat([pw, tf], axis=1); acts.index = fib.obs_names
    for c in acts.columns: fib.obs[c] = acts[c].values
    am = acts.groupby(fib.obs.fsub.values).mean(); am.round(4).to_csv(OUT / "subcluster_progeny_collectri_mean.csv")
    print(am[[c for c in am.columns if any(x in c for x in ["NFkB", "TNFa", "TGFb", "Hypoxia", "_NFKB1", "_RELA", "_JUN", "_FOS", "_TWIST1", "_WT1", "_PPARG", "_TCF21"])]].round(2).to_string())
    ACT_OK = True
except Exception as e:
    print("PROGENy / CollecTRI skipped:", type(e).__name__, str(e)[:200]); ACT_OK = False; acts = pd.DataFrame(index=fib.obs_names)

# %%
fig, axs = plt.subplots(1, 2 if ACT_OK else 1, figsize=(17 if ACT_OK else 8, 5.5), squeeze=False); axs = axs[0]
pz = (pm - pm.mean()) / pm.std()
sns.heatmap(pz.T.rename(index=lambda s: s.replace("panel_", "")), cmap="RdBu_r", center=0, ax=axs[0], cbar_kws={"label": "z across subclusters"})
axs[0].set_title("Programme panel scores per subcluster", loc="left", fontsize=11); axs[0].set_xlabel("")
if ACT_OK:
    sel = [c for c in am.columns if c.startswith("progeny_")] + [f"collectri_{t}" for t in ["NFKB1", "RELA", "RELB", "JUN", "FOS", "ATF3", "TWIST1", "WT1", "TCF21", "PPARG", "SMAD3"] if f"collectri_{t}" in am.columns]
    az = (am[sel] - am[sel].mean()) / am[sel].std()
    sns.heatmap(az.T, cmap="RdBu_r", center=0, ax=axs[1], cbar_kws={"label": "z across subclusters"}, yticklabels=True)
    axs[1].set_title("PROGENy pathways and CollecTRI TFs (ULM)", loc="left", fontsize=11); axs[1].set_yticklabels(axs[1].get_yticklabels(), fontsize=7)
fig.tight_layout()
fig_show(fig, "fib_subcluster_programmes_heatmap", f"Mean programme panel scores (left) and decoupler ULM pathway / TF activities (right) per fibroblast subcluster, scaled across subclusters ({NOTE}).")

# %% [markdown]
# ## Marker dot plot: fibroblast subclusters and mural outgroup

# %%
comp.obs["fsub_or_outgroup"] = comp.obs.clusterName.astype(str)
comp.obs.loc[fib.obs_names, "fsub_or_outgroup"] = fib.obs.fsub.astype(str).values
comp.obs["fsub_or_outgroup"] = pd.Categorical(comp.obs.fsub_or_outgroup, categories=FSUB + [o for o in OUTG if o in set(comp.obs.clusterName.astype(str))])
DOT = {k: [g for g in v if g in gene_set] for k, v in {
    "fibro": ["PDGFRA", "LUM", "DCN", "COL1A2"], "HAS1/subpl.": PANELS["HAS1_subpleural"][:11], "PLIN2/lipo": PANELS["PLIN2_lipofibroblast"][:9],
    "advent./infl.": PANELS["inflammatory_adventitial"][:8], "NFkB/AP1": ["NFKB1", "RELB", "NFKBIA", "FOS", "JUNB", "ATF3"], "myo/CTHRC1": ["CTHRC1", "POSTN", "COL3A1", "ACTA2"],
    "alveolar": ["NPNT", "ITGA8", "SCN7A", "NEGR1"], "mural": ["PDGFRB", "RGS5", "MYH11", "DES"]}.items()}
axd = sc.pl.dotplot(comp, DOT, groupby="fsub_or_outgroup", use_raw=False, standard_scale="var", show=False, figsize=(22, 5.5), cmap="Blues")
fig = axd["mainplot_ax"].figure
fig_show(fig, "fib_subcluster_marker_dotplot", f"Marker panels per fibroblast subcluster and mural outgroup (log1p CP10k decontX; colour scaled per gene; dot size = fraction of nuclei with a non-zero value; {NOTE}).")

# %%
show_genes = ["HAS1", "HAS2", "WT1", "PLIN2", "FST", "APOE", "PLA2G2A", "PI16", "CTHRC1"]
items = []                                                   # one figure per panel score / gene in a JS-free drop-down
for c in PCOLS:
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    embedding_plot(fib, "X_umap_fibsub", c, c.replace("panel_", ""), "panel score", ax=ax, size=3)
    base = f"fib_subUMAP_{safe(c)}"; rn_save_fig(fig, base); plt.close(fig)
    items.append(dict(label=f"panel score: {c.replace('panel_', '')}", base=base,
                      text=f"Fibroblast sub-UMAP coloured by the programme panel score {c.replace('panel_', '')} ({NOTE})."))
for g in [g for g in show_genes if g in gene_set][:6]:
    fib.obs["_g"] = np.asarray(fib[:, g].X.todense()).ravel()
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    embedding_plot(fib, "X_umap_fibsub", "_g", g, f"{100 * (fib.obs._g > 0).mean():.2f} % nuclei > 0", ax=ax, size=3)
    base = f"fib_subUMAP_gene_{safe(g)}"; rn_save_fig(fig, base); plt.close(fig)
    items.append(dict(label=f"gene: {g}", base=base, text=f"Fibroblast sub-UMAP coloured by {g} (log1p CP10k decontX; {NOTE})."))
fib.obs.drop(columns="_g", inplace=True)
show(rn_dropdown_figures("fib_subumap_panels_genes", items, prompt="Select panel score or gene:"))

# %% [markdown]
# ## Outputs
#
# Per-nucleus table (cell id, manuscript type, sweep labels, selected subcluster, sub-UMAP, panel and pathway scores) and the compartment object
# (fibroblasts + outgroup, decontX and raw counts, sub-UMAP, subclusters) for chapter 04, written to `workdir/` (not to the project h5ad).

# %%
cell = fib.obs[["sampleName", "Subject.ID", "sample_group", "fibrosis_grade", "clusterName", "fsub"] + [f"fsub_r{r}" for r in RES] + PCOLS + list(acts.columns)].copy()
cell["fibsubUMAP_1"], cell["fibsubUMAP_2"] = fib.obsm["X_umap_fibsub"][:, 0], fib.obsm["X_umap_fibsub"][:, 1]
cell.index.name = "cell_id"; cell.to_csv(OUT / "fib_subclusters_per_nucleus.csv.gz", float_format="%.5g")
for c in [f"fsub_r{r}" for r in RES] + ["fsub"] + PCOLS + list(acts.columns):
    comp.obs[c] = np.nan if c.startswith(("panel_", "progeny_", "collectri_")) else "outgroup"
    comp.obs.loc[fib.obs_names, c] = fib.obs[c].astype(str if c.startswith("fsub") else float).values
comp.obsm["X_umap_fibsub"] = np.full((comp.n_obs, 2), np.nan, dtype=np.float32); comp.obsm["X_umap_fibsub"][comp.obs.compartment.values == "fibroblast"] = fib.obsm["X_umap_fibsub"]
comp.uns["fib_subclustering"] = dict(resolution_selected=RES_SEL, n_neighbors=N_NEIGH, use_rep="X_scANVI_none", resolutions=RES, note=NOTE, panels=PANELS)
for c in comp.obs.columns:
    if comp.obs[c].dtype == object: comp.obs[c] = comp.obs[c].astype(str)
comp.write_h5ad(OUT / "fib_compartment_subset.h5ad", compression="gzip")
h = hashlib.md5()
with open(OBJ, "rb") as fh:
    for chunk in iter(lambda: fh.read(2**24), b""): h.update(chunk)
md5_ref = Path(str(OBJ) + ".md5").read_text().split()[0]
print(f"project object {OBJ.name} read only: md5 {h.hexdigest()} (stored {md5_ref}; unchanged = {h.hexdigest() == md5_ref})")
print("written:", ", ".join(p.name for p in sorted(OUT.iterdir())))
print(f"chapter run time {(time.time() - T0) / 60:.1f} min")
