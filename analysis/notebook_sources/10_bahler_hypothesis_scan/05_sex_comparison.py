# title: Sex comparison (gated)
# %% [markdown]
# # Does orphan gene expression differ between female and male donors?
#
# The skill module tests sex **only if the design allows it**: in a cell type, both sexes need at least **2 subjects** (each with ≥ 10 nuclei of that type) within every condition. Sex is a between-donor factor, so fewer subjects give no usable test.
# If the gate passes, the test is the same patient-level pseudobulk comparison as for disease (female vs male within condition).
#
# **In GSE286182 the gate fails in every cell type**: the only female subject (222) is a control, and all 9 IPF patients are male. As a descriptive fallback, the female control is placed within the **range of the 9 male controls**:
# per cell type, z = (female log2 CPM − mean of male controls) / SD of male controls, using donor-level pseudobulks. This is **n = 1** and gives **no p value**. Values with |z| > 3, a difference of ≥ 1 log2 CPM and expression ≥ 1 log2 CPM in both the female and the male controls (so dropouts of small pseudobulks are excluded) are listed only as leads for a dataset with both sexes (e.g. GSE135893, which will be scanned with this skill separately).

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("05_sex_comparison.ipynb")
import matplotlib.pyplot as plt, seaborn as sns
SKILL = Path.cwd().parent / "claude_skills" / "bahler-gene-scan-core"
sys.path.insert(0, str(SKILL / "scripts")); import orphan_scan as osc
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
sys.path.insert(0, str(Path.cwd().parent / "claude_skills" / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
_added = bp.add_obs_inputs(adata, bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, "geosketch" if use_gs else "full"))
if _added: print("columns joined from the module's full-object inputs (chapter 00b):", _added)
OUT = WORK / "10_bahler_hypothesis_scan" / ("geosketch" if use_gs else "full")
det = pd.read_csv(OUT / "detection_overall.tsv", sep="\t"); GENES = det.loc[det.tier != "not_detected", "gene"].tolist(); TIER = det.set_index("gene").tier

# %% [markdown]
# ## Gate: can sex be tested?

# %%
gate, possible = osc.sex_gate(adata.obs, "meta_Sex", "meta_Subject", "clusterName", min_subjects_per_sex=2, condition_col="sample_group", min_cells=10)
gate.to_csv(OUT / "sex_gate.tsv", sep="\t", index=False)
print("sex test possible in any cell type:", possible)
table_show(gate, "sex_gate", f"Subjects per sex (≥ 10 nuclei of the cell type) per cell type and condition. A sex test needs ≥ 2 subjects of each sex in every condition ({NOTE}).", init=True)

# %%
if possible:   # gate passed: female vs male within condition, donor-level pseudobulk (skill function sex_test)
    ctrl = pd.read_csv(OUT / "matched_controls.tsv", sep="\t"); ctrl = ctrl[ctrl.orphan_gene.isin(GENES)]
    pbs = osc.PB(adata, GENES + ctrl.control_gene.tolist(), counts_layer="counts")
    st = osc.sex_test(pbs, adata.obs.clusterName, adata.obs.meta_Subject, adata.obs.meta_Sex, adata.obs.sample_group, GENES, ctrl,
                      gate.rename(columns={"clusterName": "celltype"}))
    st = osc.finalize(st, lfc_cut=1.0); st.to_csv(OUT / "sex_test.tsv", sep="\t", index=False)
    table_show(st[st.significant], "sex_test_significant", f"Orphan genes differing between female and male donors within a cell type (FDR < 0.05, empirical p < 0.05, |log2FC| ≥ 1; {NOTE}).")
else:
    print("sex test not possible in any cell type -> descriptive fallback below")

# %% [markdown]
# ## Descriptive fallback: the female control within the range of male controls

# %%
if not possible:
    ctl = (adata.obs.sample_group.astype(str) == "Control").values
    pb = osc.PB(adata, GENES, counts_layer="counts")
    CT, DON = adata.obs.clusterName.astype(str).values, adata.obs.meta_Subject.astype(str).values
    keys = np.where(ctl, np.char.add(np.char.add(CT, "||"), DON), None)
    L, n = pb.aggregate(keys, min_cells=10)
    sexmap = adata.obs.drop_duplicates("meta_Subject").set_index("meta_Subject").meta_Sex.astype(str)
    L["ct"] = [k.split("||")[0] for k in L.index]; L["sex"] = [sexmap[k.split("||")[1]] for k in L.index]
    rows = []
    for ct, d in L.groupby("ct"):
        f, m = d[d.sex == "female"], d[d.sex == "male"]
        if len(f) != 1 or len(m) < 4: continue
        mu, sd = m[GENES].mean(), m[GENES].std(ddof=1)
        z = (f[GENES].iloc[0] - mu) / sd.replace(0, np.nan)
        rows.append(pd.DataFrame(dict(celltype=ct, gene=GENES, female_log2cpm=f[GENES].iloc[0].values, male_mean_log2cpm=mu.values,
                                      male_sd=sd.values, diff_female_minus_male=(f[GENES].iloc[0] - mu).values, z_descriptive=z.values, n_male_controls=len(m))))
    sx = pd.concat(rows, ignore_index=True); sx["tier"] = sx.gene.map(TIER)
    sx["lead"] = (sx.z_descriptive.abs() > 3) & (sx.diff_female_minus_male.abs() >= 1) & (sx.tier == "testable") \
                & (sx[["female_log2cpm", "male_mean_log2cpm"]].min(1) >= 1)   # expressed in both: excludes dropouts of small pseudobulks
    sx.to_csv(OUT / "sex_descriptive_female_vs_male_controls.tsv", sep="\t", index=False)
    leads = sx[sx.lead].sort_values("z_descriptive", key=np.abs, ascending=False)
    print(f"{sx.celltype.nunique()} cell types; {len(leads)} descriptive leads (|z| > 3, |difference| ≥ 1 log2 CPM, testable tier) in {leads.gene.nunique()} genes - n = 1, no inference")
    table_show(leads, "sex_descriptive_leads", f"Descriptive leads only (n = 1 female control vs {int(sx.n_male_controls.max())} male controls; no p values): orphan genes for which the female control lies more than 3 SD from the male controls and differs by ≥ 1 log2 CPM, with the gene expressed (≥ 1 log2 CPM) in both ({NOTE}). To be tested in a dataset with both sexes.")
    if len(leads):
        G = leads.gene.unique()[:40]
        M = sx[sx.gene.isin(G)].pivot_table(index="gene", columns="celltype", values="z_descriptive").clip(-6, 6)
        fig, ax = plt.subplots(figsize=(max(7, 0.35 * M.shape[1] + 3), max(3.5, 0.28 * len(M) + 2)))
        sns.heatmap(M, cmap=sns.blend_palette(HEATMAP_DIVERGING, as_cmap=True), center=0, ax=ax, cbar_kws=dict(label="z (female vs male controls)"))
        ax.set_xlabel(""); ax.set_ylabel(""); ax.tick_params(axis="x", labelsize=7, rotation=90)
        ax.set_title(f"Female control vs male controls (descriptive, n = 1)\n{NOTE}", loc="left")
        fig_show(fig, "sex_descriptive_heatmap", f"Descriptive z of the single female control against the male controls, per cell type, for the genes with at least one lead (clipped at ±6). No inference is possible with one female donor ({NOTE}).")
