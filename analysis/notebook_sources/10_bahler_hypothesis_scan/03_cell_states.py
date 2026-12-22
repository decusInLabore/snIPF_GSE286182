# title: Cell-state over-representation
# %% [markdown]
# # Are the orphan genes over-represented in particular cell states?
#
# Cell states are tested **within each cell type**, so they are not confused with cell-type identity. There are four state axes:
#
# | axis | contrast within a cell type, paired by donor |
# |---|---|
# | **1 · cell cycle** | nuclei scored S or G2M (scanpy `score_genes_cell_cycle`, column `Phase`) vs G1 nuclei |
# | **2 · disease axis** | top vs bottom tertile of the per-cell-type healthy → fibrotic ordering (`disease_axis`, book *Fibrosis progression*, chapter 03) |
# | **3 · senescence / quiescence** | top vs bottom tertile of a per-nucleus **SenMayo** senescence score (Saul et al. 2022, 125 genes) and of a **G0-arrest** score (Wiecek et al. 2023, 139 genes: up-set score minus down-set score). Quiescent and ageing cells are the Bähler lab's focus |
# | **4 · transitional / fine states** | disease-associated states vs their parent type (aberrant basaloid vs AT2 and vs basal, alveolar intermediate vs AT2, fibrotic vs alveolar fibroblasts, profibrotic vs alveolar macrophages, peribronchial vs systemic venules), plus each finer HLCA CellTypist label inside a manuscript cell type vs the rest of that type |
#
# Each contrast is computed per donor (pseudobulks with ≥ 10 nuclei; ≥ 4 donors with both states) and calibrated against the gene's 100 expression-matched controls. A call needs FDR < 0.05 (Wilcoxon; BH within each axis), empirical p < 0.05 and |log2FC| ≥ 1.
# **Caveat on axis 1**: cell-cycle phases scored from single-nucleus profiles are noisy, so about half of all nuclei carry an S or G2M label. Treat axis 1 as a proliferation-programme proxy.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Test state associations within cell types and per donor (binned states), never with nuclei as replicates.
# - Use validated signatures for senescence (SenMayo) and quiescence (G0 arrest) and report their source.
#
# Further reading: [Trajectory and pseudotime analysis](https://www.sc-best-practices.org/trajectories/pseudotemporal.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("03_cell_states.ipynb")
import matplotlib.pyplot as plt, seaborn as sns, scanpy as sc
SKILL = Path.cwd().parent / "claude_skills" / "bahler-gene-scan-core"
sys.path.insert(0, str(SKILL / "scripts")); import orphan_scan as osc
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
sys.path.insert(0, str(Path.cwd().parent / "claude_skills" / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
_added = bp.add_obs_inputs(adata, bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, "geosketch" if use_gs else "full"))
if _added: print("columns joined from the module's full-object inputs (chapter 00b):", _added)
OUT = WORK / "10_bahler_hypothesis_scan" / ("geosketch" if use_gs else "full")
det = pd.read_csv(OUT / "detection_overall.tsv", sep="\t"); ctrl = pd.read_csv(OUT / "matched_controls.tsv", sep="\t")
GENES = det.loc[det.tier != "not_detected", "gene"].tolist(); TIER = det.set_index("gene").tier
ctrl = ctrl[ctrl.orphan_gene.isin(GENES)]
pb = osc.PB(adata, GENES + ctrl.control_gene.tolist(), counts_layer="counts")
obs = adata.obs
CT, DON = obs.clusterName.astype(str).values, obs.meta_Subject.astype(str).values
MAJOR = obs.clusterName.value_counts(); MAJOR = MAJOR[MAJOR >= 200].index.tolist()
print(NOTE, f"| {len(GENES)} genes | {len(MAJOR)} cell types with >= 200 nuclei")
ALL = []

def collect(r, axis, ctx_col):
    if not len(r): return r
    r = r.rename(columns={ctx_col: "context"}); r.insert(0, "axis", axis); r["tier"] = r.gene.map(TIER)
    ALL.append(r); return r

# %% [markdown]
# ## Axis 1: cell cycle (S/G2M vs G1)

# %%
cyc = obs.Phase.astype(str).isin(["S", "G2M"]).values; g1 = (obs.Phase.astype(str) == "G1").values
r1 = []
for c in MAJOR:
    m = CT == c
    r = osc.subset_contrast(pb, m & cyc, m & g1, DON, GENES, ctrl, label=c)
    if len(r): r1.append(r)
r1 = osc.finalize(pd.concat(r1, ignore_index=True), lfc_cut=1.0); r1 = collect(r1, "cell cycle (S/G2M vs G1)", "contrast")
print(f"axis 1: {r1.context.nunique()} cell types; {r1.significant.sum()} significant pairs in {r1[r1.significant].gene.nunique()} genes")

# %% [markdown]
# ## Axis 2: disease axis (top vs bottom tertile within cell type)

# %%
r2 = osc.tertile_contrast(pb, obs.disease_axis.values, CT, DON, GENES, ctrl, groups=MAJOR, min_cells=10, min_donors=4)
r2 = osc.finalize(r2, lfc_cut=1.0); r2 = collect(r2, "disease axis (fibrotic vs healthy-like tertile)", "group")
print(f"axis 2: {r2.context.nunique()} cell types; {r2.significant.sum()} significant pairs in {r2[r2.significant].gene.nunique()} genes")

# %% [markdown]
# ## Axis 3: senescence (SenMayo) and G0 arrest scores

# %%
gsq = pd.read_csv(SKILL / "data" / "genesets_senescence_quiescence.tsv", sep="\t")
print(gsq.groupby(["set"] + (["direction"] if "direction" in gsq else [])).size())
ad_ = adata.copy(); ad_.X = ad_.layers["lognorm"]
sen = [g for g in gsq.loc[gsq.set == "SenMayo", "gene"] if g in ad_.var_names]
sc.tl.score_genes(ad_, sen, score_name="senmayo_score", random_state=0)
g0 = gsq[gsq.set.str.startswith("G0")]
dcol = "direction" if "direction" in g0 else None
up = [g for g in g0.loc[g0[dcol].str.lower().str.startswith("up"), "gene"] if g in ad_.var_names] if dcol else []
dn = [g for g in g0.loc[g0[dcol].str.lower().str.startswith("down"), "gene"] if g in ad_.var_names] if dcol else []
sc.tl.score_genes(ad_, up, score_name="_g0up", random_state=0); sc.tl.score_genes(ad_, dn, score_name="_g0dn", random_state=0)
obs["senmayo_score"] = ad_.obs.senmayo_score.values; obs["g0_arrest_score"] = (ad_.obs._g0up - ad_.obs._g0dn).values; del ad_
print(f"SenMayo genes in data: {len(sen)}; G0-arrest up {len(up)} / down {len(dn)}")
pd.DataFrame({"senmayo_score": obs.senmayo_score, "g0_arrest_score": obs.g0_arrest_score}, index=obs.index).to_csv(OUT / "state_scores_per_nucleus.tsv.gz", sep="\t")

# %%
fig, axs = plt.subplots(1, 2, figsize=(14, 5.5))
embedding_plot(adata, "X_umap", "senmayo_score", "SenMayo senescence score", NOTE, ax=axs[0])
embedding_plot(adata, "X_umap", "g0_arrest_score", "G0-arrest score (up - down)", NOTE, ax=axs[1])
fig_show(fig, "state_scores_umap", f"Per-nucleus SenMayo senescence score (left; Saul et al. 2022) and G0-arrest score (right; Wiecek et al. 2023, up-set minus down-set score), scanpy score_genes on log-normalised expression ({NOTE}).")

# %%
r3 = []
for col, lab in (("senmayo_score", "senescence (SenMayo high vs low tertile)"), ("g0_arrest_score", "G0 arrest (high vs low tertile)")):
    r = osc.tertile_contrast(pb, obs[col].values, CT, DON, GENES, ctrl, groups=MAJOR, min_cells=10, min_donors=4)
    r = collect(osc.finalize(r, lfc_cut=1.0), lab, "group"); r3.append(r)
    print(f"{lab}: {r.context.nunique()} cell types; {r.significant.sum()} significant pairs in {r[r.significant].gene.nunique()} genes")

# %% [markdown]
# ## Axis 4: transitional and fine states vs their parent

# %%
PAIRS = [("AberrantBasaloid", "ATII"), ("AberrantBasaloid", "Basal"), ("AlvIntermediate", "ATII"), ("Fibroblast_Fibrotic", "Fibroblast_Alveolar"),
         ("MacProfibrotic", "MacAlveolar"), ("VE_Venule-pb", "VE_Venule")]
r4 = []
for a_, b_ in PAIRS:
    r = osc.subset_contrast(pb, CT == a_, CT == b_, DON, GENES, ctrl, label=f"{a_} vs {b_}", min_cells=10, min_donors=4)
    print(a_, "vs", b_, ":", (r.n_donors.iloc[0] if len(r) else 0), "donors with both states")
    if len(r): r4.append(r)
r4 = osc.finalize(pd.concat(r4, ignore_index=True), lfc_cut=1.0); r4 = collect(r4, "transitional state vs parent", "contrast")
# finer HLCA labels inside each manuscript cell type
HL = obs.cta_celltypist_HLCA.astype(str).values; r5 = []
for c in MAJOR:
    m = CT == c
    vc = pd.Series(HL[m]).value_counts()
    for h in vc.index:
        n_d = pd.Series(DON[m & (HL == h)]).value_counts()
        if vc[h] < 50 or (n_d >= 10).sum() < 4 or vc[h] > 0.9 * m.sum(): continue
        r = osc.subset_contrast(pb, m & (HL == h), m & (HL != h), DON, GENES, ctrl, label=f"{c}: {h} vs rest", min_cells=10, min_donors=4)
        if len(r): r5.append(r)
r5 = osc.finalize(pd.concat(r5, ignore_index=True), lfc_cut=1.0) if r5 else pd.DataFrame()
r5 = collect(r5, "HLCA sub-state within cell type", "contrast")
for r, lab in ((r4, "transitional"), (r5, "HLCA sub-states")):
    if len(r): print(f"{lab}: {r.context.nunique()} contrasts; {r.significant.sum()} significant pairs in {r[r.significant].gene.nunique()} genes")

# %% [markdown]
# ## Summary of all state axes

# %%
states = pd.concat(ALL, ignore_index=True); states.to_csv(OUT / "cell_state_results.tsv", sep="\t", index=False)
summ = states.groupby("axis").agg(contexts=("context", "nunique"), tests=("gene", "size"), significant=("significant", "sum"),
                                  genes_hit=("gene", lambda s: s[states.loc[s.index, "significant"]].nunique())).reset_index()
table_show(summ, "state_axis_summary", f"Cell-state axes: number of contexts (cell types or contrasts), tests, significant gene x context pairs and genes with ≥ 1 hit ({NOTE}).", init=True)
pw = states.groupby("axis").agg(tests=("gene", "size"), median_donors=("n_donors", "median"), min_donors=("n_donors", "min"),
                                min_p_wilcoxon=("p_wilcoxon", "min"), n_fdr_below_005=("fdr_wilcoxon", lambda x: int((x < 0.05).sum())),
                                frac_empirical_below_005=("p_empirical", lambda x: float((x < 0.05).mean()))).reset_index()
table_show(pw, "state_axis_power", f"Power of the state tests ({NOTE}): donors with >= 10 nuclei in both states per contrast, the smallest Wilcoxon p value, tests with FDR < 0.05 (before the effect-size and control filters) and the fraction of tests with empirical p < 0.05 (about 0.05 expected by chance). With 5 donors the smallest attainable two-sided Wilcoxon p is about 0.06.")
if states.significant.sum() == 0:
    show("**No state association reaches significance on the geosketch.** The limit is power, not a negative result: few donors contribute >= 10 nuclei to both states of a contrast, so the within-axis FDR cannot reach 0.05. "
         "The state axes are therefore *not assessed at this depth*; the full object (about 10 times more nuclei per donor) is the proper test.")
sig = states[states.significant].sort_values("log2FC", key=np.abs, ascending=False)
table_show(sig, "state_significant", f"All significant orphan gene x state pairs: FDR < 0.05 (Wilcoxon over donors, BH within axis), empirical p < 0.05 against matched controls, |log2FC| ≥ 1 ({NOTE}).")

# %%
items = []
for ax_name, d in states.groupby("axis", sort=False):
    G = d.loc[d.significant, "gene"].unique()
    if not len(G): continue
    M = d[d.gene.isin(G)].pivot_table(index="gene", columns="context", values="log2FC")
    S = d[d.gene.isin(G)].pivot_table(index="gene", columns="context", values="significant", aggfunc="max").reindex_like(M).fillna(False).astype(bool)
    keep = S.any(axis=0); M, S = M.loc[:, keep], S.loc[:, keep]
    fig, ax = plt.subplots(figsize=(max(6, 0.35 * M.shape[1] + 3), max(3.5, 0.28 * len(M) + 2)))
    sns.heatmap(M, cmap=sns.blend_palette(HEATMAP_DIVERGING, as_cmap=True), center=0, vmin=-3, vmax=3, ax=ax, cbar_kws=dict(label="log2FC"), linewidths=0)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if S.values[i, j]: ax.scatter(j + 0.5, i + 0.5, s=12, color="black")
    ax.set_xlabel(""); ax.set_ylabel(""); ax.tick_params(axis="x", labelsize=7, rotation=90); ax.tick_params(axis="y", labelsize=7)
    ax.set_title(f"{ax_name}\n{len(G)} genes with ≥ 1 significant context; {NOTE}", loc="left")
    base = f"state_heatmap_{safe(ax_name)[:40]}"; rn_save_fig(fig, base); plt.close(fig)
    items.append(dict(label=ax_name, base=base, text=f"State axis '{ax_name}': log2FC (clipped at ±3) for orphan genes with at least one significant context; columns are contexts with ≥ 1 hit; black dots = significant ({NOTE})."))
if items: show(rn_dropdown_figures("state_heatmaps", items, prompt="Select state axis:"))
else: print("no significant state associations at this depth")
