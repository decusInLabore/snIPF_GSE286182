# title: Gene list, mapping and detectability
# %% [markdown]
# # Bähler-lab orphan genes: gene list, mapping to the dataset and detectability
#
# The gene list holds **128 fission-yeast genes** (*S. pombe* systematic IDs) from the Bähler lab's set of conserved but under-studied ("priority unstudied") genes, with their human orthologs (PomBase curation).
# This is a human dataset, so the **human orthologs** are scanned. Entries with several human paralogs (e.g. `DIP2A,DIP2B,DIP2C`) are split into single genes, and the link to the yeast gene is kept as the *paralog family*.
# Human symbols are matched to the dataset's gene names: an exact match first, then the HGNC *previous* symbol, then an HGNC alias. An alias is used only if it is not the approved symbol of another gene, because the dataset uses an older annotation (e.g. EEIG1 = former FAM102A).
#
# Two outputs feed every later chapter:
# 1. **Detection tiers**: understudied genes are often lowly expressed, and single-nucleus data detect mostly nuclear, unspliced transcripts. A gene is *testable* if it is detected in at least 5% of the nuclei of one cell type (≥ 200 nuclei) and in at least 1% of all nuclei. *Low* genes are tested but flagged. *Not detected* genes (< 10 counts) cannot be assessed: **absence of a signal is not evidence of absence**.
# 2. **Expression-matched control genes**: 100 genes per orphan gene, drawn from the same bin of mean expression × detection rate (20 × 20 quantile bins over all genes detected in ≥ 20 nuclei, without mitochondrial and ribosomal genes; seed 632). Every later test compares an orphan gene with its own controls (empirical p value), so a signal that any gene of that expression level would show is not reported as specific to the orphan genes.
#
# Statistics library: `claude_skills/bahler-gene-scan-core/scripts/orphan_scan.py` (skill module `bahler-gene-scan-core`).

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Compare gene sets against random genes **matched for expression level** (Tirosh et al. 2016; scDRS, Zhang et al. 2022): lowly expressed genes are noisy, and naive comparisons confuse expression level with biology.
# - Report detection and power with every negative result.
#
# Further reading: [Gene set enrichment and pathway analysis](https://www.sc-best-practices.org/conditions/gsea_pathway.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("01_gene_list_detection.ipynb")
import matplotlib.pyplot as plt, seaborn as sns, hashlib
SKILL = Path.cwd().parent / "claude_skills" / "bahler-gene-scan-core"
sys.path.insert(0, str(SKILL / "scripts")); import orphan_scan as osc
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
sys.path.insert(0, str(Path.cwd().parent / "claude_skills" / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
_added = bp.add_obs_inputs(adata, bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, "geosketch" if use_gs else "full"))
if _added: print("columns joined from the module's full-object inputs (chapter 00b):", _added)
OUT = WORK / "10_bahler_hypothesis_scan" / ("geosketch" if use_gs else "full"); OUT.mkdir(parents=True, exist_ok=True)
REF = WORK / "10_bahler_hypothesis_scan" / "reference"
HGNC = REF / "hgnc_complete_set.txt"
print(NOTE, "| HGNC table downloaded", (REF / "hgnc_complete_set.download_date").read_text().strip(), "| output", OUT)

# %% [markdown]
# ## The gene list

# %%
gl = osc.load_gene_list(SKILL / "data" / "jurg_bahler_gene_list_2026_24.tsv")
ann = pd.read_csv(SKILL / "data" / "gene_annotation_human_orthologs.tsv", sep="\t", dtype=str, keep_default_na=False)
table_show(gl, "bahler_gene_list", f"Bähler-lab gene list: {len(gl)} fission-yeast genes (systematic ID, yeast name, product description, UniProt ID, human orthologs).", init=True)
rows = osc.explode_orthologs(gl)
print(f"{len(gl)} yeast genes -> {len(rows)} yeast x human rows, {rows.human_symbol.replace('', np.nan).nunique()} unique human symbols; "
      f"{(rows.human_symbol == '').sum()} yeast gene(s) without a human ortholog; {(rows.n_paralogs > 1).sum()} rows from multi-paralog families")

# %% [markdown]
# ## Mapping human orthologs to the dataset genes

# %%
gm = osc.map_to_dataset(rows, adata.var_names, HGNC)
gm.to_csv(OUT / "gene_map.tsv", sep="\t", index=False)
u = gm.drop_duplicates("human_symbol")
routes = u.mapping_route.value_counts().rename_axis("mapping route").reset_index(name="human symbols")
table_show(routes, "gene_mapping_routes", "Mapping routes of the unique human ortholog symbols to dataset gene names (HGNC complete set).")
table_show(gm[gm.mapping_route.isin(["previous", "alias", "unresolved", "no_human_ortholog"])][["yeast_systematic_id", "yeast_name", "human_symbol", "hgnc_id", "dataset_symbol", "mapping_route", "paralog_family"]],
           "gene_mapping_nonexact", "Ortholog symbols that are not exact dataset gene names: renamed genes found through their HGNC previous symbol, and unresolved genes (no gene of that name or its previous names in this annotation; read-through or shared loci are not used as proxies).")
ORPH = sorted(set(gm.dataset_symbol) - {""})
p1 = OUT / "phase1_subagent" / "gene_map.tsv"
if p1.exists():
    ref = pd.read_csv(p1, sep="\t", dtype=str, keep_default_na=False)
    print("cross-check with the Phase-1 gene map:", "identical dataset genes" if set(ref.dataset_symbol) - {""} == set(ORPH) else "DIFFERENT")
print(len(ORPH), "dataset genes are scanned")

# %% [markdown]
# ## Detectability

# %%
det, det_ct = osc.detection_audit(adata, ORPH, "clusterName", counts_layer="counts", min_ct_cells=200)
det = det.merge(gm.drop_duplicates("dataset_symbol")[["dataset_symbol", "human_symbol", "yeast_systematic_id", "yeast_name"]], left_on="gene", right_on="dataset_symbol", how="left").drop(columns="dataset_symbol")
det.to_csv(OUT / "detection_overall.tsv", sep="\t", index=False); det_ct.to_csv(OUT / "detection_by_celltype.tsv", sep="\t", index=False)
tiers = det.tier.value_counts().reindex(["testable", "low", "not_detected"]).fillna(0).astype(int)
print(dict(tiers))
table_show(det.sort_values("pct_detected", ascending=False), "detection_overall",
           f"Detection of the orphan genes ({NOTE}, raw counts): nuclei with ≥ 1 count, total counts, the highest detection in a cell type with ≥ 200 nuclei, and the detection tier.")

# %%
fig, ax = plt.subplots(figsize=(7.5, 4.2))
order = det.sort_values("pct_detected").reset_index(drop=True)
cols = order.tier.map({"testable": GROUP_BASE[0], "low": GROUP_BASE[1], "not_detected": NS_GREY})
ax.scatter(np.arange(len(order)), order.pct_detected.clip(lower=1e-3), c=cols, s=14)
ax.set_yscale("log"); ax.axhline(1, ls="dotted", color="#666666")
ax.set_xlabel("orphan genes, ranked"); ax.set_ylabel("% nuclei detected (log)")
ax.set_title(f"Detection of {len(order)} orphan genes\n{NOTE}; testable {tiers['testable']}, low {tiers['low']}, not detected {tiers['not_detected']}", loc="left")
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([0], [0], marker="o", ls="", color=c_, label=l_) for l_, c_ in [("testable", GROUP_BASE[0]), ("low", GROUP_BASE[1]), ("not detected", NS_GREY)]], frameon=False, loc="upper left")
fig_show(fig, "detection_rank", f"Percentage of nuclei in which each orphan gene is detected ({NOTE}), coloured by detection tier. Dotted line: 1% of nuclei.")

# %%
big = det_ct[det_ct.n_nuclei >= 200]
M = big[big.gene.isin(det[det.tier != "not_detected"].gene)].pivot(index="gene", columns="celltype", values="pct_detected")
M = M.loc[M.max(1).sort_values(ascending=False).index]
g = sns.clustermap(M, col_cluster=True, row_cluster=True, cmap="viridis", vmax=np.nanpercentile(M.values, 99), figsize=(13, max(8, 0.13 * len(M))),
                   yticklabels=True, xticklabels=True, cbar_kws=dict(label="% nuclei detected"), dendrogram_ratio=(0.08, 0.05))
g.ax_heatmap.tick_params(axis="y", labelsize=5); g.ax_heatmap.tick_params(axis="x", labelsize=7)
g.fig.suptitle(f"Detection of orphan genes per cell type ({NOTE}; cell types with ≥ 200 nuclei)", x=0.02, ha="left")
fig_show(g.fig, "detection_heatmap_celltype", f"Percentage of nuclei with ≥ 1 count per orphan gene (rows) and cell type (columns; ≥ 200 nuclei), {NOTE}. Rows and columns are clustered; genes not detected are omitted.")

# %% [markdown]
# ## Expression-matched control genes

# %%
excl = adata.var_names[adata.var["mt"].values | adata.var["ribo"].values]
ctrl, gs = osc.matched_controls(adata, ORPH, counts_layer="counts", lognorm_layer="lognorm", nbins=20, nctrl=100, min_nuclei=20, exclude=excl, seed=632)
ctrl.to_csv(OUT / "matched_controls.tsv", sep="\t", index=False); gs.reset_index(names="gene").to_csv(OUT / "genome_gene_stats.tsv", sep="\t", index=False)
p1c = OUT / "phase1_subagent" / "matched_controls.tsv"
if p1c.exists():
    old = pd.read_csv(p1c, sep="\t")
    same = old[["orphan_gene", "control_gene"]].reset_index(drop=True).equals(ctrl[["orphan_gene", "control_gene"]].reset_index(drop=True))
    print("cross-check with the Phase-1 controls:", "identical" if same else "different (same procedure; differences come from library versions)")
print(f"{ctrl.orphan_gene.nunique()} orphan genes x 100 controls; {ctrl.control_gene.nunique():,} distinct control genes; "
      f"{(ctrl.drop_duplicates('orphan_gene').widen_radius > 0).sum()} orphan genes needed wider bins")

# %%
cm = ctrl.merge(gs[["mean_lognorm", "det_rate"]], left_on="control_gene", right_index=True).groupby("orphan_gene")[["mean_lognorm", "det_rate"]].median()
om = gs.loc[cm.index, ["mean_lognorm", "det_rate"]]
fig, axs = plt.subplots(1, 2, figsize=(10, 4.3))
for ax, c_, lab in zip(axs, ["mean_lognorm", "det_rate"], ["mean log-normalised expression", "detection rate"]):
    ax.scatter(om[c_], cm[c_], s=12, color=GROUP_BASE[0]); lim = [0, max(om[c_].max(), cm[c_].max()) * 1.05]
    ax.plot(lim, lim, ls="dashed", color="#666666"); ax.set_xlabel(f"orphan gene: {lab}"); ax.set_ylabel(f"median of its 100 controls")
    ax.set_title(lab, loc="left")
fig_show(fig, "matched_controls_check", f"Matching of the control genes: for every orphan gene, its own mean expression and detection rate (x) against the median of its 100 controls (y); dashed line = identity ({NOTE}).")
