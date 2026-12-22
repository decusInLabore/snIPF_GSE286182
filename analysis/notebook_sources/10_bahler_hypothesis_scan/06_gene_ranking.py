# title: Gene ranking and highlights
# %% [markdown]
# # Which orphan genes show something interesting?
#
# The results of chapters 02–04 are combined into one evidence table, one row per gene × test. A gene's rank is set by:
# 1. the number of **evidence axes** with a significant hit (cell type, cell cycle, disease axis, senescence, G0 arrest, transitional state, HLCA sub-state, IPF vs Control, fibrosis trend);
# 2. the number of hits;
# 3. the largest significant |log2FC|.
#
# Genes with hits get a full section: expression on the UMAP, donor pseudobulks per cell type split by diagnosis, the fibrosis-grade profile in the cell type of their strongest disease or state hit, and the literature counts. **Genes with small or no effects are listed only in a compact table at the end.** Their absence of signal is limited by detection (chapter 01) and by the sketch.
# The sex comparison (chapter 05) is descriptive in this dataset and does not enter the ranking.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("06_gene_ranking.ipynb")
import matplotlib.pyplot as plt, seaborn as sns, textwrap
SKILL = Path.cwd().parent / "claude_skills" / "bahler-gene-scan-core"
sys.path.insert(0, str(SKILL / "scripts")); import orphan_scan as osc
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
sys.path.insert(0, str(Path.cwd().parent / "claude_skills" / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
_added = bp.add_obs_inputs(adata, bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, "geosketch" if use_gs else "full"))
if _added: print("columns joined from the module's full-object inputs (chapter 00b):", _added)
OUT = WORK / "10_bahler_hypothesis_scan" / ("geosketch" if use_gs else "full")
det = pd.read_csv(OUT / "detection_overall.tsv", sep="\t"); gm = pd.read_csv(OUT / "gene_map.tsv", sep="\t", dtype=str, keep_default_na=False)
ann = pd.read_csv(SKILL / "data" / "gene_annotation_human_orthologs.tsv", sep="\t", dtype=str, keep_default_na=False).drop_duplicates("human_symbol")
ct1 = pd.read_csv(OUT / "celltype_one_vs_rest.tsv", sep="\t"); tau = pd.read_csv(OUT / "celltype_tau.tsv", sep="\t")
st = pd.read_csv(OUT / "cell_state_results.tsv", sep="\t"); dg = pd.read_csv(OUT / "condition_ipf_vs_control.tsv", sep="\t")
tr = pd.read_csv(OUT / "condition_fibrosis_trend.tsv", sep="\t")

# %% [markdown]
# ## Evidence table and ranking

# %%
ev = pd.concat([
    ct1.assign(axis="cell type over-representation", context=ct1.celltype, fdr=ct1.fdr_wilcoxon, significant=ct1.over_represented)[["gene", "axis", "context", "log2FC", "fdr", "significant"]],
    st.assign(fdr=st.fdr_wilcoxon)[["gene", "axis", "context", "log2FC", "fdr", "significant"]],
    dg.assign(axis="IPF vs Control", context=dg.celltype, log2FC=dg.logFC, fdr=dg.padj)[["gene", "axis", "context", "log2FC", "fdr", "significant"]],
    tr.assign(axis="fibrosis trend", context=tr.celltype, log2FC=tr.lfc_core_SD, fdr=tr.adj_pval_core_SD)[["gene", "axis", "context", "log2FC", "fdr", "significant"]],
], ignore_index=True)
ev["significant"] = ev.significant.fillna(False).astype(bool)
ev.to_csv(OUT / "evidence_long.tsv", sep="\t", index=False)
rk = osc.rank_genes(ev)
g2y = gm[gm.dataset_symbol != ""].groupby("dataset_symbol").agg(human_symbol=("human_symbol", "first"), yeast_gene=("yeast_systematic_id", lambda s: ", ".join(sorted(set(s)))),
                                                               yeast_name=("yeast_name", lambda s: ", ".join(sorted(set(x for x in s if x)))), paralog_family=("paralog_family", "first"))
rk = rk.merge(g2y, left_on="gene", right_index=True, how="left").merge(det[["gene", "tier", "pct_detected"]], on="gene", how="left") \
       .merge(tau[["gene", "tau", "top_celltype"]], on="gene", how="left") \
       .merge(ann[["human_symbol", "pubmed_total", "pubmed_lung", "pubmed_fibrosis", "pubmed_sen_qui", "uniprot_function", "symbol_ambiguity_flag"]], on="human_symbol", how="left")
rk.insert(0, "rank", np.arange(1, len(rk) + 1))
rk.to_csv(OUT / "gene_ranking.tsv", sep="\t", index=False)
HI = rk[rk.n_axes_hit >= 1].copy(); LO = rk[rk.n_axes_hit == 0].copy()
print(f"{len(rk)} genes ranked; {len(HI)} with ≥ 1 significant hit ({(HI.n_axes_hit >= 2).sum()} on ≥ 2 axes); {len(LO)} without")
axis_n = ev[ev.significant].groupby("axis").gene.nunique().rename("genes with hits").reset_index()
table_show(axis_n, "ranking_axis_counts", f"Number of orphan genes with at least one significant hit per evidence axis ({NOTE}).", init=True)
table_show(HI[["rank", "gene", "yeast_gene", "yeast_name", "n_axes_hit", "n_hits", "axes_hit", "top_hit", "max_abs_log2FC_sig", "best_fdr", "tier", "tau", "top_celltype",
               "pubmed_total", "pubmed_lung", "pubmed_fibrosis", "pubmed_sen_qui"]], "ranking_genes_with_hits",
           f"Orphan genes with at least one significant hit, ranked by the number of evidence axes, hits and the largest significant effect. PubMed counts (title/abstract) put the result in context of how studied the gene is; flagged symbols in the full table ({NOTE}).")

# %%
if len(HI):
    E = ev[ev.gene.isin(HI.gene) & ev.significant].groupby(["gene", "axis"]).log2FC.apply(lambda s: s.loc[s.abs().idxmax()]).unstack("axis")
    E = E.reindex(HI.gene)
    fig, ax = plt.subplots(figsize=(max(7, 0.7 * E.shape[1] + 4), max(4, 0.25 * len(E) + 2)))
    sns.heatmap(E.clip(-4, 4), cmap=sns.blend_palette(HEATMAP_DIVERGING, as_cmap=True), center=0, ax=ax, cbar_kws=dict(label="strongest significant log2FC"),
                linewidths=0.3, linecolor="#F2F2F2")
    ax.set_xlabel(""); ax.set_ylabel(""); ax.tick_params(axis="x", rotation=60, labelsize=8); ax.tick_params(axis="y", labelsize=7)
    ax.set_title(f"Orphan genes with significant hits: strongest effect per evidence axis\n{NOTE}; blank = no significant hit", loc="left")
    fig_show(fig, "ranking_evidence_heatmap", f"Strongest significant log2FC per gene (rows, in rank order) and evidence axis (columns; clipped at ±4). Cell-type and state axes are within-donor contrasts against matched controls; IPF vs Control and fibrosis trend are the patient- and core-level pseudobulk tests ({NOTE}).")

# %% [markdown]
# ## Gene highlights
#
# One panel per gene with hits, in rank order: (a) UMAP expression; (b) donor-level pseudobulk log2 CPM in the cell types where the gene is highest, split by diagnosis; (c) core-level pseudobulk across fibrosis grades in the cell type of the gene's strongest disease, trend or state hit.

# %%
GH = HI.gene.tolist()
pbh = osc.PB(adata, GH, counts_layer="counts")
obs = adata.obs; CT, DON, CORE = obs.clusterName.astype(str).values, obs.meta_Subject.astype(str).values, obs.sampleName.astype(str).values
grp = obs.drop_duplicates("meta_Subject").set_index("meta_Subject").sample_group.astype(str)
core_grade = obs.drop_duplicates("sampleName").set_index("sampleName").fibrosis_grade.astype(str)
GCOL = dict(design["fibrosis_progression"]["grade_colors"]); LEV = list(design["fibrosis_progression"]["grade_levels"])
GRPCOL = obs.drop_duplicates("sample_group").set_index("sample_group").groupColor.astype(str).to_dict()
Ld, _ = pbh.aggregate(np.char.add(np.char.add(CT, "||"), DON), min_cells=10)
Ld["ct"] = [k.split("||")[0] for k in Ld.index]; Ld["group"] = [grp[k.split("||")[1]] for k in Ld.index]
Lc, _ = pbh.aggregate(np.char.add(np.char.add(CT, "||"), CORE), min_cells=10)
Lc["ct"] = [k.split("||")[0] for k in Lc.index]; Lc["grade"] = pd.Categorical([core_grade[k.split("||")[1]] for k in Lc.index], LEV)
items, titems = [], []
for _, r in HI.iterrows():
    g = r.gene
    fig = plt.figure(figsize=(17, 5.6)); gsp = fig.add_gridspec(1, 3, width_ratios=[1, 1.5, 0.9], wspace=0.38)
    a0, a1, a2 = fig.add_subplot(gsp[0]), fig.add_subplot(gsp[1]), fig.add_subplot(gsp[2])
    obs["_g"] = np.asarray(adata[:, g].layers["lognorm"].todense()).ravel()
    embedding_plot(adata, "X_umap", "_g", f"(a) {g}", "log-normalised expression", ax=a0)
    tc = Ld.groupby("ct")[g].mean().sort_values(ascending=False).index[:12]
    d = Ld[Ld.ct.isin(tc)]
    sns.boxplot(d, x="ct", y=g, hue="group", order=tc, ax=a1, palette=GRPCOL, fliersize=0, linewidth=0.6)
    sns.stripplot(d, x="ct", y=g, hue="group", order=tc, ax=a1, palette=GRPCOL, dodge=True, size=2, edgecolor="black", linewidth=0.3, legend=False)
    a1.tick_params(axis="x", rotation=60, labelsize=7); a1.set_xlabel(""); a1.set_ylabel("log2 CPM (donor pseudobulk)"); a1.legend(frameon=False, fontsize=7, title=None)
    a1.set_title("(b) top 12 cell types by expression, by diagnosis", loc="left")
    e = ev[(ev.gene == g) & ev.significant & ev.axis.isin(["IPF vs Control", "fibrosis trend", "disease axis (fibrotic vs healthy-like tertile)",
                                                           "senescence (SenMayo high vs low tertile)", "G0 arrest (high vs low tertile)", "cell cycle (S/G2M vs G1)"])]
    e = e[e.context.isin(Lc.ct.unique())]
    cct = e.loc[e.log2FC.abs().idxmax(), "context"] if len(e) else r.top_celltype
    dc = Lc[Lc.ct == cct]
    sns.boxplot(dc, x="grade", y=g, ax=a2, hue="grade", palette=GCOL, fliersize=0, linewidth=0.6, legend=False)
    sns.stripplot(dc, x="grade", y=g, ax=a2, color="black", size=2.5)
    a2.set_xlabel(""); a2.set_ylabel("log2 CPM (core pseudobulk)"); a2.tick_params(axis="x", rotation=30, labelsize=8)
    a2.set_title(f"(c) {cct} by fibrosis grade", loc="left")
    fig.suptitle(f"#{r['rank']} {g} (yeast {r.yeast_gene} {r.yeast_name}) · {r.n_axes_hit} axes, {r.n_hits} hits · {r.top_hit}", x=0.01, ha="left", fontsize=11)
    base = f"gene_highlight_{safe(g)}"; rn_save_fig(fig, base); plt.close(fig)
    hits_txt = "; ".join(f"{a}: {c} (log2FC {l:.2f})" for a, c, l in ev[(ev.gene == g) & ev.significant].sort_values("log2FC", key=np.abs, ascending=False)[["axis", "context", "log2FC"]].head(8).itertuples(index=False))
    lit = f"PubMed title/abstract hits: total {r.pubmed_total}, lung {r.pubmed_lung}, fibrosis {r.pubmed_fibrosis}, senescence/quiescence {r.pubmed_sen_qui}" + (f" (symbol flagged: {r.symbol_ambiguity_flag})" if isinstance(r.symbol_ambiguity_flag, str) and r.symbol_ambiguity_flag else "")
    fn = textwrap.shorten(str(r.uniprot_function), 300) if isinstance(r.uniprot_function, str) and r.uniprot_function else "no UniProt function annotation"
    items.append(dict(label=f"#{r['rank']} {g}", base=base,
                      text=f"{g} (human ortholog of fission-yeast {r.yeast_gene} {r.yeast_name}; paralog family {r.paralog_family}; detection tier {r.tier}). Significant hits: {hits_txt}. "
                           f"UniProt: {fn}. {lit}. (a) UMAP expression; (b) donor-level pseudobulks in the 12 cell types with the highest expression, by diagnosis; (c) core-level pseudobulks in {cct} by fibrosis grade ({NOTE})."))
    titems.append(dict(label=f"#{r['rank']} {g}", df=ev[ev.gene == g].sort_values(["significant", "fdr"], ascending=[False, True]),
                       base=f"gene_evidence_{safe(g)}", text=f"All tests of {g} across evidence axes (log2FC, FDR, significance call; {NOTE})."))
obs.drop(columns="_g", inplace=True, errors="ignore")
if items:
    show(rn_dropdown_figures("gene_highlights", items, prompt="Select gene:"))
    show(rn_dropdown_tables("gene_evidence_tables", titems, prompt="Select gene:"))

# %% [markdown]
# ## Paralog families
#
# Several yeast genes map to more than one human paralog. The table shows, per yeast gene, which paralog carries the strongest evidence.

# %%
fam = gm[gm.dataset_symbol != ""].merge(rk[["gene", "n_axes_hit", "n_hits", "top_hit", "tier"]], left_on="dataset_symbol", right_on="gene", how="left")
fam = fam[fam.n_paralogs.astype(int) > 1].sort_values(["yeast_systematic_id", "n_axes_hit", "n_hits"], ascending=[True, False, False])
table_show(fam[["yeast_systematic_id", "yeast_name", "paralog_family", "dataset_symbol", "tier", "n_axes_hit", "n_hits", "top_hit"]], "paralog_families",
           f"Multi-paralog families: evidence per human paralog, strongest first within each yeast gene ({NOTE}).")

# %% [markdown]
# ## Genes with small or no effects

# %%
nd = det[det.tier == "not_detected"].gene.tolist()
unres = gm[gm.mapping_route.isin(["unresolved", "no_human_ortholog"])][["yeast_systematic_id", "yeast_name", "human_symbol", "mapping_route"]]
table_show(LO[["rank", "gene", "yeast_gene", "yeast_name", "tier", "pct_detected", "n_tests", "best_fdr", "max_abs_log2FC", "tau", "top_celltype", "pubmed_total"]],
           "ranking_genes_without_hits", f"Orphan genes tested without a significant hit on any axis (best FDR and largest |log2FC| over all tests). Low-tier genes are under-powered; a missing hit is not evidence of absence ({NOTE}).")
nst = int(ev[ev.axis.isin(st.axis.unique())].significant.sum())
if nst == 0:
    print("cell-state axes: no significant hit on the geosketch; power-limited (chapter 03, 'Power of the state tests') - not assessed at this depth")
print("not detected (not assessed at this depth):", ", ".join(nd) if nd else "none")
print("not in the dataset annotation / no human ortholog:", "; ".join(f"{a} {b} -> {c or '-'} ({d})" for a, b, c, d in unres.itertuples(index=False)))
