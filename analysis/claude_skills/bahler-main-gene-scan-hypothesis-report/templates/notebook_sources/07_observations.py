# title: Observations outside the original question
# %% [markdown]
# # What else do the orphan genes show? Observations outside the original question
#
# Chapters 01-06 answered fixed questions: cell types, cell states, disease, fibrosis and sex. This chapter looks for patterns among the scanned genes that **nobody asked about**, because an unexpected pattern can change the question worth asking (van der Schaar, *Nature* 660, 643-645, 2026: tools should notice "phenomena outside an investigation's original purpose").
# It also adds the **evidence from another field** that the human data can be read against: what deleting each gene does in fission yeast.
#
# | sweep | what it flags |
# |---|---|
# | O1 against the working hypothesis | a gene behaving like a proliferation gene (up in S/G2M, down in G0-arrest- or SenMayo-high nuclei), although the lab hypothesis places these genes in quiescent cells |
# | O2 paralog discordance | paralogs of one yeast gene moving in opposite directions, or peaking in different cell types |
# | O3 orphan co-variation | scanned genes co-varying across donors as one programme, more than matched control genes do |
# | O4 composition vs expression | a gene marking a cell type whose share of nuclei changes with disease |
# | O5 effect outside the home cell type | a disease or fibrosis effect in a cell type other than the gene's own enriched one |
# | O6 set-level shift | the scanned genes as a set responding more or less than matched control sets |
#
# Every observation is **measured** and only says what was seen. Each gets a verdict column for the analyst (*keep*, *explain*, *dismiss*). Verdicts are kept when the chapter is re-run. Kept observations feed the hypothesis board (chapter 08).
#
# Libraries: `bahler-observation-harvest/scripts/harvest.py`, `bahler-cross-species-evidence/scripts/pombase_evidence.py`.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("07_observations.ipynb")
import matplotlib.pyplot as plt, seaborn as sns
SK = Path.cwd().parent / "claude_skills"
sys.path.insert(0, str(SK / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
bp.add_module_paths(SK)
import orphan_scan as osc, harvest as hv, pombase_evidence as pe
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
sys.path.insert(0, str(Path.cwd().parent / "claude_skills" / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
_added = bp.add_obs_inputs(adata, bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, "geosketch" if use_gs else "full"))
if _added: print("columns joined from the module's full-object inputs (chapter 00b):", _added)
MODE = "geosketch" if use_gs else "full"
P = bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, MODE)
OUT, SH = P["output"]["workdir"], P["output"]["shared"]; C = P["columns"]
rd = lambda f: pd.read_csv(OUT / f, sep="\t")
det, ctrl, gm = rd("detection_overall.tsv"), rd("matched_controls.tsv"), pd.read_csv(OUT / "gene_map.tsv", sep="\t", dtype=str, keep_default_na=False)
st, ct1, tau = rd("cell_state_results.tsv"), rd("celltype_one_vs_rest.tsv"), rd("celltype_tau.tsv")
dg, tr = rd("condition_ipf_vs_control.tsv"), rd("condition_fibrosis_trend.tsv")
cal_dg, cal_tr = rd("condition_ipf_vs_control_set_calibration.tsv"), rd("condition_fibrosis_trend_set_calibration.tsv")
GENES = det.loc[det.tier != "not_detected", "gene"].tolist()
print(NOTE, f"| {len(GENES)} assessable genes | output {OUT}")

# %% [markdown]
# ## Evidence from another field: fission-yeast deletion phenotypes (PomBase)
#
# PomBase curates the phenotypes of every *S. pombe* deletion mutant, including the Bähler lab's genome-wide phenomics screen (Rodríguez-López et al. 2023, PMID 37787768), and GO annotations. Deletion phenotypes are grouped into themes. *Quiescence / G0 survival* (changed viability in G0, in stationary phase or upon starvation, G0 entry or exit; matched on the phenotype name only, so a growth assay that merely ran to stationary phase does not count) is the theme that speaks directly to the lab's working hypothesis.
#
# **Base rate.** About half of these genes carry such a phenotype, because the lab's own genome-wide screens measured stationary-phase and G0 viability for every deletion strain. A yeast G0 phenotype is therefore common in this list and, on its own, does not single a gene out; it gains weight when the human ortholog's own data point the same way (board check `yeast_phenotype`).
# These are **published** observations in yeast; whether they carry over to the human orthologs is exactly what the board tests.

# %%
gl = osc.load_gene_list(SK / "bahler-gene-scan-core" / "data" / "jurg_bahler_gene_list_2026_24.tsv")
YIDS = gl["Systematic ID"].dropna().unique().tolist()
PB_DIR = SH / "pombase"; PB_DIR.mkdir(parents=True, exist_ok=True)
ph = pe.phenotypes(YIDS, PB_DIR); th = pe.themes(ph, YIDS); go = pe.go_terms(YIDS, PB_DIR); ys = pe.gene_summary(YIDS, ph, th, go)
for n, d in [("pombase_phenotypes_long", ph), ("pombase_phenotype_themes", th), ("pombase_go_annotations", go), ("pombase_gene_summary", ys)]:
    d.to_csv(OUT / f"{n}.tsv", sep="\t", index=False)
dates = {f.name.replace(".download_date", ""): f.read_text().strip() for f in PB_DIR.glob("*.download_date")}
print(f"{len(YIDS)} yeast genes | {len(ph):,} phenotype annotations ({int(ph.phenomics_screen.sum()):,} from the Bähler phenomics screen) | "
      f"{int(ys.quiescence_G0_phenotype.sum())} genes with a quiescence/G0-survival deletion phenotype | downloads: {dates}")
ysx = ys.merge(gl[["Systematic ID", "Gene name", "Human orthologs"]].rename(columns={"Systematic ID": "yeast_systematic_id"}), how="left")
table_show(ysx[["yeast_systematic_id", "Gene name", "Human orthologs", "deletion_viability", "n_deletion_abnormal", "n_phenomics_screen",
                "quiescence_G0_phenotype", "quiescence_G0_examples", "top_themes", "go_process_experimental"]].sort_values("n_deletion_abnormal", ascending=False),
           "pombase_gene_summary", "Fission-yeast evidence per gene (PomBase, published): deletion viability, abnormal deletion phenotypes (all / from the Bähler phenomics screen), quiescence or G0-survival phenotypes, top phenotype themes and experimental GO process terms.", init=True)

# %%
tt = th[th.n_abnormal > 0].pivot_table(index="theme", values="yeast_systematic_id", aggfunc="nunique").sort_values("yeast_systematic_id")
fig, ax = plt.subplots(figsize=(7, 4))
ax.barh(tt.index, tt.yeast_systematic_id, color="#555555"); ax.set_xlabel("yeast genes with >= 1 abnormal deletion phenotype"); ax.set_title("Deletion phenotype themes of the gene list (PomBase)")
fig_show(fig, "pombase_themes", "Number of gene-list yeast genes whose deletion mutant shows at least one abnormal phenotype per theme (PomBase phenotype annotations; deletion alleles; wild-type-like calls excluded).")

# %% [markdown]
# ## Sweeps O1, O2, O4, O5, O6 (result tables of chapters 02-04)

# %%
rows = []
rows += hv.against_hypothesis(st)
rows += hv.paralog_discordance(gm, dg, tau)
comp, LV = hv.composition_shift(adata.obs, C["celltype"], C["donor"], C["condition"], levels=C["condition_levels"])
comp.to_csv(OUT / "composition_shift.tsv", sep="\t", index=False)
rows += hv.composition_vs_expression(ct1, comp, LV)
rows += hv.effect_outside_home(ct1, dg, tr)
rows += hv.set_level(cal_dg, "IPF vs Control") + hv.set_level(cal_tr, "the fibrosis trend")
print({k: sum(r["kind"].startswith(k) for r in rows) for k in ["O1", "O2", "O4", "O5", "O6"]})
table_show(comp.sort_values("padj"), "composition_shift", f"Share of each donor's nuclei per cell type, {LV[0]} vs {LV[1]} (median fractions, log2 ratio, Mann-Whitney over donors, BH; {NOTE}: the geosketch over-samples rare types, so fractions are relative, not absolute).")

# %% [markdown]
# ## Sweep O3: do the orphan genes co-vary as one programme?
#
# Donor pseudobulks per cell type (≥ 10 nuclei), log2 CPM, each gene centred within its cell type, so cell identity cannot drive the correlation. Orphan genes are clustered by correlation (average linkage, r ≥ 0.5 within a module, ≥ 3 genes). Each module's mean pairwise r is compared with 200 modules built by swapping every member for one of its own expression-matched controls.

# %%
pb = osc.PB(adata, GENES + ctrl.control_gene.tolist(), counts_layer=P["layers"]["counts"])
Mc, ctk = hv.centred_pseudobulk(pb, adata.obs[C["celltype"]].astype(str).values, adata.obs[C["donor"]].astype(str).values)
o3, mods = hv.orphan_covariation(Mc, GENES, ctrl[ctrl.orphan_gene.isin(GENES)], seed=P["hypotheses"]["seed"])
rows += o3
mods.to_csv(OUT / "orphan_modules.tsv", sep="\t", index=False)
print(f"{Mc.shape[0]} cell type x donor pseudobulks | {len(mods)} candidate modules | {len(o3)} beyond matched controls (empirical p < 0.05)")
if len(mods):
    table_show(mods.sort_values("p_empirical"), "orphan_modules", f"Modules of co-varying orphan genes (cell-type-centred donor pseudobulks) with their mean pairwise r, the matched-control null and empirical p ({NOTE}).")
    top = mods.sort_values("p_empirical").iloc[0].genes.split(",")
    R = Mc[top].corr()
    g = sns.clustermap(R, cmap="RdBu_r", vmin=-1, vmax=1, figsize=(6, 6))
    g.fig.suptitle(f"Co-variation of module {mods.sort_values('p_empirical').iloc[0].module}", y=1.02)
    fig_show(g.fig, "orphan_module_top", "Pearson correlation of the orphan genes of the strongest module across cell-type-centred donor pseudobulks.")

# %% [markdown]
# ## The observation list
#
# One row per observation, ordered by sweep and strength. The **verdict** column is for the analyst: *keep* (build on it), *explain* (expected, a known reason), *dismiss* (artefact). Until a verdict is set, the board uses every O3 module and every O5 observation of a board gene as context, and builds nothing on the others.

# %%
obs_tbl = hv.assemble(rows, OUT / "observations.tsv")
table_show(obs_tbl, "observations", f"Observations outside the original question ({len(obs_tbl)}; tier measured; verdict pending until the analyst reviews them; {NOTE}).")
print(obs_tbl.kind.value_counts().to_string())
