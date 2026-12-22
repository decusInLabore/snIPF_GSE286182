# title: Re-tests in three independent whole-cell cohorts
# %% [markdown]
# # Do the open explanations hold up in independent cohorts? Re-tests in three whole-cell scRNA-seq studies
#
# Chapter 09 left most explanations *alive*: this dataset could not decide between them. Here every open explanation, and every favoured one, is re-tested in three
# **independent IPF and control cohorts of whole-cell scRNA-seq**: GSE136831 (Adams et al. 2020), GSE135893 (Habermann et al. 2020) and
# GSE128033 (Morse et al. 2019). They are integrated in project 578's object, which is **read in place and never modified**: it is opened
# read-only and its md5 is checked before and after this chapter (analyst decision 2026-12-22).
#
# Whole-cell data separates two technical rivals by design. Ambient RNA in nuclei preparations differs from that in whole-cell preparations, and the three cohorts add donors.
#
# **How a test is run.** Each explanation gets one pre-specified test per prediction, in the reference cell type mapped to the cell type of this dataset (HLCA labels; the mapping and its confidence are in the params file). Tests use donor pseudobulks (≥ 10 cells per donor and cell type):
#
# - **between donors** (IPF vs Control): pooled over cohorts by a regression on donor log2 CPM with cohort as covariate; per cohort a Mann-Whitney test;
# - **within donors** (G0-arrest and SenMayo tertiles, S/G2M vs G1 cells, one cell type vs the rest): donor differences pooled, Wilcoxon signed-rank; tertiles are formed within cohort and cell type.
#
# **Effect-present rule** (as in chapter 09). A re-test of a condition effect needs a significant IPF-vs-Control effect of the gene in that cell type here; a re-test of a cell-type enrichment needs a significant over-representation here. Otherwise the check is *not testable*: replicating the sign of a null effect says nothing.
#
# **Decision rule** (nominal, as in chapter 09; revised after the independent review below). *pass* = pooled p < 0.05 in the predicted direction and no cohort significant the other way. *fail* = pooled p < 0.05 in the opposite direction. State checks (G0-arrest and SenMayo tertiles, S/G2M vs G1) and cell-type enrichment also need an empirical p < 0.05 against 100 expression-matched control genes (re-matched in the reference): a shift the control genes show equally is not specific to the gene. "Absent" (no condition effect in the home cell type; the effect is not present in whole cells) is an **equivalence** call: the whole 95 % interval lies within ±0.585 log2 (1.5-fold) and no cohort is significant. Anything else is *inconclusive*. The persistence checks for technical rivals (effect present, enrichment) use the reference's ambient-corrected (decontX) counts. **Composition** is tested within sub-states: the mapped HLCA type is split by the reference's Leiden clusters (resolution 1.0), the IPF effect is estimated within each sub-state (≥ 3 donors per group) and the estimates are combined by inverse variance. If the effect persists within sub-states, a shift in sub-state mix cannot explain it. **Quiescence vs senescence** is tested with a within-donor joint model (expression on both the G0-arrest and the SenMayo score, per donor with ≥ 20 cells), so each programme is assessed with the other held fixed; the mean coefficient must reach 0.1 log expression per SD of the score. A gene-function explanation's disease-axis check becomes a non-deciding proxy (direction of the IPF effect).
#
# **Effect on the board.** A replication test can decide a biological explanation, as a state check in chapter 09 can. A whole-cell persistence test (effect present, cell-type enrichment, persistence within the fine label) decides the technical rivals. Every status change is logged; nothing is deleted. The board after chapter 09 is kept as `board_tier1.yaml`; this chapter always starts from it.
#
# Library: `bahler-discriminating-tests/scripts/tier2_checks.py`.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("09b_tier2_replication.ipynb")
import shutil, gc
import matplotlib.pyplot as plt, seaborn as sns
import anndata as ad
SK = Path.cwd().parent / "claude_skills"
sys.path.insert(0, str(SK / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
bp.add_module_paths(SK)
import orphan_scan as osc, board as bd, tier2_checks as t2
use_gs = geosketch_mode(design, USE_GEOSKETCH); MODE = "geosketch" if use_gs else "full"
NOTE = "geosketch, 50,000 nuclei" if use_gs else "full object"
P = bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, MODE)
import tier1_checks as t1; t1.JOINT_MIN = float(P.get("joint_min_coef", t1.JOINT_MIN))
OUT = P["output"]["workdir"]; T = P["tier2_reference"]; TC = T["columns"]; MAP = T["celltype_map"]
REF = Path(T["object"])
md5_before = t2.verify_md5(REF, T.get("md5"))
print(f"reference {REF.name}: md5 {md5_before} (matches the 578 manifest: {md5_before == T.get('md5')})")

# %% [markdown]
# ## The reference cohorts and the cell-type mapping

# %%
obs_cols = list(dict.fromkeys(TC.values()))
robs, rvar, RL = t2.read_reference(REF, obs_cols, [T["layers"]["counts"], T["layers"]["lognorm"], T["layers"]["ambient_corrected"]])
print(f"{len(robs):,} cells x {len(rvar):,} genes")
don = robs.assign(_d=robs[TC["cohort"]].astype(str) + ":" + robs[TC["donor"]].astype(str))
coh = don.drop_duplicates("_d").groupby([TC["cohort"], TC["condition"]]).size().unstack(fill_value=0)
coh["cells"] = robs[TC["cohort"]].value_counts()
table_show(coh.reset_index(), "tier2_cohorts", "Donors per cohort and condition, and cells per cohort, in the reference object (project 578, read only).", init=True)
mp = pd.DataFrame([dict(celltype_here=k, reference_label=v["label"], confidence=v["confidence"]) for k, v in MAP.items()])
cnt = don[don[TC["celltype"]].isin(mp.reference_label)].groupby([TC["celltype"], TC["condition"]])._d.nunique().unstack(fill_value=0)
mp = mp.merge(cnt.add_prefix("donors_").reset_index().rename(columns={TC["celltype"]: "reference_label"}), how="left")
mp["cells"] = mp.reference_label.map(robs[TC["celltype"]].value_counts())
table_show(mp, "tier2_celltype_map", "Cell type of this dataset mapped to the reference HLCA label, with the confidence of the match (analyst approved) and donors / cells in the reference. Results in 'coarser' or 'approximate' types are labelled as such below.")

# %% [markdown]
# ## State scores and matched controls in the reference
# The SenMayo and G0-arrest scores use the same gene sets and the same scoring as chapter 03, computed on the reference's log-normalised layer.
# Matched control genes are re-drawn in the reference with the method of chapter 01 (100 per gene, mean expression x detection bins, mitochondrial and ribosomal genes excluded).

# %%
gsq = pd.read_csv(SK / "bahler-gene-scan-core" / "data" / "genesets_senescence_quiescence.tsv", sep="\t")
LN = RL[T["layers"]["lognorm"]]
robs["senmayo_score"], n_sen = t2.score_genes(LN, rvar, gsq.loc[gsq.set == "SenMayo", "gene"])
g0 = gsq[gsq.set.str.startswith("G0")]
up, n_up = t2.score_genes(LN, rvar, g0.loc[g0.direction.str.lower().str.startswith("up"), "gene"])
dn, n_dn = t2.score_genes(LN, rvar, g0.loc[g0.direction.str.lower().str.startswith("down"), "gene"])
robs["g0_arrest_score"] = up - dn
print(f"SenMayo genes in the reference: {n_sen}; G0-arrest up {n_up} / down {n_dn}")
B = bd.load(OUT / "board_tier1.yaml")          # board after chapter 09 (re-running this chapter always starts from it)
G = sorted({e["gene"] for e in B})
rad = ad.AnnData(obs=pd.DataFrame(index=robs.index.astype(str)), var=pd.DataFrame(index=rvar),
                 layers={"counts": RL[T["layers"]["counts"]], "lognorm": LN})
excl = rvar[rvar.str.match(r"^(MT-|RPL|RPS)")]
ctrl, _ = osc.matched_controls(rad, G, counts_layer="counts", lognorm_layer="lognorm", nbins=20, nctrl=100, min_nuclei=20, exclude=excl, seed=632)
ctrl.to_csv(OUT / "tier2_matched_controls.tsv", sep="\t", index=False)
del rad; gc.collect()
CT_OF = ctrl.groupby("orphan_gene").control_gene.apply(list).to_dict()
R = t2.Reference(robs, rvar, RL[T["layers"]["counts"]], G + ctrl.control_gene.tolist(),
                 dict(TC), T["condition_levels"], ambient=RL[T["layers"]["ambient_corrected"]])
del RL, LN; gc.collect()
print(f"board genes in the reference: {sum(g in R.genes for g in G)}/{len(G)}; pseudobulk genes {len(R.genes):,}")

# %% [markdown]
# ## The re-tests
# Open explanations (status *alive* after chapter 09), and the three *favoured* ones, get the tier-2 checks of their kind; a gene-function explanation gets the translation of its own chapter-09 checks (its disease-axis check becomes the direction of the IPF effect, because the reference has no fibrosis grades). The direction to replicate is the IPF vs Control effect of this dataset in the same cell type (chapter 04).

# %%
cond = pd.read_csv(OUT / "condition_ipf_vs_control.tsv", sep="\t")
ev = pd.read_csv(OUT / "evidence_long.tsv", sep="\t")
sig_here = ev[ev.axis.str.startswith("IPF vs") & ev.significant.astype(bool)]   # as tier 1: the IPF-vs-Control effect only
enr_here = ev[ev.axis.str.contains("cell type over-representation", regex=False) & ev.significant.astype(bool)]
CHK = t2.add_checks(B, MAP, only_status=("alive", "favoured"))
rows, per_all = [], []
for c in CHK.itertuples():
    ctx = str(c.context); ref_ct = MAP.get(ctx, {}).get("label")
    r = cond[(cond.gene == c.gene) & (cond.celltype == ctx)]
    sh = sig_here[(sig_here.gene == c.gene) & (sig_here.context.astype(str) == ctx)]
    eff = bool(len(sh))
    d = int(np.sign(sh.log2FC.iloc[0])) if eff else (int(np.sign(r.logFC.iloc[0])) if len(r) else 0)   # direction to replicate
    enr = bool(len(enr_here[(enr_here.gene == c.gene) & (enr_here.context.astype(str) == ctx)]))
    try:
        o, v, e, per = t2.run_check(R, c.check, c.gene, ref_ct, CT_OF.get(c.gene, []), d, eff, dict(label=T["label"], finer_label=TC.get("finer_label")), enriched632=enr)
    except Exception as ex:   # noqa: BLE001 - one failing check must not stop the others
        o, v, e, per = "not_testable", f"error: {ex}", "", None
    conf = MAP.get(ctx, {}).get("confidence", "not mapped")
    rows.append(dict(check_id=c.check_id, gene=c.gene, explanation=c.explanation, kind=c.kind, context=ctx, reference_celltype=ref_ct,
                     mapping=conf, check=c.check, if_passes=c.if_passes, effect_here=("up" if d > 0 else "down" if d < 0 else "none") + (" (significant)" if eff else ""),
                     outcome=o, value=v + ("" if conf == "exact" else f" [mapping {conf}]"), evidence=e))
    if per is not None and len(per):
        per_all.append(per.assign(check_id=c.check_id, gene=c.gene, explanation=c.explanation, context=ctx, reference_celltype=ref_ct))
RT = pd.DataFrame(rows); PER = pd.concat(per_all, ignore_index=True) if per_all else pd.DataFrame()
RT.to_csv(OUT / "tier2_check_results.tsv", sep="\t", index=False); PER.to_csv(OUT / "tier2_per_cohort.tsv", sep="\t", index=False)
print(f"{RT.explanation.nunique()} open explanations, {len(RT)} tier-2 checks; outcomes:", RT.outcome.value_counts().to_dict())
table_show(RT[["gene", "explanation", "kind", "context", "reference_celltype", "mapping", "check", "effect_here", "outcome", "value"]], "tier2_checks",
           f"All tier-2 checks: reference cell type, mapping confidence, the direction to replicate, outcome and the numbers (pooled over the three cohorts and per cohort; nominal alpha 0.05; this dataset: {NOTE}).")

# %%
if len(PER):
    pc = PER.dropna(subset=["diff"]).copy()
    pc["label"] = pc.gene + " · " + pc.check.str.replace("rep_", "", regex=False) + " · " + pc.context
    top = RT[RT.outcome.isin(["pass", "fail"])].check_id
    pc = pc[pc.check_id.isin(top)]
    if len(pc):
        order = pc.groupby("label")["diff"].mean().sort_values().index
        fig, ax = plt.subplots(figsize=(8, 0.32 * len(order) + 1.6))
        cols = {"GSE136831": "#1F78B4", "GSE135893": "#33A02C", "GSE128033": "#E66101"}
        ypos = {l: i for i, l in enumerate(order)}
        for _, r in pc.iterrows():
            ax.scatter(r["diff"], ypos[r.label], color=cols.get(r.cohort, "grey"), s=28, edgecolor="black" if r.p < 0.05 else "none", zorder=3)
        ax.axvline(0, color="grey", lw=0.8); ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=7)
        ax.set_xlabel("effect per cohort (log2; difference of donor means or mean donor difference)")
        for c_, col in cols.items(): ax.scatter([], [], color=col, label=c_)
        ax.legend(fontsize=7, loc="lower right", title="cohort (black edge: p < 0.05)", title_fontsize=7)
        fig_show(fig, "tier2_forest", "Per-cohort effects of every tier-2 check that passed or failed (pooled decision in the table above). Colours: cohort; a black edge marks p < 0.05 within that cohort.")

# %% [markdown]
# ## The board after the re-tests

# %%
B = bd.apply_checks(B, RT[["check_id", "outcome", "value", "evidence"]], run_label=f"tier-2 {T['label']}")
bd.save(B, OUT / "board.yaml"); bt = bd.to_table(B); bt.to_csv(OUT / "board.tsv", sep="\t", index=False)
b1 = bd.to_table(bd.load(OUT / "board_tier1.yaml"))[["explanation", "status"]].rename(columns={"status": "after_tier1"})
chg = bt.merge(b1, on="explanation")
chg = chg[chg.status != chg.after_tier1]
print("status after tier 1:", b1.after_tier1.value_counts().to_dict(), "| after tier 2:", bt.status.value_counts().to_dict())
table_show(pd.crosstab(chg.after_tier1, chg.status).reset_index() if len(chg) else pd.DataFrame({"note": ["no status changed"]}), "tier2_status_moves",
           "Status moves caused by the re-tests (rows: status after chapter 09; columns: status now).")
if len(chg):
    table_show(chg[["gene", "explanation", "kind", "context", "after_tier1", "status", "text", "supports", "contradicts"]], "tier2_changed",
               "Explanations whose status changed with the re-tests, with the check ids behind them.")
pal = {"favoured": "#1B7837", "alive": "#BBBBBB", "weakened": "#B2182B"}
mat = bt.pivot_table(index="gene", columns="kind", values="status", aggfunc=lambda s: "favoured" if "favoured" in set(s) else ("alive" if "alive" in set(s) else "weakened"))
mat = mat.reindex(bt.drop_duplicates("gene").sort_values("rank").gene)
num = mat.replace({"favoured": 1, "alive": 0, "weakened": -1}).infer_objects(copy=False)
fig, ax = plt.subplots(figsize=(1.0 * mat.shape[1] + 2, 0.38 * mat.shape[0] + 1.5))
sns.heatmap(num.astype(float), cmap=sns.color_palette([pal["weakened"], pal["alive"], pal["favoured"]], as_cmap=True), vmin=-1, vmax=1,
            cbar=False, linewidths=0.5, linecolor="white", ax=ax, mask=num.isna())
ax.set_xlabel(""); ax.set_ylabel(""); ax.set_title("Explanation status after the re-tests (green favoured, grey alive, red weakened)")
fig_show(fig, "board_status_tier2", "Status of each explanation kind per board gene after chapter 09 and the re-tests in the three cohorts (best status per gene and kind; blank: not applicable).")

# %%
md5_after = t2.verify_md5(REF, md5_before)
print(f"reference md5 after the chapter: {md5_after} (unchanged: {md5_after == md5_before})")

# %% [markdown]
# ## Independent review of the re-tests
# A language model (Claude, Fable), given only the code, the parameter block and the result tables, reviewed the re-tests as a sceptic (prompt `templates/prompts/tier2_review.md`). Its points were checked against the code; the response says what was changed. The review is *speculative* until checked.

# %%
for f, title in (("tier2_review.md", "Review (model-drafted)"), ("tier2_review_response.md", "Response (analysis)")):
    p_ = OUT / f
    show(f"### {title}\n\n" + (p_.read_text() if p_.exists() else "_not yet available in this run_"))
