# title: Ledger: set-aside paths, null results and evidence audit
# %% [markdown]
# # Ledger: what was set aside, what a null result could have detected, and the evidence audit
#
# "The reasoning behind experiments, including abandoned hypotheses and negative results, is often inaccessible to those who could benefit from them" (van der Schaar, *Nature* 660, 643-645, 2026). This chapter writes that reasoning down in machine-readable form (`abandoned_paths.jsonl`):
#
# - genes that could not be mapped, or are **not assessable at this depth**;
# - **null results** with the **minimum detectable effect** (difference of donor means at 80 % power), so an informative null can be told from an underpowered one;
# - **weakened explanations** with the checks that weakened them;
# - gated steps (the sex comparison) and rejected literature quotes.
#
# The chapter ends with an **independent review** of the board (if one was run) and the **evidence-tier audit**: every statement in the book carries a tier (*measured*, *published*, *proposed*, *speculative*), and proposed or speculative statements must link to evidence.
#
# Library: `bahler-gene-dossier-and-ledger/scripts/dossier.py`.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("11_ledger_and_audit.ipynb")
import yaml
SK = Path.cwd().parent / "claude_skills"
sys.path.insert(0, str(SK / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
bp.add_module_paths(SK)
import orphan_scan as osc, board as bd, dossier as ds
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
sys.path.insert(0, str(Path.cwd().parent / "claude_skills" / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
_added = bp.add_obs_inputs(adata, bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, "geosketch" if use_gs else "full"))
if _added: print("columns joined from the module's full-object inputs (chapter 00b):", _added)
MODE = "geosketch" if use_gs else "full"
P = bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, MODE)
OUT, C, PID = P["output"]["workdir"], P["columns"], "SNIPF632"
rd = lambda f: pd.read_csv(OUT / f, sep="\t", keep_default_na=False)
det, gm, dg = rd("detection_overall.tsv"), rd("gene_map.tsv"), pd.read_csv(OUT / "condition_ipf_vs_control.tsv", sep="\t")
B = bd.load(OUT / "board.yaml"); bt = bd.to_table(B); CHK = bd.checks_table(B)
E = []

# %% [markdown]
# ## Null results and the minimum detectable effect
#
# For each assessable orphan gene and cell type without a significant IPF-vs-Control call, the minimum detectable difference of donor means (log2 CPM) at alpha 0.05 and 80 % power is computed from donor pseudobulks (≥ 10 nuclei) of this object. A null with a minimum detectable effect above 1 (two-fold) is **uninformative at this depth**.

# %%
G = det[det.tier != "not_detected"].gene.tolist()
pb = osc.PB(adata, G, counts_layer=P["layers"]["counts"])
cond = adata.obs.drop_duplicates(C["donor"]).set_index(C["donor"])[C["condition"]].astype(str)
rows = []
cts = dg.celltype.unique()
for ct in cts:
    m = adata.obs[C["celltype"]].astype(str).values == ct
    M, n = pb.aggregate(np.where(m, adata.obs[C["donor"]].astype(str).values, None), min_cells=10)
    c = cond.reindex(M.index)
    a, b = M[c.values == C["condition_levels"][0]], M[c.values == C["condition_levels"][1]]
    for g in M.columns:
        rows.append(dict(gene=g, celltype=ct, n_ipf=len(a), n_control=len(b), mde_log2=ds.mde(a[g], b[g]), diff=a[g].mean() - b[g].mean()))
mdet = pd.DataFrame(rows).merge(dg[["gene", "celltype", "significant", "padj"]], how="left")
mdet.to_csv(OUT / "null_results_mde.tsv", sep="\t", index=False)
nul = mdet[mdet.significant.eq(False)]
print(f"{len(nul):,} null gene x cell type results; uninformative (MDE > 1 log2): {(nul.mde_log2 > 1).mean():.0%}; median MDE {nul.mde_log2.median():.2f}")
summ = nul.groupby("celltype").agg(n_null=("gene", "size"), median_mde=("mde_log2", "median"), frac_uninformative=("mde_log2", lambda s: (s > 1).mean()),
                                   n_ipf=("n_ipf", "first"), n_control=("n_control", "first")).reset_index().sort_values("median_mde")
table_show(summ, "null_mde_by_celltype", f"Null IPF-vs-Control results per cell type: median minimum detectable effect (log2, donor pseudobulks, 80 % power) and the fraction too underpowered to exclude a two-fold change ({NOTE}).", init=True)
for r in summ.itertuples():
    E.append(ds.ledger_entry(PID, "contrast_null", f"{r.n_null} orphan genes without IPF-vs-Control call in {r.celltype}",
                             f"median MDE {r.median_mde:.2f} log2; {r.frac_uninformative:.0%} cannot exclude a two-fold change",
                             data_pointer=f"null_results_mde.tsv#celltype={r.celltype}", reversible_if="more donors or the full object",
                             group=r.celltype, mde_median=float(r.median_mde)))

# %% [markdown]
# ## Genes not mapped or not assessable

# %%
for r in gm[gm.mapping_route.isin(["unresolved", "no_human_ortholog"])].itertuples():
    E.append(ds.ledger_entry(PID, "gene_unresolved", f"{r.yeast_systematic_id} -> '{r.human_symbol}'", f"mapping route {r.mapping_route}",
                             data_pointer="gene_map.tsv", reversible_if="newer dataset annotation or ortholog resource"))
for r in det[det.tier.isin(["not_detected", "low"])].itertuples():
    E.append(ds.ledger_entry(PID, "not_assessable" if r.tier == "not_detected" else "low_detection", r.gene,
                             f"tier {r.tier}: {float(r.pct_detected):.2f} % of nuclei", data_pointer="detection_overall.tsv",
                             reversible_if="whole-cell or deeper data", tier="measured"))

# %% [markdown]
# ## Weakened explanations, gated steps, rejected quotes, dismissed observations

# %%
for r in bt[bt.status == "weakened"].itertuples():
    E.append(ds.ledger_entry(PID, "explanation_weakened", f"{r.explanation}: {r.text}", f"contradicted by {r.contradicts}",
                             data_pointer="board.yaml", reversible_if="a check in another dataset supports it", tier="proposed", group=r.gene))
sg = OUT / "sex_gate.tsv"
if sg.exists() and not pd.read_csv(sg, sep="\t").sex_test_possible.any():
    E.append(ds.ledger_entry(PID, "step_gated", "sex comparison (formal test)", "gate failed: fewer than 2 subjects of each sex per condition",
                             data_pointer="sex_gate.tsv", reversible_if="a dataset with both sexes per condition (e.g. GSE135893)"))
lv = OUT / "transformative_verification.tsv"
LV = pd.read_csv(lv, sep="\t") if lv.exists() else None
if LV is not None:
    for r in LV[~LV.verified.astype(bool)].itertuples():
        E.append(ds.ledger_entry(PID, "quote_rejected", f"{r.id} (PMID {r.pmid})", r.reason, data_pointer="transformative_verification.tsv", tier="speculative"))
fr = OUT / "function_proposals_rejected.tsv"
if fr.exists():
    for r in pd.read_csv(fr, sep="\t").itertuples():
        E.append(ds.ledger_entry(PID, "proposal_rejected", f"{r.gene}: {str(r.text)[:120]}", r.reason, data_pointer="function_proposals_rejected.tsv",
                                 tier="speculative", reversible_if="evidence that the pointer or context check accepts", group=r.gene))
OB = rd("observations.tsv") if (OUT / "observations.tsv").exists() else None
if OB is not None:
    for r in OB[OB.verdict == "dismiss"].itertuples():
        E.append(ds.ledger_entry(PID, "observation_dismissed", f"{r.obs_id}: {r.statement}", r.verdict_note or "analyst verdict", data_pointer="observations.tsv"))
L = ds.write_ledger(E, OUT / "abandoned_paths.jsonl")
table_show(L.kind.value_counts().rename_axis("kind").reset_index(name="entries"), "ledger_summary", "Ledger entries by kind (abandoned_paths.jsonl).")
table_show(L[L.kind.isin(["explanation_weakened", "step_gated", "quote_rejected", "proposal_rejected", "observation_dismissed"])][["entry_id", "kind", "group", "what", "reason", "reversible_if"]],
           "ledger_decisions", "Set-aside explanations, gated steps, rejected quotes, rejected drafted proposals and dismissed observations, each with what would reopen it.")

# %% [markdown]
# ## Independent review of the board

# %%
rv = OUT / "board_review.md"
if rv.exists():
    show(rv.read_text())
    rr = OUT / "board_review_response.md"     # what was verified and changed in response (written after the review)
    if rr.exists():
        show(rr.read_text())
else:
    print("no independent review in this run")

# %% [markdown]
# ## Evidence-tier audit

# %%
A = ds.audit(bt, CHK, LV, OB)
A.to_csv(OUT / "evidence_audit.tsv", sep="\t", index=False)
tiers = bt.tier.value_counts().rename_axis("tier").reset_index(name="explanations")
table_show(tiers, "tier_counts", "Board explanations per evidence tier.")
if len(A):
    table_show(A, "evidence_audit", "Audit findings (rule 1 tier missing; 2 no evidence link; 3 check without traceable value; 4 unverified quote, excluded; 5 section mostly speculative).")
else:
    print("evidence audit: no findings")
