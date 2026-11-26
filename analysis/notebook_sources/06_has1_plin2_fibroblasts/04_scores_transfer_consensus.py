# title: Signature scores, fibroblast-only label transfer and consensus calls
# %% [markdown]
# # Signature scores, fibroblast-only reference transfer and consensus candidate calls
#
# Three independent lines of evidence are collected for every fibroblast nucleus and combined into a **consensus candidate call**:
#
# | line | method | call |
# |---|---|---|
# | 1. subcluster enrichment | chapter-03 subcluster (Leiden r = 1.0) mean signature score above the permutation null **and** above the other fibroblasts | subcluster enriched |
# | 2. nucleus score | per-nucleus signature score vs 1,000 detection-matched random gene sets (empirical p, BH across fibroblast nuclei) | q < 0.05 |
# | 3. reference transfer | CellTypist logistic regression trained on the four **GSE135893 fibroblast states only** (Fibroblasts, Myofibroblasts, HAS1 High, PLIN2+), restricted to genes detected in >= 5 % of project fibroblast nuclei; scANVI/scArches surgery as a second method | label = state, probability >= 0.5 |
#
# Signature score (used for the null): mean log1p(CP10k) of the decontX counts over the positive genes minus the mean over the negative genes. Null sets replace every
# signature gene by a random gene from the same detection-rate bin (20 quantile bins of the fibroblast detection rate), separately for positive and negative genes.
# AUCell (decoupler) is reported as a rank-based second score. The project object is read only; no column is written to the h5ad.
#
# Leave-one-donor-out (LODO) on the reference shows whether the states are predictable on unseen donors. **All HAS1 High Fibroblasts of GSE135893 come from one
# donor (TILD001)**, so when that donor is held out the model has no HAS1 High training cells, and when any other donor is held out there are no HAS1 High test cells.
#
# ::: {.callout-important title="Key framing (geosketch pilot)"}
# Discrete **HAS1-high / PLIN2+ fibroblasts** (Habermann et al. 2020) are **not resolvable** in these single-nucleus data: HAS1 is detected in 0.05 % of
# fibroblast nuclei, PLIN2 is partly ambient, no nucleus passes all three evidence lines (0 consensus nuclei) and the reference HAS1-high population comes from
# one donor. The annotation `cta_celltypes_including_HAS1_and_PLIN2_Fibs` carries the top-decile reference-**programme** states `HAS1prog_high_Fibroblast` and
# `PLIN2prog_high_Fibroblast` (analyst decision 2026-11-25), not the published cell types.
# :::

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Compare gene-set scores with a null of random sets matched for detection, especially in sparse nuclear data where a few detected genes drive the score.
# - Validate label transfer on held-out donors of the reference before trusting it on the query; a state seen in one donor cannot be validated this way.
#
# Further reading: [Annotation / label transfer](https://www.sc-best-practices.org/cellular_structure/annotation.html){target="_blank"} · [Gene-set scoring](https://www.sc-best-practices.org/conditions/gsea_pathway.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("04_scores_transfer_consensus.ipynb")
import time, warnings, yaml, hashlib
import scipy.sparse as sp, scanpy as sc, anndata as ad
import matplotlib.pyplot as plt, seaborn as sns
from scipy import stats
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings("ignore")
T0 = time.time()
use_gs = geosketch_mode(design, USE_GEOSKETCH)
MOD = WORK / "06_has1_plin2_fibroblasts"; REFO = MOD / "reference_GSE135893"
BASE = MOD / ("geosketch" if use_gs else "full"); OUT = BASE / "identification"
comp = ad.read_h5ad(OUT / "fib_compartment_subset.h5ad")
NOTE = f"{'geosketch' if use_gs else 'full object'} fibroblast compartment, {int((comp.obs.compartment == 'fibroblast').sum()):,} fibroblast + {int((comp.obs.compartment != 'fibroblast').sum()):,} mural outgroup nuclei"
SIGY = yaml.safe_load((DESIGN_YAML.parent / "HAS1_PLIN2_fib_signatures.yaml").read_text())["signatures"]
LIT = pd.read_csv(DESIGN_YAML.parent / "HAS1_PLIN2_fib_markers.csv")
DETG = pd.read_csv(BASE / "all_genes_fibroblast_detection.csv.gz", index_col=0)
REF_STATES = ["Fibroblasts", "Myofibroblasts", "HAS1 High Fibroblasts", "PLIN2+ Fibroblasts"]
STATE = {"HAS1": dict(sig="HAS1hi_sn", label="HAS1 High Fibroblasts", call="HAS1high_Fibroblast"),
         "PLIN2": dict(sig="PLIN2fib_sn", label="PLIN2+ Fibroblasts", call="PLIN2pos_Fibroblast")}
K_NULL, N_BINS, DET_DX, Q_NUC, Q_SUB, P_TRANSFER, MIN_REF_DONOR = 1000, 20, 0.5, 0.05, 0.05, 0.5, 30
RES = comp.uns["fib_subclustering"]["resolutions"]; RES_SEL = comp.uns["fib_subclustering"]["resolution_selected"]
is_fib = (comp.obs.compartment == "fibroblast").values
genes = comp.var_names; gidx = {g: i for i, g in enumerate(genes)}
SETS = {k: {"positive": [g for g in v["positive"] if g in gidx], "negative": [g for g in v.get("negative", []) or [] if g in gidx]} for k, v in SIGY.items()}
for st, d in LIT.groupby("subtype"):
    SETS[f"lit_{st}"] = {"positive": [g for g in d[d.direction == "pos"].gene if g in gidx], "negative": [g for g in d[d.direction == "neg"].gene if g in gidx]}
SETS = {k: v for k, v in SETS.items() if len(v["positive"]) >= 2}
print(NOTE); print(pd.DataFrame({k: {"n_pos": len(v["positive"]), "n_neg": len(v["negative"])} for k, v in SETS.items()}).T.to_string())

# %% [markdown]
# ## Per-nucleus scores and detection-matched permutation null
#
# For each set: observed score, 1,000 null scores per nucleus (sparse matrix product), empirical one-sided p = (1 + #null >= observed) / 1,001, null z-score,
# BH q across the fibroblast nuclei, and the number of positive genes detected in the nucleus. Subcluster-level null: the subcluster mean of the observed score
# against the subcluster means of the same 1,000 null sets, at every Leiden resolution of chapter 03.

# %%
X = comp.X.tocsr()                                   # log1p CP10k decontX (chapter 03)
det = DETG.fib_pct_dx.reindex(genes).fillna(0).values / 100
cand = np.where(det > 0)[0]
bins = pd.qcut(np.log10(det[cand]), N_BINS, labels=False, duplicates="drop")
bin_of = np.full(len(genes), -1); bin_of[cand] = bins
members = {b: cand[bins == b] for b in np.unique(bins)}
rng = np.random.default_rng(632)
def set_matrix(gl, excl, K):
    rows, cols = [], []
    for g in gl:
        b = bin_of[gidx[g]]
        pool = members[b] if b >= 0 else members[min(members)]
        pool = pool[~np.isin(pool, excl)]
        rows.append(rng.choice(pool, K)); cols.append(np.arange(K))
    r = np.concatenate(rows); c = np.concatenate(cols)
    return sp.csr_matrix((np.full(len(r), 1.0 / len(gl)), (r, c)), shape=(len(genes), K))
def obs_vec(gl):
    v = np.zeros(len(genes)); v[[gidx[g] for g in gl]] = 1.0 / len(gl); return v
SC = pd.DataFrame(index=comp.obs_names); NULLS = {}
Xf = X[is_fib]
for k, v in SETS.items():
    excl = np.array([gidx[g] for g in v["positive"] + v["negative"]])
    o = X @ obs_vec(v["positive"]); Np = (X @ set_matrix(v["positive"], excl, K_NULL)).toarray()
    if v["negative"]:
        o = o - X @ obs_vec(v["negative"]); Np = Np - (X @ set_matrix(v["negative"], excl, K_NULL)).toarray()
    p = (1 + (Np >= o[:, None]).sum(1)) / (K_NULL + 1)
    z = (o - Np.mean(1)) / Np.std(1).clip(1e-9)
    q = np.full(len(o), np.nan); q[is_fib] = multipletests(p[is_fib], method="fdr_bh")[1]
    SC[f"{k}_score"], SC[f"{k}_nullz"], SC[f"{k}_p"], SC[f"{k}_q"] = o, z, p, q
    SC[f"{k}_npos_detected"] = np.asarray((comp.layers["decontX_counts"][:, [gidx[g] for g in v["positive"]]] >= DET_DX).sum(1)).ravel()
    NULLS[k] = (o, Np)
print(f"null: {K_NULL} sets per signature, {len(members)} detection bins; scoring done at {(time.time() - T0) / 60:.1f} min")

# %% [markdown]
# ### AUCell (decoupler)
# Rank-based score of the positive and the negative set separately (AUCell, top 5 % of genes per nucleus); the combined AUCell score is positive minus negative.

# %%
import decoupler as dc
net = pd.DataFrame([(f"{k}__{d}", g) for k, v in SETS.items() for d in ("positive", "negative") for g in v[d]], columns=["source", "target"])
tmp = ad.AnnData(X=X.copy(), obs=pd.DataFrame(index=comp.obs_names), var=pd.DataFrame(index=genes))
dc.mt.aucell(tmp, net=net, tmin=1, verbose=False)
au = tmp.obsm["score_aucell"]; del tmp
for k, v in SETS.items():
    SC[f"{k}_AUCell"] = au[f"{k}__positive"].values - (au[f"{k}__negative"].values if v["negative"] else 0)
fs = SC[is_fib]
summ = pd.DataFrame([dict(signature=k, n_pos=len(v["positive"]), n_neg=len(v["negative"]), pct_nuclei_q05=round(100 * (fs[f"{k}_q"] < Q_NUC).mean(), 2),
                          n_nuclei_q05=int((fs[f"{k}_q"] < Q_NUC).sum()), pct_nuclei_p01=round(100 * (fs[f"{k}_p"] <= 0.01).mean(), 2),
                          median_nullz=round(fs[f"{k}_nullz"].median(), 3), spearman_score_vs_AUCell=round(stats.spearmanr(fs[f"{k}_score"], fs[f"{k}_AUCell"])[0], 3),
                          spearman_vs_decontX_contamination=round(stats.spearmanr(fs[f"{k}_score"], comp.obs.decontX_contamination[is_fib])[0], 3),
                          spearman_vs_nUMI=round(stats.spearmanr(fs[f"{k}_score"], comp.obs.nUMI[is_fib])[0], 3),
                          median_pos_genes_detected=float(fs[f"{k}_npos_detected"].median())) for k, v in SETS.items()])
summ.to_csv(OUT / "signature_null_summary.csv", index=False)
print(summ.to_string(index=False))
show(rn_tables_init())
table_show(summ, "sig_null_summary", f"Signature scores in fibroblast nuclei against {K_NULL} detection-matched random sets ({NOTE}): % / number of nuclei with BH q < {Q_NUC} and with empirical p <= 0.01 (expected 1 % by chance), median null z, agreement with AUCell, and correlation with decontX contamination and library size (ambient / depth check).")

# %% [markdown]
# ### Subcluster enrichment at every resolution
# A cluster is **enriched** when (a) its mean score is above the null of cluster means (empirical p, BH over the clusters of that resolution, q < 0.05) and
# (b) its nuclei score higher than the other fibroblasts (one-sided Wilcoxon, BH q < 0.05, positive difference of medians).

# %%
cell = pd.read_csv(OUT / "fib_subclusters_per_nucleus.csv.gz", index_col=0).reindex(comp.obs_names[is_fib])
er = []
for k in SETS:
    o, Np = NULLS[k]; of, Nf = o[is_fib], Np[is_fib]
    for r in RES:
        lab = cell[f"fsub_r{r}"].astype(str).values
        rows = []
        for c_ in np.unique(lab):
            m = lab == c_
            om, nm = of[m].mean(), Nf[m].mean(0)
            pn = (1 + (nm >= om).sum()) / (K_NULL + 1)
            w = stats.mannwhitneyu(of[m], of[~m], alternative="greater").pvalue
            rows.append(dict(signature=k, resolution=r, cluster=c_, n_nuclei=int(m.sum()), mean_score=om, null_mean=nm.mean(), null_z=(om - nm.mean()) / max(nm.std(), 1e-9),
                             p_null=pn, delta_median_vs_rest=np.median(of[m]) - np.median(of[~m]), p_vs_rest=w))
        d = pd.DataFrame(rows); d["q_null"] = multipletests(d.p_null, method="fdr_bh")[1]; d["q_vs_rest"] = multipletests(d.p_vs_rest, method="fdr_bh")[1]
        d["enriched"] = (d.q_null < Q_SUB) & (d.q_vs_rest < Q_SUB) & (d.delta_median_vs_rest > 0)
        er.append(d)
ENR = pd.concat(er, ignore_index=True); ENR.to_csv(OUT / "subcluster_signature_enrichment_all_resolutions.csv", index=False, float_format="%.4g")
sel = ENR[ENR.resolution == RES_SEL]
print(sel[sel.signature.isin(["HAS1hi_sn", "PLIN2fib_sn", "HAS1hi_table", "PLIN2fib_table"])].pivot_table(index="cluster", columns="signature", values="null_z").round(2).to_string())
print("enriched clusters at the selected resolution:"); print(sel[sel.enriched].groupby("signature").cluster.apply(list).to_string())
table_show(sel.round(4), "sig_subcluster_enrichment", f"Signature enrichment per fibroblast subcluster (Leiden r = {RES_SEL}): cluster mean score vs {K_NULL} null sets (z, empirical p, BH q) and vs the other fibroblasts (difference of medians, one-sided Wilcoxon, BH q); enriched = both q < {Q_SUB} and positive difference ({NOTE}).")

# %%
fibA = comp[is_fib].copy()
for c in ["HAS1hi_sn_nullz", "PLIN2fib_sn_nullz", "HAS1hi_table_nullz", "PLIN2fib_table_nullz", "lit_Subpleural_fibroblast_nullz", "lit_Lipofibroblast_LIMCH1_pos_nullz"]:
    if c in SC.columns: fibA.obs[c] = SC.loc[fibA.obs_names, c].values
cols_plot = [c for c in ["HAS1hi_sn_nullz", "PLIN2fib_sn_nullz", "HAS1hi_table_nullz", "PLIN2fib_table_nullz", "lit_Subpleural_fibroblast_nullz", "lit_Lipofibroblast_LIMCH1_pos_nullz"] if c in fibA.obs]
items = []                                                   # one figure per signature in a JS-free drop-down
for c in cols_plot:
    v = fibA.obs[c]; lim = np.nanpercentile(np.abs(v), 99)
    xy = fibA.obsm["X_umap_fibsub"]; o_ = np.argsort(v.values)
    fig, ax = plt.subplots(figsize=(7, 5.8))
    s_ = ax.scatter(xy[o_, 0], xy[o_, 1], c=v.values[o_], cmap="RdBu_r", vmin=-lim, vmax=lim, s=3, linewidths=0, rasterized=True)
    plt.colorbar(s_, ax=ax, fraction=0.04, label="z vs null"); ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
    pq = 100 * (SC.loc[fibA.obs_names, c.replace('_nullz', '_q')] < Q_NUC).mean()
    ax.set_title(f"{c.replace('_nullz', '')}\n{pq:.2f} % nuclei q < {Q_NUC}", loc="left", fontsize=10)
    ax.set_xlabel("fibroblast sub-UMAP 1"); ax.set_ylabel("fibroblast sub-UMAP 2"); fig.tight_layout()
    base = f"score_subUMAP_nullz_{safe(c.replace('_nullz', ''))}"; rn_save_fig(fig, base); plt.close(fig)
    items.append(dict(label=c.replace("_nullz", ""), base=base,
                      text=f"{c.replace('_nullz', '')} score on the fibroblast sub-UMAP, as z-score against {K_NULL} detection-matched random gene sets (red = above null); "
                           f"{pq:.2f} % of nuclei reach BH q < {Q_NUC} ({NOTE})."))
show(rn_dropdown_figures("score_subumap_nullz", items, prompt="Select signature:"))

# %% [markdown]
# ## Fibroblast-only reference: CellTypist
#
# Training data: GSE135893 mesenchymal cells of the four fibroblast states (raw counts -> log1p CP10k over all genes), restricted to the genes detected in >= 5 % of the
# project fibroblast nuclei. Logistic regression (CellTypist, balanced classes, no feature selection). The query is the project compartment (log1p CP10k decontX, same genes);
# the mural outgroup is predicted too as a sanity check (it has no matching class).

# %%
import celltypist
ref = ad.read_h5ad(REFO / "GSE135893_mesenchymal.h5ad"); ref = ref[ref.obs.celltype.isin(REF_STATES)].copy()
ref.layers["counts"] = ref.X.copy(); sc.pp.normalize_total(ref, target_sum=1e4); sc.pp.log1p(ref)
TG = [g for g in DETG.index[DETG.fib_pct_dx >= 5] if g in set(ref.var_names) and g in gidx]
print(f"reference: {ref.n_obs:,} cells, {ref.obs.Sample_Name.nunique()} donors; transfer genes (>= 5 % project detection, in both): {len(TG):,}")
print(pd.crosstab(ref.obs.celltype, ref.obs.Sample_Name.eq("TILD001").map({True: "TILD001", False: "other donors"})).to_string())
def ct_train(a):
    return celltypist.train(a[:, TG].copy(), labels="celltype", check_expression=False, balance_cell_type=True, feature_selection=False, n_jobs=8, max_iter=500)
t1 = time.time(); MODEL = ct_train(ref); print(f"CellTypist training {time.time() - t1:.0f} s")
MODEL.write(str(OUT / "celltypist_GSE135893_fibroblast_states_detectable_genes.pkl"))
qa = ad.AnnData(X=X[:, [gidx[g] for g in TG]].copy(), obs=pd.DataFrame(index=comp.obs_names), var=pd.DataFrame(index=TG))
pr = celltypist.annotate(qa, model=MODEL, majority_voting=False)
P_CT = pr.probability_matrix.copy(); P_CT.index = comp.obs_names
SC["ct_label"] = pr.predicted_labels.predicted_labels.values; SC["ct_prob"] = P_CT.max(1).values
for s_ in REF_STATES: SC[f"ct_prob_{safe(s_)}"] = P_CT[s_].values
tr = pd.crosstab(comp.obs.fsub.astype(str).where(is_fib, comp.obs.clusterName.astype(str)), SC.ct_label)
tr.to_csv(OUT / "celltypist_fibonly_label_by_subcluster.csv")
print(tr.to_string())
print("project fibroblasts, CellTypist fibroblast-only label (prob >= 0.5):", SC[is_fib].loc[SC[is_fib].ct_prob >= P_TRANSFER, "ct_label"].value_counts().to_dict())

# %% [markdown]
# ### Leave-one-donor-out on the reference
# Each donor with >= 30 fibroblast-state cells is held out in turn; the model is retrained on the other donors (same genes) and predicts the held-out cells.

# %%
donors = ref.obs.Sample_Name.value_counts(); donors = list(donors[donors >= MIN_REF_DONOR].index)
lodo = []
t1 = time.time()
for d_ in donors:
    tr_ = ref[ref.obs.Sample_Name != d_]; te = ref[ref.obs.Sample_Name == d_]
    m_ = ct_train(tr_)
    p_ = celltypist.annotate(te[:, TG].copy(), model=m_, majority_voting=False)
    lodo.append(pd.DataFrame({"donor": d_, "true": te.obs.celltype.values, "pred": p_.predicted_labels.predicted_labels.values,
                              "prob": p_.probability_matrix.max(1).values, "train_has_HAS1": int((tr_.obs.celltype == "HAS1 High Fibroblasts").sum())}))
LODO = pd.concat(lodo, ignore_index=True); LODO.to_csv(OUT / "celltypist_LODO_reference_predictions.csv.gz", index=False)
conf = pd.crosstab(LODO.true, LODO.pred, normalize="index").reindex(index=REF_STATES, columns=REF_STATES).fillna(0)
rec = pd.DataFrame([dict(state=s_, n_test=int((LODO.true == s_).sum()), n_test_donors=LODO[LODO.true == s_].donor.nunique(),
                         recall=round(((LODO.true == s_) & (LODO.pred == s_)).sum() / max((LODO.true == s_).sum(), 1), 3),
                         precision=round(((LODO.true == s_) & (LODO.pred == s_)).sum() / max((LODO.pred == s_).sum(), 1), 3)) for s_ in REF_STATES])
t001 = LODO[LODO.donor == "TILD001"]; t001c = pd.crosstab(t001.true, t001.pred)
noT = LODO[LODO.donor != "TILD001"]
rec_noT = pd.DataFrame([dict(state=s_, n_test=int((noT.true == s_).sum()), recall_excl_TILD001=round(((noT.true == s_) & (noT.pred == s_)).sum() / max((noT.true == s_).sum(), 1), 3)) for s_ in REF_STATES])
rec = rec.merge(rec_noT[["state", "recall_excl_TILD001"]], on="state")
print(f"LODO: {len(donors)} donors, {time.time() - t1:.0f} s"); print(rec.to_string(index=False)); print("TILD001 held out:"); print(t001c.to_string())
t001c.to_csv(OUT / "celltypist_LODO_TILD001_confusion.csv"); rec.to_csv(OUT / "celltypist_LODO_recall.csv", index=False)
table_show(rec, "transfer_LODO_recall", f"CellTypist fibroblast-only model, leave-one-donor-out on GSE135893 ({len(donors)} donors with >= {MIN_REF_DONOR} cells, {len(TG):,} project-detectable genes): recall and precision per state, pooled over held-out donors and excluding TILD001. HAS1 High cells exist only in TILD001: when it is held out the model has no HAS1 High training cells, so HAS1 High is not predictable on an unseen donor.")

# %% [markdown]
# ## Second method: scANVI / scArches reference mapping
# scVI (batch = reference donor) -> scANVI on the four reference states, then scArches surgery with the project fibroblast compartment as query (batch = `sampleName`,
# rounded decontX counts), same genes. The query model predicts soft labels. Single-cell reference vs single-nucleus query: the domain shift is large, so this is a cross-check only.

# %%
def _run_scanvi(rq):
    scvi.model.SCVI.setup_anndata(rq, batch_key="batch")
    vae = scvi.model.SCVI(rq, n_latent=20, n_layers=2, encode_covariates=True, deeply_inject_covariates=False, use_layer_norm="both", use_batch_norm="none")
    vae.train(max_epochs=200, early_stopping=True, enable_progress_bar=False)
    lvae = scvi.model.SCANVI.from_scvi_model(vae, unlabeled_category="Unknown", labels_key="label")
    lvae.train(max_epochs=50, n_samples_per_label=200, enable_progress_bar=False)
    qq = ad.AnnData(X=sp.csr_matrix(np.rint(comp.layers["decontX_counts"][:, [gidx[g] for g in TG]].toarray())), obs=pd.DataFrame({"batch": comp.obs.sampleName.astype(str).values, "label": "Unknown"}, index=comp.obs_names), var=pd.DataFrame(index=TG))
    scvi.model.SCANVI.prepare_query_anndata(qq, lvae)
    qm = scvi.model.SCANVI.load_query_data(qq, lvae)
    qm.train(max_epochs=100, plan_kwargs=dict(weight_decay=0.0), check_val_every_n_epoch=10, enable_progress_bar=False)
    sp_ = qm.predict(soft=True); sp_.index = comp.obs_names
    return sp_

SCANVI_CACHE = OUT / "scanvi_scarches_query_soft_predictions.csv.gz"     # cached: the CPU surgery takes ~20 min; delete the file to recompute
try:
    if SCANVI_CACHE.exists():
        sp_ = pd.read_csv(SCANVI_CACHE, index_col=0).reindex(comp.obs_names); print(f"scANVI predictions read from cache {SCANVI_CACHE.name}")
    else:
        sp_ = None
    import scvi, torch
    torch.set_num_threads(8); scvi.settings.seed = 632
    rq = ad.AnnData(X=ref.layers["counts"][:, [list(ref.var_names).index(g) for g in TG]].copy(), obs=ref.obs[["celltype", "Sample_Name"]].copy(), var=pd.DataFrame(index=TG))
    rq.obs["batch"] = rq.obs.Sample_Name.astype(str); rq.obs["label"] = rq.obs.celltype.astype(str)
    t1 = time.time()
    if sp_ is None:
        sp_ = _run_scanvi(rq); sp_.to_csv(SCANVI_CACHE, float_format="%.5g")
    SC["scanvi_label"] = sp_.idxmax(1).values; SC["scanvi_prob"] = sp_.max(1).values
    for s_ in REF_STATES: SC[f"scanvi_prob_{safe(s_)}"] = sp_[s_].values if s_ in sp_ else np.nan
    print(f"scANVI/scArches {time.time() - t1:.0f} s"); SCANVI_OK = True
    print(pd.crosstab(comp.obs.fsub.astype(str).where(is_fib, comp.obs.clusterName.astype(str)), SC.scanvi_label).to_string())
    print("agreement CellTypist vs scANVI (fibroblasts):", round(float((SC.ct_label[is_fib] == SC.scanvi_label[is_fib]).mean()), 3))
except Exception as e:
    print("scANVI/scArches skipped:", type(e).__name__, str(e)[:300]); SCANVI_OK = False

# %%
fig, axs = plt.subplots(1, 3, figsize=(20, 5.6))
pal_ref = {"Fibroblasts": "#3264B9", "Myofibroblasts": "#B9E66E", "HAS1 High Fibroblasts": "#C669FF", "PLIN2+ Fibroblasts": "#FAE618"}
fibA.obs["ct_label"] = SC.loc[fibA.obs_names, "ct_label"].values; fibA.obs["ct_prob"] = SC.loc[fibA.obs_names, "ct_prob"].values
embedding_plot(fibA, "X_umap_fibsub", "ct_label", "CellTypist, GSE135893 fibroblast states only", f"{len(TG):,} project-detectable genes", palette=pal_ref, ax=axs[0], size=3)
embedding_plot(fibA, "X_umap_fibsub", "ct_prob", "CellTypist maximum probability", "", ax=axs[1], size=3)
sns.heatmap(conf, annot=True, fmt=".2f", cmap="Blues", ax=axs[2], cbar=False); axs[2].set_xlabel("predicted (held-out donor)"); axs[2].set_ylabel("reference label")
axs[2].set_title(f"Reference LODO ({len(donors)} donors); HAS1 High = 1 donor", loc="left", fontsize=11)
for a in axs[:2]: a.set_xlabel("fibroblast sub-UMAP 1"); a.set_ylabel("fibroblast sub-UMAP 2")
fig.tight_layout()
fig_show(fig, "transfer_celltypist_fibonly", f"Fibroblast-only CellTypist transfer: predicted GSE135893 state and probability on the project fibroblast sub-UMAP ({NOTE}); right, row-normalised confusion matrix of the leave-one-donor-out test on the reference.")

# %% [markdown]
# ## Consensus candidate calls
#
# Per state (HAS1-high: `HAS1hi_sn` + "HAS1 High Fibroblasts"; PLIN2+: `PLIN2fib_sn` + "PLIN2+ Fibroblasts"), a fibroblast nucleus is a **consensus candidate** when
# all three lines agree: its subcluster (r = 1.0) is enriched, its own score is above the null (q < 0.05) and the CellTypist label is that state with probability >= 0.5.
# Two-of-three and score-defined states (top decile of the null z within fibroblasts, option B) are reported alongside.

# %%
F = SC[is_fib].copy(); F["subcluster"] = cell.fsub.astype(str).values
ob = comp.obs.loc[is_fib]
for c in ["clusterName", "sampleName", "Subject.ID", "sample_group", "fibrosis_grade", "decontX_contamination", "scDblFinder_score", "scDblFinder_class", "nUMI"]:
    F[c] = ob[c].values
for nm, d in STATE.items():
    s_ = d["sig"]
    enr = set(sel[(sel.signature == s_) & sel.enriched].cluster)
    F[f"{nm}_c1_subcluster_enriched"] = F.subcluster.isin(enr)
    F[f"{nm}_c2_score_above_null"] = F[f"{s_}_q"] < Q_NUC
    F[f"{nm}_c3_transfer"] = (F.ct_label == d["label"]) & (F.ct_prob >= P_TRANSFER)
    if SCANVI_OK: F[f"{nm}_scanvi_agrees"] = (F.scanvi_label == d["label"]) & (F.scanvi_prob >= P_TRANSFER)
    cc = F[[f"{nm}_c1_subcluster_enriched", f"{nm}_c2_score_above_null", f"{nm}_c3_transfer"]]
    F[f"{nm}_n_lines"] = cc.sum(1); F[f"{nm}_consensus"] = F[f"{nm}_n_lines"] == 3
    F[f"{nm}_topdecile"] = F[f"{s_}_nullz"] >= F[f"{s_}_nullz"].quantile(0.9)
F["consensus_call"] = np.select([F.HAS1_consensus & F.PLIN2_consensus, F.HAS1_consensus, F.PLIN2_consensus], ["ambiguous_HAS1_PLIN2", STATE["HAS1"]["call"], STATE["PLIN2"]["call"]], default="none")
F["proposed_label"] = np.where(F.consensus_call.isin([STATE["HAS1"]["call"], STATE["PLIN2"]["call"]]), F.consensus_call, F.clusterName)
cnt = []
for nm in STATE:
    for lvl, m in [("c1 subcluster enriched", F[f"{nm}_c1_subcluster_enriched"]), ("c2 score above null (q<0.05)", F[f"{nm}_c2_score_above_null"]),
                   ("c3 CellTypist label p>=0.5", F[f"{nm}_c3_transfer"]), ("scANVI label p>=0.5", F.get(f"{nm}_scanvi_agrees", pd.Series(False, index=F.index))),
                   (">= 2 of 3 lines", F[f"{nm}_n_lines"] >= 2), ("consensus (3 of 3)", F[f"{nm}_consensus"]), ("score top decile (option B)", F[f"{nm}_topdecile"])]:
        sub = F[m]; vc = sub["Subject.ID"].astype(str).value_counts()
        cnt.append(dict(state=nm, evidence=lvl, n_nuclei=int(m.sum()), pct_fibroblasts=round(100 * m.mean(), 2), n_subjects=int((vc > 0).sum()), n_subjects_ge5=int((vc >= 5).sum()),
                        top_subject_share=round(vc.iloc[0] / len(sub), 3) if len(sub) else np.nan, n_cores=sub.sampleName.nunique(),
                        n_Control=int((sub.sample_group == "Control").sum()), n_IPF=int((sub.sample_group == "IPF").sum()),
                        **{f"n_grade_{g}": int((sub.fibrosis_grade.astype(str) == g).sum()) for g in ["Control", "Mild", "Intermediate", "Advanced"]}))
CNT = pd.DataFrame(cnt); CNT.to_csv(OUT / "candidate_call_counts.csv", index=False)
print(CNT.to_string(index=False))
table_show(CNT, "consensus_counts", f"Candidate nuclei per evidence line and state ({NOTE}): nuclei, % of fibroblasts, subjects (any / >= 5 nuclei), largest single-subject share, cores, Control / IPF and per fibrosis grade.")

# %% [markdown]
# ## Validation
#
# For each candidate set (consensus if any, otherwise >= 2 of 3 lines, and the score-defined top decile): subjects and cores, scDblFinder score and decontX
# contamination vs the other fibroblasts (two-sided Wilcoxon), and a dot plot of positive and negative markers against the other fibroblasts and the mural outgroup.

# %%
val = []
groups = {}
for nm in STATE:
    for tag, m in [("consensus", F[f"{nm}_consensus"]), ("ge2lines", F[f"{nm}_n_lines"] >= 2), ("topdecile", F[f"{nm}_topdecile"])]:
        groups[f"{nm}_{tag}"] = m
        if m.sum() < 3: val.append(dict(set=f"{nm}_{tag}", n=int(m.sum()))); continue
        r_ = dict(set=f"{nm}_{tag}", n=int(m.sum()))
        for q_ in ["decontX_contamination", "scDblFinder_score", "nUMI"]:
            r_[f"median_{q_}_set"] = round(F.loc[m, q_].median(), 4); r_[f"median_{q_}_rest"] = round(F.loc[~m, q_].median(), 4)
            r_[f"p_{q_}"] = float(stats.mannwhitneyu(F.loc[m, q_], F.loc[~m, q_]).pvalue)
        r_["pct_scDblFinder_doublet_set"] = round(100 * (F.loc[m, "scDblFinder_class"].astype(str) == "doublet").mean(), 2)
        r_["pct_IPF_set"] = round(100 * (F.loc[m, "sample_group"] == "IPF").mean(), 1); r_["pct_IPF_rest"] = round(100 * (F.loc[~m, "sample_group"] == "IPF").mean(), 1)
        sub_ipf = F.groupby("Subject.ID").apply(lambda x: m[x.index].mean()); grp_s = F.drop_duplicates("Subject.ID").set_index("Subject.ID").sample_group
        a_, b_ = sub_ipf[grp_s.reindex(sub_ipf.index) == "IPF"], sub_ipf[grp_s.reindex(sub_ipf.index) == "Control"]
        r_["subject_fraction_IPF_median"] = round(a_.median(), 4); r_["subject_fraction_Control_median"] = round(b_.median(), 4); r_["p_subject_IPF_vs_Control"] = float(stats.mannwhitneyu(a_, b_).pvalue)
        r_["main_clusterName"] = F.loc[m, "clusterName"].value_counts().index[0]; r_["pct_main_clusterName"] = round(100 * F.loc[m, "clusterName"].value_counts(normalize=True).iloc[0], 1)
        val.append(r_)
VAL = pd.DataFrame(val); VAL.to_csv(OUT / "candidate_validation_qc.csv", index=False)
print(VAL.to_string(index=False))
table_show(VAL.round(4), "candidate_validation", f"Validation of the candidate sets ({NOTE}): decontX contamination, scDblFinder score and library size vs the other fibroblasts (two-sided Wilcoxon), % doublet calls, % IPF, per-subject candidate fraction IPF vs Control (Wilcoxon over subjects), and the main manuscript type.")

# %%
dot_sets = [f"HAS1_{'consensus' if F.HAS1_consensus.sum() >= 10 else 'ge2lines' if (F.HAS1_n_lines >= 2).sum() >= 10 else 'topdecile'}",
            f"PLIN2_{'consensus' if F.PLIN2_consensus.sum() >= 10 else 'ge2lines' if (F.PLIN2_n_lines >= 2).sum() >= 10 else 'topdecile'}", "HAS1_topdecile", "PLIN2_topdecile"]
dot_sets = list(dict.fromkeys(dot_sets))
dd = []
for g_ in dot_sets:
    a_ = comp[F.index[groups[g_]]]; a_.obs["dot_group"] = g_; dd.append(a_)
rest = comp[F.index[~np.any([groups[g_] for g_ in dot_sets], axis=0)]]; rest.obs["dot_group"] = "other fibroblasts"
outg = comp[~is_fib]; outg.obs["dot_group"] = "mural outgroup"
DA = ad.concat(dd + [rest, outg], merge="first"); DA.obs["dot_group"] = pd.Categorical(DA.obs.dot_group, categories=dot_sets + ["other fibroblasts", "mural outgroup"])
gs_ = set(DA.var_names)
DMK = {"HAS1 table +": [g for g in SIGY["HAS1hi_table"]["positive"] if g in gs_], "HAS1hi_sn +": SETS["HAS1hi_sn"]["positive"][:8], "HAS1hi_sn -": SETS["HAS1hi_sn"]["negative"][:6],
       "PLIN2 table +": [g for g in SIGY["PLIN2fib_table"]["positive"] if g in gs_], "PLIN2fib_sn +": SETS["PLIN2fib_sn"]["positive"][:8], "PLIN2fib_sn -": SETS["PLIN2fib_sn"]["negative"][:6],
       "neg. (table)": ["ACTA2", "TAGLN"], "mural": ["PDGFRB", "RGS5", "MYH11"]}
seen = set(); DMK2 = {}
for k_, v_ in DMK.items():
    v2 = [g for g in v_ if g not in seen]; seen |= set(v2)
    if v2: DMK2[k_] = v2
axd = sc.pl.dotplot(DA, DMK2, groupby="dot_group", use_raw=False, standard_scale="var", show=False, figsize=(26, 4.2), cmap="Blues")
fig = axd["mainplot_ax"].figure
fig_show(fig, "validation_marker_dotplot", f"Validation dot plot: positive and negative markers (user table, nucleus-aware signatures) in the candidate sets, the other fibroblasts and the mural outgroup (log1p CP10k decontX, scaled per gene; {NOTE}).")

# %%
fig, axs = plt.subplots(1, 2, figsize=(16, 5))
for i, nm in enumerate(STATE):
    t_ = pd.DataFrame({"top decile": F.groupby("Subject.ID")[f"{nm}_topdecile"].mean() * 100, ">= 2 lines": F.groupby("Subject.ID")[f"{nm}_n_lines"].apply(lambda x: (x >= 2).mean() * 100),
                       "consensus": F.groupby("Subject.ID")[f"{nm}_consensus"].mean() * 100})
    gs2 = F.drop_duplicates("Subject.ID").set_index("Subject.ID").sample_group
    t_ = t_.loc[sorted(t_.index, key=lambda s: (gs2[s], str(s)))]
    t_.plot.bar(ax=axs[i], color=["#7DD2FF", "#3264B9", "#C669FF"], width=0.8)
    axs[i].set_xticklabels([f"{s} ({gs2[s][0]})" for s in t_.index], rotation=70, ha="right", fontsize=7); axs[i].set_ylabel("% of subject's fibroblast nuclei")
    axs[i].set_title(f"{STATE[nm]['call']} candidates per subject", loc="left", fontsize=11); axs[i].legend(frameon=False, fontsize=8); axs[i].set_xlabel("")
fig.tight_layout()
fig_show(fig, "candidates_per_subject", f"Candidate nuclei per subject (C = Control, I = IPF) as % of the subject's fibroblast nuclei: score top decile (option B), >= 2 of 3 evidence lines, and consensus ({NOTE}).")

# %% [markdown]
# ## Candidate-call table (keyed by cell id)
# This table would populate the new obs column `cta_celltypes_including_HAS1_and_PLINN2_Fibs` after the analyst's decision (`proposed_label` = consensus call for
# candidate nuclei, else the manuscript `clusterName`). It is not written to the h5ad in this phase.

# %%
keep_cols = (["clusterName", "subcluster", "sampleName", "Subject.ID", "sample_group", "fibrosis_grade", "decontX_contamination", "scDblFinder_score", "scDblFinder_class"] +
             [f"{k}_{x}" for k in SETS for x in ("score", "nullz", "p", "q", "AUCell", "npos_detected")] +
             ["ct_label", "ct_prob"] + [f"ct_prob_{safe(s_)}" for s_ in REF_STATES] +
             (["scanvi_label", "scanvi_prob"] + [f"scanvi_prob_{safe(s_)}" for s_ in REF_STATES] if SCANVI_OK else []) +
             [c for nm in STATE for c in F.columns if c.startswith(f"{nm}_c") or c in (f"{nm}_n_lines", f"{nm}_consensus", f"{nm}_topdecile", f"{nm}_scanvi_agrees")] +
             ["consensus_call", "proposed_label"])
CAND = F[keep_cols].copy(); CAND.index.name = "cell_id"
CAND.to_csv(OUT / "HAS1_PLIN2_candidate_calls.csv.gz", float_format="%.5g")
SC.index.name = "cell_id"; SC.to_csv(OUT / "compartment_scores_transfer_all_nuclei.csv.gz", float_format="%.5g")
print(f"candidate-call table: {len(CAND):,} fibroblast nuclei x {CAND.shape[1]} columns; consensus calls: {CAND.consensus_call.value_counts().to_dict()}")
h = hashlib.md5()
OBJ = object_paths(design, ROOT)[1 if use_gs else 0]
with open(OBJ, "rb") as fh:
    for chunk in iter(lambda: fh.read(2**24), b""): h.update(chunk)
print(f"project object {OBJ.name} read only: unchanged = {h.hexdigest() == Path(str(OBJ) + '.md5').read_text().split()[0]}")
print(f"chapter run time {(time.time() - T0) / 60:.1f} min")
