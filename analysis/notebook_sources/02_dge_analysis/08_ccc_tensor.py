# title: Cell-cell communication: Tensor-cell2cell across samples
# %% [markdown]
# # Cell-cell communication: Tensor-cell2cell across samples
#
# LIANA consensus scores are computed **per sample** (`rank_aggregate.by_sample`). They are stacked into a
# 4-dimensional tensor (samples x LR pairs x sender x receiver) and decomposed with Tensor-cell2cell (non-negative
# CP decomposition). Each factor is a communication programme: a set of LR pairs used by particular senders and
# receivers, with a loading per sample. Sample loadings are compared between IPF and Control with a Mann-Whitney test.
# They are also tested in a linear model `loading ~ diagnosis + dataset`, so that dataset effects are not read as disease
# effects. P values are BH-adjusted across factors.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Use across-sample decomposition to find coordinated communication programmes without fixing contrasts in advance, and test factor loadings against sample metadata.
# - Choose the rank in a data-driven way (elbow of reconstruction error), and check that factors are not driven by batch or dataset.
# - Small per-sample cell numbers make the per-sample scores noisy; check these results on the full data.
#
# Further reading: [Cell-cell communication (sc-best-practices)](https://www.sc-best-practices.org/mechanisms/cell_cell_communication.html){target="_blank"} · [LIANA+ with Tensor-cell2cell](https://liana-py.readthedocs.io/en/latest/notebooks/liana_c2c.html){target="_blank"}
# :::

# %%
USE_GEOSKETCH = None    # central switch: design objects.use_geosketch / env SNIPF632_USE_GEOSKETCH
design, samples = setup_chapter("08_ccc_tensor.ipynb")
import matplotlib.pyplot as plt, seaborn as sns, liana as li, cell2cell as c2c
from importlib.metadata import version
from scipy.stats import mannwhitneyu
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
CCC_DIR = V2WORK / "ccc" / ("geosketch" if use_gs else "full"); CCC_DIR.mkdir(parents=True, exist_ok=True)
P = design["ccc"]                      # parameters: SNIPF632.design.yaml, section ccc
CT, DX, SK, DS = P["groupby"], P["condition"], P["sample_key"], P["tensor_covariates"][0]
EXPR_PROP, MIN_CELLS, LAYER, RES = P["expr_prop"], P["min_cells"], P["layer"], P["resource"]
UPPER_RANK = 6 if DEV else P["tensor_upper_rank"]
RUNS = 1 if DEV else P.get("tensor_runs", 3)
T_FRAC = P.get("tensor_min_sample_frac", 0.5)   # tensor cell types: >= MIN_CELLS cells in >= T_FRAC of the samples
print("liana", version("liana"), "| cell2cell", version("cell2cell"), "| tensorly", version("tensorly"))

# %%
adata.obs[CT] = adata.obs[CT].astype(str).astype("category"); adata.obs[SK] = adata.obs[SK].astype(str).astype("category")
BS = CCC_DIR / "liana_by_sample.csv.gz"; OBJ = object_paths(design, ROOT)[1 if use_gs else 0]
if P.get("tensor_reuse_by_sample") and not DEV and BS.exists() and BS.stat().st_mtime > OBJ.stat().st_mtime:
    bs = pd.read_csv(BS); print("per-sample LIANA scores reused from", BS.name, "(newer than the input object)")
else:
    li.mt.rank_aggregate.by_sample(adata, groupby=CT, sample_key=SK, resource_name=RES, expr_prop=EXPR_PROP, min_cells=MIN_CELLS,
                                   use_raw=False, layer=LAYER, n_perms=None, return_all_lrs=True, verbose=False)
    bs = adata.uns["liana_res"]; bs.to_csv(BS, index=False)
print(bs[SK].nunique(), "samples with LIANA results,", len(bs), "rows")
# Cell types for the tensor: present (>= MIN_CELLS cells) in >= T_FRAC of the samples. Rare cell types would add mostly
# missing slices (masked decomposition, very slow) and carry little information (same principle as the MOFA views).
ncell = pd.crosstab(adata.obs[SK], adata.obs[CT])
frac = (ncell >= MIN_CELLS).mean(0).sort_values(ascending=False)
TCT = frac[frac >= T_FRAC].index.tolist()
show(f"**Tensor cell types:** {len(TCT)} of {len(frac)} cell types have >= {MIN_CELLS} cells in >= {T_FRAC:.0%} of the samples: "
     + ", ".join(TCT) + ". Excluded: " + (", ".join(frac.index[frac < T_FRAC]) or "none") + ".")
bs = bs[bs.source.isin(TCT) & bs.target.isin(TCT)].copy()

# %%
tensor = li.multi.to_tensor_c2c(liana_res=bs, sample_key=SK, score_key=P["tensor_score"], how=P["tensor_how"])
meta = adata.obs[[SK, DX, DS]].drop_duplicates().astype(str).set_index(SK)
ctx = meta.loc[tensor.order_names[0]]
print("tensor shape (samples, LR pairs, senders, receivers):", tensor.tensor.shape)
# rank: elbow of the reconstruction error (ranks 1..UPPER_RANK). cell2cell's automatic elbow returns None when the curve
# has no knee (seen in testing), so the knee is located here: kneed, fallback = maximum curvature (2nd difference).
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()):   # cell2cell prints the placeholder manual_elbow as 'rank at the elbow'
    fig_e, loss = tensor.elbow_rank_selection(upper_rank=UPPER_RANK, runs=1, init="random", automatic_elbow=False, manual_elbow=1,
                                              random_state=0, output_fig=True, verbose=False)
plt.close("all")
loss = np.asarray(loss, dtype=float); err = loss[:, 1] if loss.ndim == 2 else loss; ranks = np.arange(1, len(err) + 1)
try:
    from kneed import KneeLocator
    RANK = KneeLocator(ranks, err, curve="convex", direction="decreasing").knee
except Exception:
    RANK = None
RULE = "kneed knee of the error curve"
if RANK is None:
    RANK = int(ranks[1:-1][np.argmax(np.diff(err, 2))]) if len(err) > 2 else int(ranks[-1]); RULE = "maximum curvature (no knee found)"
RANK = int(RANK)
fig, ax = plt.subplots(figsize=(6, 4)); ax.plot(ranks, err, "o-", color="#003688"); ax.axvline(RANK, color="#E3001A", ls="--")
ax.set_xlabel("rank"); ax.set_ylabel("normalised reconstruction error"); ax.set_title(f"Elbow analysis: rank {RANK} ({RULE})", loc="left")
fig_show(fig, "ccc_tensor_elbow", f"Reconstruction error of the non-negative CP decomposition for ranks 1-{UPPER_RANK}; dashed: selected rank {RANK} ({RULE}) ({NOTE}).")
tensor.compute_tensor_factorization(rank=RANK, tf_type="non_negative_cp", init="random", random_state=0, runs=RUNS,
                                    normalize_loadings=True, var_ordered_factors=True, verbose=False)
plt.close("all")
F = dict(zip(["samples", "lr", "sender", "receiver"], tensor.factors.values()))
print("selected rank:", RANK, "|", RULE)
for k, v in F.items(): v.to_csv(CCC_DIR / f"tensor_factors_{k}.csv")

# %%
L = F["samples"].join(meta); rows = []
for f in F["samples"].columns:
    a, b = L.loc[L[DX] == "IPF", f], L.loc[L[DX] == "Control", f]
    fit = smf.ols(f"Q('{f}') ~ C({DX}, Treatment('Control')) + C({DS})", data=L).fit()
    term = [t for t in fit.params.index if t.startswith(f"C({DX}")][0]
    rows.append(dict(factor=f, median_IPF=a.median(), median_Control=b.median(), mw_p=mannwhitneyu(a, b).pvalue,
                     lm_coef_IPF=fit.params[term], lm_p=fit.pvalues[term]))
ft = pd.DataFrame(rows); ft["mw_padj"] = multipletests(ft.mw_p, method="fdr_bh")[1]; ft["lm_padj"] = multipletests(ft.lm_p, method="fdr_bh")[1]
ft = ft[["factor", "median_IPF", "median_Control", "mw_p", "mw_padj", "lm_coef_IPF", "lm_p", "lm_padj"]]
ft.to_csv(CCC_DIR / "tensor_factor_tests.csv", index=False)
show(rn_tables_init()); show(ft.round(4).to_markdown(index=False))
table_show(ft, "ccc_tensor_factor_tests", f"IPF vs Control tests of Tensor-cell2cell sample loadings (rank {RANK}; {NOTE}).")

# %%
pal = {"Control": "#3264B9", "IPF": "#C669FF"}
ld = L.reset_index(names=SK).melt(id_vars=[SK, DX, DS], value_vars=list(F["samples"].columns), var_name="factor", value_name="loading")
fig, ax = plt.subplots(figsize=(max(8, 1.0 * RANK), 4.5))
sns.boxplot(data=ld, x="factor", y="loading", hue=DX, palette=pal, fliersize=0, linewidth=0.6, ax=ax)
sns.stripplot(data=ld, x="factor", y="loading", hue=DX, palette=pal, dodge=True, size=2.5, edgecolor="black", linewidth=0.2, ax=ax, legend=False)
lab = dict(zip(ft.factor, ft.lm_padj)); ax.set_xticks(range(RANK)); ax.set_xticklabels([f"{f}\nlm padj {lab[f]:.2g}" for f in F["samples"].columns], fontsize=7, rotation=0)
ax.set_xlabel(""); ax.set_ylabel("sample loading"); ax.legend(frameon=False, title=None); ax.set_title("Communication programme activity per sample", loc="left")
fig_show(fig, "ccc_tensor_sample_loadings", f"Sample loadings of each Tensor-cell2cell factor by diagnosis; label: BH-adjusted p value of the diagnosis term in loading ~ diagnosis + dataset ({NOTE}).")

# %%
o = L.sort_values([DX, DS]).index
fig, ax = plt.subplots(figsize=(max(8, 0.6 * RANK), 10))
sns.heatmap(F["samples"].loc[o], cmap="viridis", yticklabels=True, cbar_kws=dict(label="loading", shrink=0.5), ax=ax)
ax.set_yticklabels([f"{s} ({L.loc[s, DX]}, {L.loc[s, DS]})" for s in o], fontsize=5); ax.set_ylabel("")
fig_show(fig, "ccc_tensor_sample_heatmap", f"Sample loadings per factor; samples ordered by diagnosis and dataset ({NOTE}).", dpi=110)

# %%
items = []
for f in ft.sort_values("lm_p").factor:
    fig, axs = plt.subplots(1, 3, figsize=(16, 6), gridspec_kw=dict(width_ratios=[1.3, 1, 1]))
    F["lr"][f].sort_values(ascending=False).head(20)[::-1].plot.barh(ax=axs[0], color="#003688"); axs[0].set_title("top LR pairs", loc="left")
    for ax, k in zip(axs[1:], ["sender", "receiver"]):
        F[k][f].sort_values(ascending=False).head(15)[::-1].plot.barh(ax=ax, color="#7F7F7F"); ax.set_title(f"{k} cell types", loc="left")
    for ax in axs: ax.set_xlabel("loading"); ax.tick_params(axis="y", labelsize=7)
    r = ft.set_index("factor").loc[f]
    fig.suptitle(f"{f}: median loading IPF {r.median_IPF:.3f} vs Control {r.median_Control:.3f}; lm padj {r.lm_padj:.2g}", x=0.01, ha="left", fontsize=10)
    base = f"ccc_tensor_{safe(f)}"; rn_save_fig(fig, base, dpi=110); plt.close(fig)
    items.append(dict(label=f, base=base, text=f"{f}: top LR pairs, senders and receivers by loading ({NOTE})."))
show("### Factor composition (ordered by IPF-vs-Control p value)"); show(rn_dropdown_figures("ccc_tensor_factors", items, prompt="Factor:"))
table_show(F["lr"].reset_index(names="lr_pair"), "ccc_tensor_lr_loadings", f"LR-pair loadings of all Tensor-cell2cell factors ({NOTE}).")
