"""ccc_liana.py - sc-cell-cell-communication-liana module (self-contained).

    import ccc_liana as cc
    P = cc.load_params("design.yaml", "ccc")
    lr = cc.consensus_by_condition(adata, P)                 # 1. descriptive consensus per condition
    cnt = cc.count_matrices(lr, P); comp = cc.condition_comparison(lr, P)
    dea = cc.dea_from_de_table(P["de_table"], adata, P)       # 2. DE-based differential CCC
    de_lr = cc.de_based_ccc(adata, dea, P)
    tensor, ctx, tct = cc.tensor_by_sample(adata, P, h5ad)     # 3. Tensor-cell2cell
    rank, err, rule = cc.select_rank(tensor, P["tensor_upper_rank"]); F = cc.factorise(tensor, rank, P["tensor_runs"])
    tests = cc.test_factors(F["samples"], ctx, P)
"""
import os, io, contextlib
from pathlib import Path
import numpy as np
import pandas as pd


def load_params(path, section):
    import yaml
    return yaml.safe_load(Path(path).read_text())[section]


def resolve_object_mode(cfg_flag=True, chapter_flag=None, env_var="SC_USE_GEOSKETCH"):
    """central geosketch / full switch: chapter False wins; else env var (0/1) > config flag"""
    if chapter_flag is False:
        return False
    env = os.environ.get(env_var, "")
    return env == "1" if env in ("0", "1") else bool(cfg_flag if chapter_flag is None else chapter_flag)


def _cat(a, col):
    a.obs[col] = a.obs[col].astype(str).astype("category")      # drop unused levels (liana counts all categories)


def consensus_by_condition(adata, P, seed=1337):
    """li.mt.rank_aggregate per condition; returns long table with column 'condition'"""
    import liana as li
    out = []
    for dx in P["conditions"]:
        sub = adata[adata.obs[P["condition"]].astype(str) == dx].copy(); _cat(sub, P["groupby"])
        li.mt.rank_aggregate(sub, groupby=P["groupby"], resource_name=P["resource"], expr_prop=P["expr_prop"], min_cells=P["min_cells"],
                             use_raw=False, layer=P.get("layer"), n_perms=P["n_perms"], seed=seed, n_jobs=P.get("n_jobs", 1), verbose=False)
        out.append(sub.uns["liana_res"].assign(condition=dx))
    return pd.concat(out, ignore_index=True)


def count_matrices(lr, P):
    """sender x receiver counts of interactions with magnitude_rank <= cutoff per condition + difference (test - reference)"""
    sig = lr[lr.magnitude_rank <= P["magnitude_rank_cutoff"]]; cts = sorted(set(lr.source) | set(lr.target))
    m = {dx: sig[sig.condition == dx].groupby(["source", "target"]).size().unstack(fill_value=0).reindex(index=cts, columns=cts, fill_value=0)
         for dx in P["conditions"]}
    ref, test = P["conditions"]; m[f"{test} minus {ref}"] = m[test] - m[ref]; return m


def condition_comparison(lr, P):
    """descriptive: interactions present (magnitude_rank <= cutoff) in test only / reference only / both"""
    ref, test = P["conditions"]; c = P["magnitude_rank_cutoff"]
    w = lr.pivot_table(index=["source", "target", "ligand_complex", "receptor_complex"], columns="condition", values="magnitude_rank", aggfunc="first").reset_index()
    w.columns.name = None
    w["class"] = np.select([(w[test] <= c) & ~(w[ref] <= c), (w[ref] <= c) & ~(w[test] <= c), (w[test] <= c) & (w[ref] <= c)],
                           [f"{test} only", f"{ref} only", "both"], "neither")
    return w[w["class"] != "neither"].sort_values(["class", test])


def focus_labels(d, focus):
    """li.pl.dotplot raises if a requested label is absent - keep only labels present in this result"""
    focus = focus or sorted(set(d.source) | set(d.target))
    return [c for c in focus if c in set(d.source)], [c for c in focus if c in set(d.target)]


def dea_from_de_table(de_table, adata, P, gene_col="gene", ct_col=None):
    """per-cell-type DE table -> liana dea_df (index gene; stat = sign(logFC) * sqrt(F)); ct_col defaults to P['groupby']"""
    ct_col = ct_col or P["groupby"]
    d = pd.read_csv(de_table) if isinstance(de_table, (str, Path)) else de_table.copy()
    d = d.dropna(subset=["f_statistic"]).copy()
    d["stat"] = np.sign(d.logFC) * np.sqrt(d.f_statistic.clip(lower=0)); d["padj"] = d.padj.fillna(1)
    d = d.rename(columns={ct_col: P["groupby"]}).set_index(gene_col)
    return d[d.index.isin(adata.var_names)][["stat", "logFC", "padj", P["groupby"]]]


def de_based_ccc(adata, dea, P):
    """li.multi.df_to_lr on the cell types with DE results; classes Up / Down in test condition"""
    import liana as li
    sub = adata[adata.obs[P["groupby"]].astype(str).isin(dea[P["groupby"]].unique())].copy(); _cat(sub, P["groupby"])
    lr = li.multi.df_to_lr(sub, dea_df=dea, groupby=P["groupby"], stat_keys=["stat", "logFC", "padj"], use_raw=False, layer=P.get("layer"),
                           expr_prop=P["expr_prop"], min_cells=P["min_cells"], resource_name=P["resource"], complex_col="stat", verbose=False)
    if "interaction_stat" not in lr: lr["interaction_stat"] = (lr.ligand_stat + lr.receptor_stat) / 2
    test = P["conditions"][1]; anysig = np.minimum(lr.ligand_padj, lr.receptor_padj) < P["de_padj"]
    up = (lr.ligand_stat > 0) & (lr.receptor_stat > 0); dn = (lr.ligand_stat < 0) & (lr.receptor_stat < 0)
    lr["class"] = np.select([up & anysig, dn & anysig], [f"Up in {test}", f"Down in {test}"], "n.s.")
    return lr.sort_values("interaction_stat", ascending=False)


def tensor_celltypes(obs, P):
    """cell types kept in the tensor: >= min_cells cells in >= tensor_min_sample_frac of the samples. Rare cell types add
    mostly missing slices -> masked decomposition becomes very slow (79 samples x 38 cell types: > 4 h for ranks 1-15)"""
    n = pd.crosstab(obs[P["sample_key"]].astype(str), obs[P["groupby"]].astype(str))
    frac = (n >= P["min_cells"]).mean(0).sort_values(ascending=False)
    return frac[frac >= P.get("tensor_min_sample_frac", 0.5)].index.tolist(), frac


def tensor_by_sample(adata, P, input_path=None):
    """per-sample consensus scores -> 4D tensor (samples x LR x sender x receiver); returns (tensor, context table, cell types).
    Per-sample scores are cached in P['tensor_by_sample_cache'] and reused when newer than input_path."""
    import liana as li
    _cat(adata, P["groupby"]); _cat(adata, P["sample_key"]); cache = P.get("tensor_by_sample_cache")
    if cache and Path(cache).exists() and input_path and Path(cache).stat().st_mtime > Path(input_path).stat().st_mtime:
        bs = pd.read_csv(cache)
    else:
        li.mt.rank_aggregate.by_sample(adata, groupby=P["groupby"], sample_key=P["sample_key"], resource_name=P["resource"],
                                       expr_prop=P["expr_prop"], min_cells=P["min_cells"], use_raw=False, layer=P.get("layer"),
                                       n_perms=None, return_all_lrs=True, verbose=False)
        bs = adata.uns["liana_res"]
        if cache: bs.to_csv(cache, index=False)
    tct, _ = tensor_celltypes(adata.obs, P)
    bs = bs[bs.source.isin(tct) & bs.target.isin(tct)].copy()
    tensor = li.multi.to_tensor_c2c(liana_res=bs, sample_key=P["sample_key"], score_key=P["tensor_score"], how=P["tensor_how"])
    cols = [P["sample_key"], P["condition"]] + ([P["tensor_covariate"]] if P.get("tensor_covariate") else [])
    ctx = adata.obs[cols].drop_duplicates().astype(str).set_index(P["sample_key"]).loc[tensor.order_names[0]]
    return tensor, ctx, tct


def select_rank(tensor, upper_rank=15, seed=0):
    """elbow of the NCP reconstruction error. cell2cell's automatic elbow returns None without a knee (-> int(None) error),
    so the knee is found here: kneed (convex, decreasing), fallback = maximum 2nd difference. Returns (rank, errors, rule)."""
    with contextlib.redirect_stdout(io.StringIO()):
        _, loss = tensor.elbow_rank_selection(upper_rank=upper_rank, runs=1, init="random", automatic_elbow=False, manual_elbow=1,
                                              random_state=seed, output_fig=True, verbose=False)
    import matplotlib.pyplot as plt; plt.close("all")
    loss = np.asarray(loss, dtype=float); err = loss[:, 1] if loss.ndim == 2 else loss; ranks = np.arange(1, len(err) + 1)
    try:
        from kneed import KneeLocator
        r = KneeLocator(ranks, err, curve="convex", direction="decreasing").knee; rule = "kneed knee"
    except Exception:
        r = None
    if r is None:
        r = int(ranks[1:-1][np.argmax(np.diff(err, 2))]) if len(err) > 2 else int(ranks[-1]); rule = "maximum curvature (no knee)"
    return int(r), err, rule


def factorise(tensor, rank, runs=3, seed=0):
    """non-negative CP at the chosen rank; returns dict samples / lr / sender / receiver (DataFrames)"""
    tensor.compute_tensor_factorization(rank=rank, tf_type="non_negative_cp", init="random", random_state=seed, runs=runs,
                                        normalize_loadings=True, var_ordered_factors=True, verbose=False)
    return dict(zip(["samples", "lr", "sender", "receiver"], tensor.factors.values()))


def test_factors(Fs, ctx, P):
    """sample loadings: Mann-Whitney test vs reference and OLS loading ~ condition (+ covariate); BH over factors"""
    from scipy.stats import mannwhitneyu
    import statsmodels.formula.api as smf
    from statsmodels.stats.multitest import multipletests
    ref, test = P["conditions"]; cond, cov = P["condition"], P.get("tensor_covariate")
    L = Fs.join(ctx); rows = []
    for f in Fs.columns:
        a, b = L.loc[L[cond] == test, f], L.loc[L[cond] == ref, f]
        form = f"Q('{f}') ~ C({cond}, Treatment('{ref}'))" + (f" + C({cov})" if cov and L[cov].nunique() > 1 else "")
        fit = smf.ols(form, data=L).fit(); term = [t for t in fit.params.index if t.startswith(f"C({cond}")][0]
        rows.append(dict(factor=f, median_test=a.median(), median_ref=b.median(), mw_p=mannwhitneyu(a, b).pvalue,
                         lm_coef_test=fit.params[term], lm_p=fit.pvalues[term]))
    t = pd.DataFrame(rows); t["mw_padj"] = multipletests(t.mw_p, method="fdr_bh")[1]; t["lm_padj"] = multipletests(t.lm_p, method="fdr_bh")[1]
    return t
