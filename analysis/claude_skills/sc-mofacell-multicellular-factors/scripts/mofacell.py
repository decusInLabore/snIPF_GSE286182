"""mofacell.py - python half of sc-mofacell-multicellular-factors (self-contained).

  1 covariates:  cov = sample_covariates(full_obs, samples_meta, P); A = covariate_association(cov, cats, nums)
  2 model:       views, summary = select_views(adata.obs, P); markers = (R) edgeR_markers(...) -> marker table
                 mdata = build_views(adata, views, P); mask = mask_identity(mdata, markers, P); hvg = normalise_hvg(mdata, markers)
                 mdata = add_composition(mdata, adata.obs, P, cov); stab, r2 = fit_mofa(mdata, P, out_dir)
  3 interpret:   Z, L = factors_loadings(mdata); assoc = factor_covariate_tests(Z, cov, P, active); enr = ulm_enrichment(L, Z, P)
"""
import os
from pathlib import Path
import numpy as np
import pandas as pd

VIEW_SEP = ":"


def load_params(path, section):
    import yaml
    return yaml.safe_load(Path(path).read_text())[section]


def resolve_object_mode(cfg_flag=True, chapter_flag=None, env_var="SC_USE_GEOSKETCH"):
    if chapter_flag is False:
        return False
    env = os.environ.get(env_var, "")
    return env == "1" if env in ("0", "1") else bool(cfg_flag if chapter_flag is None else chapter_flag)


def effective_params(P, use_sketch):
    """apply P['geosketch_overrides'] when running on a geometric sketch (few cells per sample -> article view thresholds
    leave < 2 views); the full-data run keeps the article values. Report the override in the output."""
    return {**P, **(P.get("geosketch_overrides") or {})} if use_sketch else dict(P)


# ---------------------------------------------------------------- 1. covariates
def sample_covariates(obs, samples_meta, P):
    """one row per sample: metadata table (index = sample) + QC summaries from cell-level obs (use the FULL object)"""
    S, q = P["sample"], P["qc_columns"]; o = obs.copy(); o[S] = o[S].astype(str); g = o.groupby(S, observed=True)
    cov = samples_meta.copy(); cov.index = cov.index.astype(str)
    cov["cells_postQC"] = g.size()
    for name, col in [("median_total_counts", q.get("total_counts")), ("median_genes", q.get("n_genes")),
                      ("median_pct_mt", q.get("pct_mt")), ("median_contamination", q.get("contamination"))]:
        if col and col in o: cov[name] = g[col].median()
    return cov.reset_index(names=S)


def covariate_association(cov, cats, nums):
    """0-1 association: Cramer's V (cat-cat), correlation ratio eta (cat-num), |Spearman rho| (num-num)"""
    from scipy import stats
    def cv(a, b):
        t = pd.crosstab(a, b)
        if min(t.shape) < 2: return np.nan
        return np.sqrt(stats.chi2_contingency(t, correction=False)[0] / (t.values.sum() * (min(t.shape) - 1)))
    def eta(c, x):
        d = pd.DataFrame({"c": c, "x": x}).dropna(); m = d.x.mean(); sst = ((d.x - m) ** 2).sum()
        if d.c.nunique() < 2 or sst == 0: return np.nan
        return np.sqrt(sum(len(g) * (g.x.mean() - m) ** 2 for _, g in d.groupby("c")) / sst)
    V = [c for c in cats + nums if c in cov]; A = pd.DataFrame(np.nan, index=V, columns=V)
    for i in V:
        for j in V:
            a, b = cov[i], cov[j]; ok = a.notna() & b.notna()
            if ok.sum() < 5: continue
            if i in cats and j in cats: A.loc[i, j] = cv(a[ok].astype(str), b[ok].astype(str))
            elif i in cats: A.loc[i, j] = eta(a[ok].astype(str), b[ok].astype(float))
            elif j in cats: A.loc[i, j] = eta(b[ok].astype(str), a[ok].astype(float))
            else: A.loc[i, j] = abs(stats.spearmanr(a[ok], b[ok])[0])
    return A.astype(float)


# ---------------------------------------------------------------- 2. model
def select_views(obs, P):
    n = pd.crosstab(obs[P["sample"]].astype(str), obs[P["celltype"]].astype(str))
    frac = (n >= P["min_cells"]).mean(0).sort_values(ascending=False)
    views = frac[frac >= P["min_sample_frac"]].index.tolist()
    summ = pd.DataFrame({"cells_total": n.sum(0), "samples_with_profile": (n >= P["min_cells"]).sum(0), "fraction_samples": frac,
                         "view": [c in views for c in n.columns]}).sort_values("fraction_samples", ascending=False)
    return views, summ, n


def pseudobulk_all(adata, P, out_dir):
    """pseudobulk of ALL cell types for the edgeR marker step -> counts (genes x profiles) + meta CSVs"""
    import decoupler as dc
    a = adata.copy(); a.X = a.layers[P["counts_layer"]]
    pb = dc.pp.pseudobulk(a, sample_col=P["sample"], groups_col=P["celltype"], mode="sum")
    dc.pp.filter_samples(pb, min_cells=P["min_cells"], min_counts=P["min_counts"], inplace=True)
    X = pb.X.toarray() if hasattr(pb.X, "toarray") else pb.X
    c = pd.DataFrame(X, index=pb.obs_names, columns=pb.var_names); c = c.loc[:, c.sum(0) > 0]
    out = Path(out_dir); c.T.to_csv(out / "pseudobulk_all_counts.csv.gz")
    pb.obs[[P["sample"], P["celltype"]]].set_axis(["sampleName", "clusterName"], axis=1).to_csv(out / "pseudobulk_all_meta.csv")
    return str(out / "pseudobulk_all_counts.csv.gz"), str(out / "pseudobulk_all_meta.csv")


def build_views(adata, views, P):
    import liana as li
    a = adata[adata.obs[P["celltype"]].astype(str).isin(views)].copy(); a.X = a.layers[P["counts_layer"]]
    a.obs[P["sample"]] = a.obs[P["sample"]].astype(str); a.obs[P["celltype"]] = a.obs[P["celltype"]].astype(str)
    assert np.allclose(a.X[:5000].data, np.round(a.X[:5000].data)), "counts_layer must hold integer counts"
    f = P["filter_by_expr"]
    return li.multi.adata_to_views(a, groupby=P["celltype"], sample_key=P["sample"], obs_keys=None, view_sep=VIEW_SEP, keep_stats=True,
                                   verbose=False, psbulk_kwargs=dict(mode="sum"),
                                   filter_samples_kwargs=dict(min_cells=P["min_cells"], min_counts=P["min_counts"]),
                                   filter_by_expr_kwargs=dict(min_count=f["min_count"], min_total_count=f["min_total_count"],
                                                              large_n=f["large_n"], min_prop=f["min_prop"]))


def mask_identity(mdata, markers_table, P):
    """identity score = mean log2CPM of the top markers of the view's own cell type; mask robust z < identity_z"""
    rows = []
    for v in list(mdata.mod.keys()):
        a = mdata.mod[v]; X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
        lc = np.log2(X / X.sum(1, keepdims=True) * 1e6 + 1)
        top = markers_table[(markers_table.clusterName == v) & markers_table.marker].sort_values("logFC", ascending=False).gene
        feats = [f"{v}{VIEW_SEP}{g}" for g in top if f"{v}{VIEW_SEP}{g}" in a.var_names][:P["identity_top"]]
        if not feats: continue
        s = lc[:, a.var_names.get_indexer(feats)].mean(1); med = np.median(s); mad = 1.4826 * np.median(np.abs(s - med)) or 1.0
        z = (s - med) / mad
        rows += [dict(view=v, sample=o, identity_score=x, robust_z=y, masked=y < P["identity_z"]) for o, x, y in zip(a.obs_names, s, z)]
        if (z < P["identity_z"]).any(): mdata.mod[v] = a[z >= P["identity_z"]].copy()
    mdata.update(); return pd.DataFrame(rows)


def tmm_factors(counts, logratio_trim=0.3, sum_trim=0.05, a_cutoff=-1e10):
    """edgeR calcNormFactors(method = 'TMM') re-implemented; counts = samples x genes; geometric mean 1"""
    X = np.asarray(counts, dtype=float).T; lib = X.sum(0)
    f75 = np.array([np.quantile(X[:, j] / lib[j], 0.75) for j in range(X.shape[1])]); ref = int(np.argmin(np.abs(f75 - f75.mean())))
    def one(o, r, nO, nR):
        with np.errstate(divide="ignore", invalid="ignore"):
            lR = np.log2((o / nO) / (r / nR)); aE = (np.log2(o / nO) + np.log2(r / nR)) / 2; v = (nO - o) / nO / o + (nR - r) / nR / r
        k = np.isfinite(lR) & np.isfinite(aE) & (aE > a_cutoff); lR, aE, v = lR[k], aE[k], v[k]
        if len(lR) == 0 or np.max(np.abs(lR)) < 1e-6: return 1.0
        n = len(lR); loL, hiL = np.floor(n * logratio_trim) + 1, n + 1 - (np.floor(n * logratio_trim) + 1)
        loS, hiS = np.floor(n * sum_trim) + 1, n + 1 - (np.floor(n * sum_trim) + 1)
        rl, ra = pd.Series(lR).rank().values, pd.Series(aE).rank().values; m = (rl >= loL) & (rl <= hiL) & (ra >= loS) & (ra <= hiS)
        return 2 ** (np.nansum(lR[m] / v[m]) / np.nansum(1 / v[m]))
    nf = np.array([one(X[:, j], X[:, ref], lib[j], lib[ref]) for j in range(X.shape[1])]); return nf / np.exp(np.mean(np.log(nf)))


def normalise_hvg(mdata, markers):
    """TMM + log2(CPM+1) per view; HVG = variance above a lowess mean-variance trend; remove other cell types' markers"""
    import liana as li
    from statsmodels.nonparametric.smoothers_lowess import lowess
    rows = []
    for view, a in mdata.mod.items():
        X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X); a.layers["counts"] = X.copy()
        nf = tmm_factors(X); a.obs["tmm_norm_factor"] = nf; a.X = np.log2(X / (X.sum(1) * nf)[:, None] * 1e6 + 1)
        m, v = a.X.mean(0), a.X.var(0, ddof=1); trend = lowess(v, m, frac=0.3, return_sorted=False)
        a.var["mean"], a.var["total"], a.var["bio"] = m, v, v - trend; a.var["highly_variable"] = a.var["bio"] > 0
        a.var["gene"] = a.var_names.str.split(VIEW_SEP, n=1).str[1]; rows.append(dict(view=view, samples=a.n_obs, genes=a.n_vars, hvg=int(a.var.highly_variable.sum())))
    mdata.update()
    li.multi.filter_view_markers(mdata, markers, view_sep=VIEW_SEP, var_column="highly_variable", inplace=True)
    t = pd.DataFrame(rows).set_index("view"); t["hvg_after_background_filter"] = pd.Series({k: int(v.var.highly_variable.sum()) for k, v in mdata.mod.items()})
    return t


def add_composition(mdata, ncell, cov=None):
    """CLR of all cell-type proportions per sample (pseudocount 0.5) as extra view; join sample covariates"""
    import anndata as ad, mudata as md
    p = (ncell + 0.5).div((ncell + 0.5).sum(1), axis=0); clr = np.log(p).sub(np.log(p).mean(1), axis=0)
    comp = ad.AnnData(clr.values.astype(float), obs=pd.DataFrame(index=clr.index), var=pd.DataFrame(index=["composition" + VIEW_SEP + c for c in clr.columns]))
    comp.var["highly_variable"] = True; comp.var["gene"] = clr.columns.values
    views = {k: mdata.mod[k] for k in mdata.mod}; views["composition"] = comp; m = md.MuData(views)
    if cov is not None: m.obs = m.obs.join(cov, how="left")
    return m


def fit_mofa(mdata, P, out_dir):
    """MOFA (union of samples, Gaussian, no feature sparsity, ARD) + seed stability + R2 table (percent)"""
    import muon as mu, h5py
    out = Path(out_dir); (out / "seed_runs").mkdir(parents=True, exist_ok=True)
    kw = dict(use_obs="union", use_var="highly_variable", likelihoods="gaussian", n_factors=P["n_factors"], spikeslab_weights=False,
              ard_weights=True, ard_factors=True, scale_views=False, convergence_mode="slow", n_iterations=P.get("n_iterations", 5000),
              verbose=False, quiet=True)
    h5 = out / f"mofacell_model_K{P['n_factors']}.hdf5"; mu.tl.mofa(mdata, seed=P["seed"], outfile=str(h5), save_data=True, **kw)
    Z0 = pd.DataFrame(mdata.obsm["X_mofa"], index=mdata.obs_names, columns=[f"Factor{i + 1}" for i in range(mdata.obsm["X_mofa"].shape[1])])
    stab = {}
    for k in range(1, P["n_seeds"] + 1):
        m2 = mdata.copy(); mu.tl.mofa(m2, seed=P["seed"] + k, outfile=str(out / "seed_runs" / f"seed{P['seed'] + k}.hdf5"), **kw)
        Zk = pd.DataFrame(m2.obsm["X_mofa"], index=m2.obs_names).loc[Z0.index]
        stab[f"seed{P['seed'] + k}"] = np.abs(np.corrcoef(Z0.T.values, Zk.T.values)[:Z0.shape[1], Z0.shape[1]:]).max(1)
    stab = pd.DataFrame(stab, index=Z0.columns); stab["min_abs_r"] = stab.min(1)
    with h5py.File(h5, "r") as f:
        vn = [x.decode() if isinstance(x, bytes) else x for x in f["views/views"][()]]; g = list(f["variance_explained/r2_per_factor"].keys())[0]
        r2 = pd.DataFrame(f[f"variance_explained/r2_per_factor/{g}"][()], index=vn)
    if r2.values.max() <= 1: r2 = r2 * 100
    r2.columns = Z0.columns; return stab, r2


# ---------------------------------------------------------------- 3. interpretation
def factors_loadings(mdata):
    Z = pd.DataFrame(mdata.obsm["X_mofa"], index=mdata.obs_names); Z.columns = [f"Factor{i + 1}" for i in range(Z.shape[1])]
    L = pd.DataFrame(mdata.varm["LFs"], index=mdata.var_names, columns=Z.columns).dropna(how="all")
    L["view"] = L.index.str.split(VIEW_SEP, n=1).str[0]; L["gene"] = L.index.str.split(VIEW_SEP, n=1).str[1]
    return Z, L


def factor_covariate_tests(Z, cov, P, active=()):
    """Kruskal-Wallis (categorical) / Spearman (numeric), BH over all tests; untestable pairs skipped"""
    from scipy import stats
    from statsmodels.stats.multitest import multipletests
    S = Z.join(cov); rows = []
    for f in Z.columns:
        for c in P["categorical_covariates"] + P["numeric_covariates"]:
            if c not in S: continue
            d = S[[f, c]].replace("nan", np.nan).dropna()
            if c in P["categorical_covariates"]:
                grp = [g[f].values for _, g in d.groupby(c) if len(g) >= 2]
                if len(grp) < 2: continue
                try: st, p = stats.kruskal(*grp)
                except ValueError: continue          # all values identical
                test = "Kruskal-Wallis"
            else:
                if d[c].astype(float).nunique() < 3: continue
                st, p = stats.spearmanr(d[f], d[c].astype(float)); test = "Spearman"
                if not np.isfinite(p): continue
            rows.append(dict(factor=f, covariate=c, test=test, statistic=st, p=p, n=len(d), active=f in active))
    t = pd.DataFrame(rows); t["padj"] = multipletests(t.p, method="fdr_bh")[1]; return t.sort_values("p")


def ulm_enrichment(L, Z, P):
    """decoupler ulm of loadings (views x genes) per factor with PROGENy / CollecTRI / Hallmark; BH per resource x factor x view"""
    import decoupler as dc
    from statsmodels.stats.multitest import multipletests
    nets = {"PROGENy": dc.op.progeny(organism="human", top=P["progeny_top"]), "CollecTRI": dc.op.collectri(organism="human"),
            "Hallmark": dc.op.hallmark(organism="human")}
    for n in nets.values():
        if "weight" not in n: n["weight"] = 1.0
    out = []
    for f in Z.columns:
        mat = L[L.view != "composition"].pivot_table(index="view", columns="gene", values=f, aggfunc="first").fillna(0)
        for k, n in nets.items():
            try: es, pv = dc.mt.ulm(data=mat, net=n, tmin=5)
            except AssertionError: continue          # no source with >= tmin targets
            e = es.stack().rename("score").to_frame().join(pv.stack().rename("p")); e.index.names = ["view", "source"]
            out.append(e.reset_index().assign(factor=f, resource=k))
    e = pd.concat(out) if out else pd.DataFrame(columns=["view", "source", "score", "p", "factor", "resource"]); e["padj"] = e.groupby(["resource", "factor", "view"]).p.transform(lambda p: multipletests(p, method="fdr_bh")[1])
    return e
