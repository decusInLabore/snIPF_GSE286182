"""orphan_scan.py - statistics library of the skill module sc-unknown-bahler-lab-gene-scan.

Scan a list of under-studied ("orphan", "priority unstudied") genes against an annotated single-cell / single-nucleus
AnnData object: gene mapping, detection audit, expression-matched control genes, cell-type and cell-state
over-representation, condition effects and a gated sex comparison. Every test uses the DONOR (subject) as the unit
of replication (pseudobulk; within-donor paired contrasts) and calibrates each gene against expression-matched
control genes (empirical p value), following the methods survey in references/methods_survey.md.

Dependencies: numpy, pandas, scipy (>= 1.11), anndata. No project-specific paths.

Main functions
    load_gene_list(tsv)                         -> yeast/ortholog table (one row per yeast gene)
    explode_orthologs(gl)                       -> one row per yeast gene x human ortholog
    map_to_dataset(rows, var_names, hgnc_tsv)   -> gene map (exact / previous / alias / unresolved)
    detection_audit(adata, genes, celltype_col) -> overall + per-cell-type detection, tiers
    matched_controls(adata, orphans, ...)       -> expression x detection matched control genes
    PB(adata, genes)                            -> pseudobulk engine (counts summed per key, log2 CPM)
    paired_contrast(A, B, ...)                  -> within-donor A vs B test with matched-control calibration
    celltype_one_vs_rest(...)                   -> cell-type over-representation (paired one-vs-rest)
    tau_spm(...)                                -> tau specificity index on donor-averaged CPM
    tertile_contrast(...)                       -> high vs low tertile of a continuous per-nucleus covariate
    subset_contrast(...)                        -> state A vs reference state B
    geneset_score(...)                          -> scDRS-style per-nucleus set score against matched control sets
    sex_gate(...)                               -> decides whether a sex test is possible
    rank_genes(...)                             -> evidence matrix and ranking
"""
from __future__ import annotations
import re
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

# --------------------------------------------------------------------------------------------------- gene list
def load_gene_list(tsv):
    """Bähler-lab style gene list: Systematic ID, Gene name, Product description, UniProt ID, Human orthologs."""
    gl = pd.read_csv(tsv, sep="\t", dtype=str, keep_default_na=False)
    need = {"Systematic ID", "Human orthologs"}
    assert need <= set(gl.columns), f"gene list needs columns {need}"
    return gl

def explode_orthologs(gl, col="Human orthologs"):
    """one row per yeast gene x human ortholog; paralog family = the original comma-separated string."""
    rows = []
    for _, r in gl.iterrows():
        fam = r[col].strip()
        syms = [s.strip() for s in re.split(r"[,;/|]", fam) if s.strip()]
        base = dict(yeast_systematic_id=r["Systematic ID"], yeast_name=r.get("Gene name", ""), uniprot=r.get("UniProt ID", ""),
                    description=r.get("Product description", ""))
        if not syms:
            rows.append(dict(base, human_symbol="", paralog_family="", n_paralogs=0))
        for s in syms:
            rows.append(dict(base, human_symbol=s, paralog_family=fam, n_paralogs=len(syms)))
    return pd.DataFrame(rows)

def map_to_dataset(rows, var_names, hgnc_tsv=None):
    """map human symbols to dataset feature names: exact, else HGNC previous symbol, else alias (only if the
    candidate is not the approved symbol of another gene). hgnc_tsv = HGNC complete set (tab separated)."""
    vn = set(map(str, var_names))
    prev, alias, approved, hid = {}, {}, set(), {}
    if hgnc_tsv is not None:
        h = pd.read_csv(hgnc_tsv, sep="\t", dtype=str, keep_default_na=False, usecols=["hgnc_id", "symbol", "prev_symbol", "alias_symbol"])
        approved = set(h.symbol); hid = dict(zip(h.symbol, h.hgnc_id))
        for s, p, a in zip(h.symbol, h.prev_symbol, h.alias_symbol):
            prev[s] = [x for x in p.split("|") if x]; alias[s] = [x for x in a.split("|") if x]
    out = []
    for _, r in rows.iterrows():
        s = r.human_symbol; d = dict(r); d.update(dataset_symbol="", mapping_route="", hgnc_id=hid.get(s, ""))
        if not s:
            d["mapping_route"] = "no_human_ortholog"
        elif s in vn:
            d.update(dataset_symbol=s, mapping_route="exact")
        else:
            other = approved - {s}
            hit = [p for p in prev.get(s, []) if p in vn and p not in other]
            if hit:
                d.update(dataset_symbol=hit[0], mapping_route="previous")
            else:
                hit = [a for a in alias.get(s, []) if a in vn and a not in other]
                d.update(dataset_symbol=hit[0] if hit else "", mapping_route="alias" if hit else "unresolved")
        out.append(d)
    return pd.DataFrame(out)

# --------------------------------------------------------------------------------------------------- detection
def _csr(X):
    return X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)

def detection_audit(adata, genes, celltype_col, counts_layer="counts", min_ct_cells=200, testable_pct_ct=5.0, testable_pct_all=1.0):
    """overall and per-cell-type detection (% nuclei with counts > 0). Tiers: testable (>= testable_pct_ct % in at
    least one cell type with >= min_ct_cells nuclei AND >= testable_pct_all % overall) / low / not_detected (< 10 counts)."""
    genes = [g for g in dict.fromkeys(genes) if g in adata.var_names]
    sub = adata[:, genes]
    X = _csr(sub.layers[counts_layer] if counts_layer else sub.X)
    det = (X > 0).astype(np.float32)
    ct = adata.obs[celltype_col].astype(str).values
    rows = []
    for c in pd.unique(ct):
        m = ct == c
        pct = np.asarray(det[m].mean(0)).ravel() * 100
        rows += [dict(gene=g, celltype=c, n_nuclei=int(m.sum()), pct_detected=p) for g, p in zip(genes, pct)]
    by_ct = pd.DataFrame(rows)
    ov = pd.DataFrame(dict(gene=genes, n_detected=np.asarray(det.sum(0)).ravel().astype(int), total_counts=np.asarray(X.sum(0)).ravel()))
    ov["pct_detected"] = ov.n_detected / adata.n_obs * 100
    big = by_ct[by_ct.n_nuclei >= min_ct_cells]
    ov["max_pct_celltype"] = ov.gene.map(big.groupby("gene").pct_detected.max()).fillna(0)
    ov["best_celltype"] = ov.gene.map(big.loc[big.groupby("gene").pct_detected.idxmax()].set_index("gene").celltype)
    ov["tier"] = np.where(ov.total_counts < 10, "not_detected",
                          np.where((ov.max_pct_celltype >= testable_pct_ct) & (ov.pct_detected >= testable_pct_all), "testable", "low"))
    return ov, by_ct

# --------------------------------------------------------------------------------------------------- matched controls
def matched_controls(adata, orphans, counts_layer="counts", lognorm_layer="lognorm", nbins=20, nctrl=100, min_nuclei=20,
                     exclude=None, seed=632):
    """expression-matched control genes: quantile bins (nbins x nbins) of mean log expression x detection rate over a
    pool of genes detected in >= min_nuclei nuclei (excluding orphans and `exclude`, e.g. mitochondrial / ribosomal
    genes). Bins with < nctrl genes are widened (Chebyshev radius 1, 2, ...). Orphans are processed in sorted order with
    numpy default_rng(seed), sampling without replacement. Returns (controls long table, gene stats)."""
    C = _csr(adata.layers[counts_layer]); L = _csr(adata.layers[lognorm_layer]) if lognorm_layer else C.log1p()
    det = np.asarray((C > 0).sum(0)).ravel()
    gs = pd.DataFrame(dict(n_detected=det, det_rate=det / adata.n_obs, mean_lognorm=np.asarray(L.mean(0)).ravel()),
                      index=adata.var_names.astype(str))
    orphans = sorted(set(orphans) & set(gs.index)); excl = set([] if exclude is None else list(exclude))
    pool = gs[(gs.n_detected >= min_nuclei) & ~gs.index.isin(orphans) & ~gs.index.isin(excl)].copy()
    qe = np.unique(np.quantile(pool.mean_lognorm, np.linspace(0, 1, nbins + 1)))
    qd = np.unique(np.quantile(pool.det_rate, np.linspace(0, 1, nbins + 1)))
    b = lambda x, e: np.clip(np.searchsorted(e, x, side="right") - 1, 0, len(e) - 2)
    pool["be"], pool["bd"] = b(pool.mean_lognorm.values, qe), b(pool.det_rate.values, qd)
    grid = {k: list(v) for k, v in pool.groupby(["be", "bd"]).groups.items()}
    rng = np.random.default_rng(seed); recs = []
    for g in orphans:
        i, j = int(b(gs.at[g, "mean_lognorm"], qe)), int(b(gs.at[g, "det_rate"], qd)); r = 0
        while True:
            cand = sorted(x for (bi, bj), l in grid.items() if max(abs(bi - i), abs(bj - j)) <= r for x in l)
            if len(cand) >= nctrl: break
            r += 1
        for c in rng.choice(cand, nctrl, replace=False):
            recs.append((g, c, f"E{i:02d}_D{j:02d}", r))
    gs["orphan"] = gs.index.isin(orphans); gs["in_pool"] = gs.index.isin(pool.index)
    return pd.DataFrame(recs, columns=["orphan_gene", "control_gene", "bin", "widen_radius"]), gs

# --------------------------------------------------------------------------------------------------- pseudobulk engine
class PB:
    """pseudobulk engine: raw counts of `genes` summed per key; library size from ALL genes, so CPM is normalised to
    the whole transcriptome. Values are log2(CPM + 1). Keys are labels per nucleus (None = nucleus excluded)."""
    def __init__(self, adata, genes, counts_layer="counts"):
        self.genes = [g for g in dict.fromkeys(genes) if g in adata.var_names]
        C = _csr(adata.layers[counts_layer] if counts_layer else adata.X)
        self.lib = np.asarray(C.sum(1)).ravel().astype(np.float64)
        self.X = C[:, adata.var_names.get_indexer(self.genes)].astype(np.float64).tocsr()
        self.n = adata.n_obs

    def aggregate(self, keys, min_cells=10):
        """keys: array of labels per nucleus (None = excluded). Returns (log2 CPM DataFrame keys x genes, n_cells Series)
        for keys with >= min_cells nuclei."""
        keys = pd.Series(np.asarray(keys, dtype=object))
        keep = keys.notna().values & (keys.astype(str) != "None").values
        codes, uniq = pd.factorize(keys[keep])
        G = sp.csr_matrix((np.ones(len(codes)), (codes, np.where(keep)[0])), shape=(len(uniq), self.n))
        S = (G @ self.X).toarray(); lib = G @ self.lib; n = np.bincount(codes, minlength=len(uniq))
        ok = n >= min_cells
        cpm = S[ok] / np.maximum(lib[ok], 1)[:, None] * 1e6
        return pd.DataFrame(np.log2(cpm + 1), index=np.asarray(uniq)[ok], columns=self.genes), pd.Series(n[ok], index=np.asarray(uniq)[ok])

# --------------------------------------------------------------------------------------------------- tests
def bh(p):
    """Benjamini-Hochberg FDR, NaN-tolerant."""
    p = np.asarray(p, float); out = np.full(p.shape, np.nan); m = ~np.isnan(p)
    if m.any(): out[m] = stats.false_discovery_control(p[m], method="bh")
    return out

def _empirical(stat, ctrl_tbl, orphans, min_ctrl=20):
    """two-sided empirical p of each orphan's statistic among its matched controls (+1 smoothing) and the
    control-standardised effect z = (obs - mean_ctrl) / sd_ctrl."""
    grp = ctrl_tbl.groupby("orphan_gene").control_gene.apply(list)
    out = {}
    for g in orphans:
        o = stat.get(g, np.nan)
        c = stat.reindex(grp[g]).dropna().values if g in grp.index else np.array([])
        if len(c) < min_ctrl or np.isnan(o): out[g] = (np.nan, np.nan); continue
        up = (1 + (c >= o).sum()) / (len(c) + 1); dn = (1 + (c <= o).sum()) / (len(c) + 1)
        sd = c.std(ddof=1)
        out[g] = (min(1.0, 2 * min(up, dn)), (o - c.mean()) / sd if sd > 0 else np.nan)
    return out

def _wilcoxon_asym(D):
    """column-wise Wilcoxon signed-rank p values with the normal approximation (zeros split between ranks).
    SciPy's method='auto' switches to exact/permutation p values when zero differences occur, which is very slow
    for many genes; the asymptotic form is used throughout for speed and consistency."""
    try:
        return stats.wilcoxon(D, axis=0, zero_method="zsplit", method="asymptotic").pvalue
    except TypeError:   # older SciPy: method name 'approx'
        return stats.wilcoxon(D, axis=0, zero_method="zsplit", method="approx").pvalue

def paired_contrast(A, B, orphans, ctrl_tbl, min_donors=4, label=None):
    """within-donor paired contrast. A, B: log2 CPM DataFrames indexed by donor (same genes). Per gene:
    log2FC = mean over donors of (A - B); Wilcoxon signed-rank p over donors; empirical p of log2FC against the
    gene's matched controls (the same contrast computed for the controls). One row per orphan gene."""
    d = A.index.intersection(B.index)
    if len(d) < min_donors: return pd.DataFrame()
    D = A.loc[d] - B.loc[d]
    lfc = D.mean(0)
    with np.errstate(all="ignore"):
        try:
            p = _wilcoxon_asym(D.values)
        except ValueError:
            p = np.full(D.shape[1], np.nan)
    p = pd.Series(np.asarray(p, float), index=D.columns)
    expr = (A.loc[d].mean(0) + B.loc[d].mean(0)) / 2
    orph = [g for g in orphans if g in D.columns]
    emp = _empirical(lfc, ctrl_tbl, orph)
    res = pd.DataFrame(dict(gene=orph, log2FC=lfc[orph].values, p_wilcoxon=p[orph].values, mean_log2cpm=expr[orph].values,
                            frac_donors_up=(D[orph] > 0).mean(0).values, n_donors=len(d),
                            p_empirical=[emp[g][0] for g in orph], z_vs_controls=[emp[g][1] for g in orph]))
    if label is not None: res.insert(0, "contrast", label)
    return res

def finalize(res, by=None, lfc_cut=1.0, alpha=0.05, min_expr=None):
    """BH FDR of p_wilcoxon and p_empirical (within `by` groups if given) and a significance call:
    FDR_wilcoxon < alpha AND p_empirical < alpha AND |log2FC| >= lfc_cut (AND mean_log2cpm >= min_expr if given)."""
    res = res.copy()
    if not len(res): return res
    for c in ("p_wilcoxon", "p_empirical"):
        f = c.replace("p_", "fdr_")
        res[f] = res.groupby(by)[c].transform(bh) if by else bh(res[c].values)
    sig = (res.fdr_wilcoxon < alpha) & (res.p_empirical < alpha) & (res.log2FC.abs() >= lfc_cut)
    if min_expr is not None: sig &= res.mean_log2cpm >= min_expr
    res["significant"] = sig
    res["direction"] = np.where(res.log2FC > 0, "up", "down")
    return res

def celltype_one_vs_rest(pb, ct, donor, orphans, ctrl_tbl, celltypes=None, min_cells=10, min_donors=4):
    """cell-type over-representation: per donor, pseudobulk of the cell type vs pseudobulk of all OTHER nuclei of
    that donor (paired one-vs-rest)."""
    ct = np.asarray(ct, dtype=str); donor = np.asarray(donor, dtype=object)
    out = []
    for c in (celltypes or sorted(pd.unique(ct))):
        m = ct == c
        A, _ = pb.aggregate(np.where(m, donor, None), min_cells=min_cells)
        B, _ = pb.aggregate(np.where(~m, donor, None), min_cells=min_cells)
        r = paired_contrast(A, B, orphans, ctrl_tbl, min_donors=min_donors, label=c)
        if len(r): out.append(r)
    return pd.concat(out, ignore_index=True).rename(columns={"contrast": "celltype"}) if out else pd.DataFrame()

def tau_spm(pb, ct, donor, genes, min_cells=10, min_donors=3):
    """tau (Yanai 2005; Kryuchkova-Mostacci 2017) on log2 of donor-averaged CPM per cell type (cell types with
    >= min_donors donor pseudobulks). Returns (per-gene table, cell type x gene mean CPM)."""
    keys = np.char.add(np.char.add(np.asarray(ct, dtype=str), "||"), np.asarray(donor, dtype=str))
    L, _ = pb.aggregate(keys, min_cells=min_cells)
    cpm = 2 ** L - 1
    ctl = pd.Index([k.split("||")[0] for k in cpm.index])
    nd = ctl.value_counts(); m = cpm.groupby(ctl.values).mean()
    m = m.loc[nd[nd >= min_donors].index.intersection(m.index)]
    genes = [g for g in genes if g in m.columns]
    x = np.log2(m[genes] + 1); xmax = x.max(0).replace(0, np.nan)
    tau = (1 - x.div(xmax, axis=1)).sum(0) / (len(x) - 1)
    return pd.DataFrame(dict(gene=genes, tau=tau.values, top_celltype=m[genes].idxmax(0).values,
                             top_cpm=m[genes].max(0).values, n_celltypes=len(m))), m

def tertile_contrast(pb, values, group, donor, orphans, ctrl_tbl, groups=None, min_cells=10, min_donors=4, q=(1 / 3, 2 / 3)):
    """continuous per-nucleus covariate (disease axis, senescence score ...): within each group (cell type), nuclei in
    the top tertile vs the bottom tertile (tertiles over the group's nuclei), paired by donor."""
    v = np.asarray(values, float); g = np.asarray(group, dtype=str); d = np.asarray(donor, dtype=object)
    out = []
    for c in (groups or sorted(pd.unique(g))):
        m = (g == c) & ~np.isnan(v)
        if m.sum() < 3 * min_cells: continue
        lo, hi = np.quantile(v[m], q)
        A, _ = pb.aggregate(np.where(m & (v >= hi), d, None), min_cells=min_cells)
        B, _ = pb.aggregate(np.where(m & (v <= lo), d, None), min_cells=min_cells)
        r = paired_contrast(A, B, orphans, ctrl_tbl, min_donors=min_donors, label=c)
        if len(r): out.append(r)
    return pd.concat(out, ignore_index=True).rename(columns={"contrast": "group"}) if out else pd.DataFrame()

def subset_contrast(pb, mask_a, mask_b, donor, orphans, ctrl_tbl, label, min_cells=10, min_donors=4):
    """state A vs reference state B (e.g. aberrant basaloid vs AT2), paired by donor."""
    d = np.asarray(donor, dtype=object)
    A, _ = pb.aggregate(np.where(np.asarray(mask_a), d, None), min_cells=min_cells)
    B, _ = pb.aggregate(np.where(np.asarray(mask_b), d, None), min_cells=min_cells)
    return paired_contrast(A, B, orphans, ctrl_tbl, min_donors=min_donors, label=label)

def results_vs_controls(res, orphans, ctrl_tbl, gene_col, lfc_col, p_col, context_col, alpha=0.05):
    """set-level calibration of an existing genome-wide result table (e.g. pseudobulk DGE): per context, the
    fraction of orphan genes with p_col < alpha and their mean |lfc| against the same quantities for 100 matched
    control sets (replicate r = r-th control of every orphan). Empirical two-sided p values."""
    tbl = ctrl_tbl.copy(); tbl["rep"] = tbl.groupby("orphan_gene").cumcount()
    out = []
    for c, r in res.groupby(context_col):
        r = r.set_index(gene_col)
        orph = [g for g in orphans if g in r.index]
        if len(orph) < 5: continue
        f_o = (r.loc[orph, p_col] < alpha).mean(); l_o = r.loc[orph, lfc_col].abs().mean()
        fr, lr = [], []
        for k, t in tbl[tbl.orphan_gene.isin(orph)].groupby("rep"):
            cg = [g for g in t.control_gene if g in r.index]
            if len(cg) < 5: continue
            fr.append((r.loc[cg, p_col] < alpha).mean()); lr.append(r.loc[cg, lfc_col].abs().mean())
        fr, lr = np.array(fr), np.array(lr)
        pe = lambda o, c_: min(1, 2 * min((1 + (c_ >= o).sum()) / (len(c_) + 1), (1 + (c_ <= o).sum()) / (len(c_) + 1)))
        out.append(dict(context=c, n_orphans_tested=len(orph), frac_sig_orphans=f_o, frac_sig_controls_mean=fr.mean(),
                        p_frac=pe(f_o, fr), mean_abs_lfc_orphans=l_o, mean_abs_lfc_controls=lr.mean(), p_abs_lfc=pe(l_o, lr)))
    return pd.DataFrame(out)

# --------------------------------------------------------------------------------------------------- set score
def geneset_score(adata, orphans, ctrl_tbl, lognorm_layer="lognorm", n_rep=100):
    """scDRS-style per-nucleus score: mean z-scored expression of the orphan genes minus the mean over n_rep matched
    control sets (replicate r uses the r-th control of every orphan), divided by the sd over the control sets."""
    orph = [g for g in orphans if g in adata.var_names]
    tbl = ctrl_tbl[ctrl_tbl.orphan_gene.isin(orph)].copy(); tbl["rep"] = tbl.groupby("orphan_gene").cumcount()
    genes = list(dict.fromkeys(orph + tbl.control_gene.tolist()))
    X = adata[:, genes].layers[lognorm_layer]
    X = (X.toarray() if sp.issparse(X) else np.asarray(X)).astype(np.float32)
    mu, sd = X.mean(0), X.std(0); sd[sd == 0] = 1
    Z = pd.DataFrame((X - mu) / sd, columns=genes)
    s_or = Z[orph].mean(1).values
    reps = np.column_stack([Z[tbl.loc[tbl.rep == r, "control_gene"].values].mean(1).values
                            for r in range(min(n_rep, int(tbl.rep.max()) + 1))])
    return (s_or - reps.mean(1)) / reps.std(1, ddof=1)

# --------------------------------------------------------------------------------------------------- sex gate
def sex_gate(obs, sex_col, subject_col, celltype_col, min_subjects_per_sex=2, condition_col=None, min_cells=10):
    """per cell type (and condition): subjects per sex that contribute >= min_cells nuclei. A sex test is possible in a
    cell type only if both sexes reach min_subjects_per_sex subjects in every condition. Returns (table, any_possible)."""
    cols = [celltype_col] + ([condition_col] if condition_col else []) + [sex_col, subject_col]
    o = obs[cols].astype(str)
    n_cells = o.groupby(cols).size().reset_index(name="n")
    n_cells = n_cells[n_cells.n >= min_cells]
    keys = [celltype_col] + ([condition_col] if condition_col else [])
    n = n_cells.groupby(keys + [sex_col]).size().unstack(sex_col, fill_value=0)
    sexes = sorted(o[sex_col].unique())
    for s in sexes:
        if s not in n.columns: n[s] = 0
    n["sex_test_possible"] = (n[sexes].min(1) >= min_subjects_per_sex) & (len(sexes) >= 2)
    tab = n.reset_index()
    poss = tab.groupby(celltype_col).sex_test_possible.all()
    tab["celltype_possible"] = tab[celltype_col].map(poss)
    return tab, bool(poss.any())

# --------------------------------------------------------------------------------------------------- ranking
def rank_genes(evidence, gene_col="gene"):
    """evidence: long table with columns gene, axis, context, log2FC, fdr, significant (bool).
    Per gene: tests, significant hits, axes hit, strongest |log2FC| among significant hits, best FDR, top hit.
    Ranked by number of axes hit, then hits, then strongest effect."""
    e = evidence.copy()
    g = e.groupby(gene_col)
    out = pd.DataFrame(dict(n_tests=g.size(), best_fdr=g["fdr"].min(), max_abs_log2FC=g["log2FC"].apply(lambda s: s.abs().max())))
    sig = e[e.significant]
    if len(sig):
        sg = sig.groupby(gene_col)
        out["n_hits"] = sg.size(); out["n_axes_hit"] = sg["axis"].nunique()
        out["axes_hit"] = sg["axis"].apply(lambda s: ", ".join(sorted(set(s))))
        out["max_abs_log2FC_sig"] = sg["log2FC"].apply(lambda s: s.abs().max())
        top = sig.loc[sg["log2FC"].apply(lambda s: s.abs().idxmax()).values].set_index(gene_col)
        out["top_hit"] = top.axis + ": " + top.context.astype(str) + " (log2FC " + top.log2FC.round(2).astype(str) + ")"
    for c, v in (("n_hits", 0), ("n_axes_hit", 0), ("axes_hit", ""), ("top_hit", ""), ("max_abs_log2FC_sig", 0.0)):
        if c not in out: out[c] = v
        out[c] = out[c].fillna(v)
    out["n_hits"] = out.n_hits.astype(int); out["n_axes_hit"] = out.n_axes_hit.astype(int)
    return out.sort_values(["n_axes_hit", "n_hits", "max_abs_log2FC_sig", "best_fdr"], ascending=[False, False, False, True]).reset_index()

def sex_test(pb, ct, donor, sex, condition, orphans, ctrl_tbl, gate_tbl, celltype_col="celltype", min_cells=10,
             female="female", male="male"):
    """sex comparison for cell types that pass sex_gate(): per cell type and condition, donor-level pseudobulk
    log2 CPM, female minus male mean (log2FC) with a Mann-Whitney U test over donors; conditions are combined by
    averaging log2FC and Stouffer-combining the one-sided p values. Empirical p against matched controls."""
    ct = np.asarray(ct, dtype=str); donor = np.asarray(donor, dtype=str); sex = np.asarray(sex, dtype=str); cond = np.asarray(condition, dtype=str)
    ok = gate_tbl.loc[gate_tbl.celltype_possible.astype(bool), celltype_col].unique()
    out = []
    for c in ok:
        lfcs, zs = [], []
        for k in pd.unique(cond):
            m = (ct == c) & (cond == k)
            L, _ = pb.aggregate(np.where(m, np.char.add(np.char.add(sex, "||"), donor), None), min_cells=min_cells)
            s = np.array([i.split("||")[0] for i in L.index])
            F, M = L[s == female], L[s == male]
            if len(F) < 2 or len(M) < 2: continue
            lfcs.append(F.mean(0) - M.mean(0))
            p1 = stats.mannwhitneyu(F.values, M.values, axis=0, alternative="greater").pvalue
            zs.append(pd.Series(stats.norm.isf(np.clip(p1, 1e-300, 1 - 1e-16)), index=L.columns))
        if not lfcs: continue
        lfc = pd.concat(lfcs, axis=1).mean(1); z = pd.concat(zs, axis=1).sum(1) / np.sqrt(len(zs))
        p = 2 * stats.norm.sf(z.abs())
        orph = [g for g in orphans if g in lfc.index]; emp = _empirical(lfc, ctrl_tbl, orph)
        out.append(pd.DataFrame(dict(celltype=c, gene=orph, log2FC=lfc[orph].values, p_wilcoxon=p[orph].values if hasattr(p, "values") else p,
                                     mean_log2cpm=np.nan, n_conditions=len(lfcs), p_empirical=[emp[g][0] for g in orph],
                                     z_vs_controls=[emp[g][1] for g in orph])))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()
