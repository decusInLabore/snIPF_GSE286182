#!/usr/bin/env python3
"""Tier-2 discriminating tests: re-test the explanations that the project's own data left open in an independent
reference object (one or more whole-cell scRNA-seq cohorts with donor, condition and cell-type labels).

The reference object is READ ONLY. It is opened with h5py in read mode; only obs, var and the layers named in the
config are read, and its md5 is compared before and after the run (verify_md5).

Each tier-2 check is ONE pre-specified test of one explanation in one mapped cell type, run per cohort and pooled
over cohorts. Decision rule (nominal alpha, as in tier 1; revised 2026-12-22 after an independent review):
  pass          pooled test in the predicted direction with p < alpha, and no single cohort significant the other way;
                state checks (tertiles, cycle) and enrichment also need empirical p < alpha against matched controls
  fail          pooled test in the opposite direction with p < alpha (same empirical gate for state / enrichment checks);
                for 'absent' predictions: equivalence - the whole 95 % interval within +-0.585 log2 (1.5-fold), no cohort
                significant
  effect-present rule: a condition re-test needs a significant IPF-vs-Control effect here; an enrichment re-test a
                significant over-representation here; persistence checks (effect present, enrichment) use the
                ambient-corrected layer when the reference has one
  inconclusive  anything else (too few donors, p >= alpha, cohorts disagree)
  not_testable  the reference cannot answer it (cell type not mapped, gene missing, no effect to replicate)
Every check also carries an empirical p of the pooled statistic against the gene's expression-matched control genes
(re-matched in the reference with the core method); it is reported, not used for the decision.

Pooled tests
  between-donor (IPF vs Control within a cell type): OLS on donor log2 CPM, y ~ condition + cohort; t-test on the
    condition coefficient. Per cohort: difference of donor means, Mann-Whitney p.
  within-donor (tertiles, S/G2M vs G1, one-vs-rest): donor differences pooled over cohorts, Wilcoxon signed-rank.

Vocabulary (check name -> what it predicts if the explanation is true); CHECK_CLASS2 feeds board.deciding().
"""
from __future__ import annotations

import hashlib
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

ALPHA = 0.05
EQ = 0.585          # equivalence bound, log2 (1.5-fold)

CHECKS2 = {
    "rep_condition_same_dir": "IPF vs Control in the mapped cell type of the reference, same direction as in this dataset",
    "rep_condition_proxy": "IPF vs Control in the reference in the direction of this dataset's disease-axis effect (proxy; the reference has no fibrosis grades)",
    "rep_effect_present": "the condition effect of this dataset is present (same direction) in whole-cell data of the mapped cell type",
    "rep_fine_label_persists": "the condition effect persists within the reference's fine (HLCA) label of the cell type",
    "rep_celltype_enriched": "over-represented in the mapped cell type of the reference (paired one-vs-rest)",
    "rep_no_condition_home": "no condition effect in the mapped home cell type: 95 % interval within +-0.585 log2 (1.5-fold), no cohort significant",
    "rep_g0_tertile": "higher in the G0-arrest top tertile of the mapped cell type in the reference",
    "rep_senmayo_tertile": "higher in the SenMayo top tertile of the mapped cell type in the reference",
    "rep_cycle_not_up": "not higher in S/G2M than G1 cells of the mapped cell type in the reference",
    "rep_g0_adjusted": "rises with the G0-arrest score with SenMayo held fixed (within-donor joint model) in the reference",
    "rep_senmayo_adjusted": "rises with the SenMayo score with G0-arrest held fixed (within-donor joint model) in the reference",
}
# 'replication' decides biological explanations; 'replication_artefact' decides technical rivals (same split as tier 1)
CHECK_CLASS2 = {
    "rep_condition_same_dir": "replication", "rep_no_condition_home": "replication", "rep_g0_tertile": "replication",
    "rep_senmayo_tertile": "replication", "rep_cycle_not_up": "replication",
    "rep_effect_present": "replication_artefact", "rep_fine_label_persists": "replication_artefact", "rep_condition_proxy": "replication_artefact",
    "rep_celltype_enriched": "replication_artefact", "rep_g0_adjusted": "replication", "rep_senmayo_adjusted": "replication",
}
# explanation kind -> [(check, if_passes)]
DESIGN2 = {
    "quiescence": [("rep_g0_tertile", "supports"), ("rep_cycle_not_up", "supports"), ("rep_g0_adjusted", "supports")],
    "senescence": [("rep_senmayo_tertile", "supports"), ("rep_senmayo_adjusted", "supports")],
    "disease_state": [("rep_condition_same_dir", "supports"), ("rep_fine_label_persists", "supports")],
    "composition": [("rep_fine_label_persists", "contradicts")],
    "ambient": [("rep_effect_present", "contradicts"), ("rep_celltype_enriched", "contradicts")],
    "identity": [("rep_celltype_enriched", "supports"), ("rep_no_condition_home", "supports")],
    "single_donor": [("rep_effect_present", "contradicts")],
}
# function explanations: their own tier-1 checks, translated
FROM_TIER1 = {
    "g0_tertile": "rep_g0_tertile", "senmayo_tertile": "rep_senmayo_tertile", "cycle_not_up": "rep_cycle_not_up",
    # review 2026-12-22: a translation must not promote a check to a deciding class. The disease-axis check becomes a
    # non-deciding proxy; lodo_stable (artefact class) has no tier-2 counterpart for function explanations.
    "disease_axis_tertile": "rep_condition_proxy", "fine_label_persists": "rep_fine_label_persists",
    "ambient_dge_persists": "rep_effect_present", "ambient_celltype_persists": "rep_celltype_enriched",
    "no_condition_effect_home": "rep_no_condition_home",
    "g0_adjusted": "rep_g0_adjusted", "senmayo_adjusted": "rep_senmayo_adjusted",
}


# --------------------------------------------------------------------------------------------------- read-only access
def md5(path: Path, chunk=1 << 24) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def verify_md5(path: Path, expected: str | None = None) -> str:
    m = md5(path)
    if expected and m != expected:
        raise RuntimeError(f"reference md5 {m} != expected {expected}: the file changed, stop")
    return m


def _cat(g):
    if isinstance(g, h5py.Group):
        cats = np.array([x.decode() if isinstance(x, bytes) else x for x in g["categories"][:]], dtype=object)
        codes = g["codes"][:]
        out = np.where(codes >= 0, cats[np.clip(codes, 0, None)], None)
        return pd.Series(out, dtype=object)
    v = g[:]
    return pd.Series([x.decode() if isinstance(x, bytes) else x for x in v]) if v.dtype.kind in "OS" else pd.Series(v)


def read_reference(path: Path, obs_cols: list[str], layers: list[str]):
    """obs (selected columns), var names and CSR layers of an h5ad, opened read-only with h5py."""
    with h5py.File(path, "r") as f:
        obs = pd.DataFrame({c: _cat(f["obs"][c]) for c in obs_cols})
        vi = f["var"].attrs["_index"]
        var = pd.Index([x.decode() if isinstance(x, bytes) else x for x in f["var"][vi][:]])
        L = {}
        for l in layers:
            g = f["layers"][l]
            shape = tuple(g.attrs["shape"])
            L[l] = sp.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=shape)
    return obs, var, L


# --------------------------------------------------------------------------------------------------- state scores
def score_genes(L: sp.csr_matrix, var: pd.Index, genes, n_bins=25, ctrl_size=50, seed=0):
    """scanpy score_genes algorithm (Satija 2015) on a log-normalised CSR matrix: mean of the set minus the mean of
    expression-binned random control genes."""
    genes = [g for g in dict.fromkeys(genes) if g in var]
    mean = np.asarray(L.mean(0)).ravel()
    s = pd.Series(mean, index=var)
    s = s[~s.index.duplicated()]
    n_items = int(np.round(len(s) / (n_bins - 1)))
    cut = s.rank(method="min") // n_items
    rng = np.random.default_rng(seed)
    ctrl = set()
    for b in np.unique(cut.loc[genes]):
        pool = np.array(cut[cut == b].index.difference(genes))
        if len(pool):
            ctrl |= set(rng.choice(pool, min(ctrl_size, len(pool)), replace=False))
    gi = var.get_indexer(genes); ci = var.get_indexer(sorted(ctrl))
    return np.asarray(L[:, gi].mean(1)).ravel() - np.asarray(L[:, ci].mean(1)).ravel(), len(genes)


# --------------------------------------------------------------------------------------------------- pooled statistics
def _ols_condition(Y: pd.DataFrame, cond: np.ndarray, cohort: np.ndarray):
    """Y donors x genes; cond 1 = disease, 0 = reference. Returns (beta, se, p) per column for y ~ cond + cohort."""
    coh = pd.get_dummies(pd.Series(cohort), drop_first=True).astype(float).values
    X = np.column_stack([np.ones(len(cond)), cond.astype(float), coh])
    beta, *_ = np.linalg.lstsq(X, Y.values, rcond=None)
    resid = Y.values - X @ beta
    dof = max(len(cond) - X.shape[1], 1)
    s2 = (resid ** 2).sum(0) / dof
    xtx = np.linalg.pinv(X.T @ X)
    se = np.sqrt(s2 * xtx[1, 1])
    with np.errstate(all="ignore"):
        t = beta[1] / se
    p = 2 * stats.t.sf(np.abs(t), dof)
    return pd.Series(beta[1], Y.columns), pd.Series(se, Y.columns), pd.Series(p, Y.columns)


def _wilcoxon_cols(D: pd.DataFrame):
    with np.errstate(all="ignore"):
        try:
            p = stats.wilcoxon(D.values, axis=0, zero_method="zsplit", method="asymptotic").pvalue
        except TypeError:
            p = stats.wilcoxon(D.values, axis=0, zero_method="zsplit", method="approx").pvalue
    return pd.Series(np.asarray(p, float), D.columns)


def _emp(stat: pd.Series, gene: str, ctrl: list[str]):
    o = stat.get(gene, np.nan); c = stat.reindex(ctrl).dropna().values
    if np.isnan(o) or len(c) < 20:
        return np.nan
    return min(1.0, 2 * min((1 + (c >= o).sum()) / (len(c) + 1), (1 + (c <= o).sum()) / (len(c) + 1)))


class Reference:
    """Pseudobulk engine over the reference: donor key = cohort:donor; log2 CPM with whole-transcriptome library size."""

    def __init__(self, obs, var, counts, genes, cols, levels, ambient=None):
        self.obs, self.cols, self.levels = obs.reset_index(drop=True), cols, levels
        self.genes = [g for g in dict.fromkeys(genes) if g in var]
        gi = var.get_indexer(self.genes)
        self.lib = np.asarray(counts.sum(1)).ravel().astype(np.float64)
        self.X = counts[:, gi].astype(np.float64).tocsr()
        self.Xa = ambient[:, gi].astype(np.float64).tocsr() if ambient is not None else None
        o = self.obs
        self.cohort = o[cols["cohort"]].astype(str).values
        self.donor = (o[cols["cohort"]].astype(str) + ":" + o[cols["donor"]].astype(str)).values
        self.ct = o[cols["celltype"]].astype(str).values
        cd = pd.Series(o[cols["condition"]].astype(str).values, index=self.donor)
        self.cond_of_donor = cd[~cd.index.duplicated()]
        self.cohort_of_donor = pd.Series(self.cohort, index=self.donor)
        self.cohort_of_donor = self.cohort_of_donor[~self.cohort_of_donor.index.duplicated()]

    def pb(self, mask, min_cells=10, ambient=False):
        X = self.Xa if ambient else self.X
        keys = pd.Series(np.where(mask, self.donor, None))
        keep = keys.notna().values
        codes, uniq = pd.factorize(keys[keep])
        G = sp.csr_matrix((np.ones(len(codes)), (codes, np.where(keep)[0])), shape=(len(uniq), len(self.donor)))
        S = (G @ X).toarray(); lib = G @ self.lib; n = np.bincount(codes, minlength=len(uniq))
        ok = n >= min_cells
        return pd.DataFrame(np.log2(S[ok] / np.maximum(lib[ok], 1)[:, None] * 1e6 + 1), index=np.asarray(uniq)[ok], columns=self.genes)

    # ---- between donors
    def condition(self, ct_mask, gene, ctrl, ambient=False, min_donors=3):
        M = self.pb(ct_mask, ambient=ambient)
        cols = [g for g in [gene] + ctrl if g in M.columns]
        M = M[cols]
        cond = (self.cond_of_donor.reindex(M.index).values == self.levels[0]).astype(int)
        coh = self.cohort_of_donor.reindex(M.index).values
        per = []
        for c in sorted(set(coh)):
            m = coh == c
            a, b = M.loc[m & (cond == 1), gene], M.loc[m & (cond == 0), gene]
            if len(a) >= min_donors and len(b) >= min_donors:
                per.append(dict(cohort=c, diff=a.mean() - b.mean(), p=stats.mannwhitneyu(a, b).pvalue, n_disease=len(a), n_ref=len(b)))
            else:
                per.append(dict(cohort=c, diff=np.nan, p=np.nan, n_disease=len(a), n_ref=len(b)))
        per = pd.DataFrame(per)
        if (cond == 1).sum() < min_donors or (cond == 0).sum() < min_donors:
            return None, per
        beta, se, p = _ols_condition(M, cond, coh)
        return dict(stat=beta[gene], se=se[gene], p=p[gene], p_emp=_emp(beta, gene, ctrl),
                    n_disease=int((cond == 1).sum()), n_ref=int((cond == 0).sum()), mde=2.8 * se[gene]), per

    def condition_vec(self, mask, cols, min_donors=3):
        """y ~ condition + cohort on donor pseudobulks of `mask` for all `cols`: (beta, se, p) Series, n_disease, n_ref."""
        M = self.pb(mask)
        cols = [g for g in cols if g in M.columns]
        cond = (self.cond_of_donor.reindex(M.index).values == self.levels[0]).astype(int)
        if (cond == 1).sum() < min_donors or (cond == 0).sum() < min_donors:
            return None
        coh = self.cohort_of_donor.reindex(M.index).values
        b, se, p = _ols_condition(M[cols], cond, coh)
        return b, se, p, int((cond == 1).sum()), int((cond == 0).sum())

    def lognorm(self, mask, cols):
        """per-cell log1p(counts / library x 1e4) of `cols` for the cells in `mask` (dense)."""
        ii = np.where(mask)[0]; gi = [self.genes.index(g) for g in cols]
        X = self.X[ii][:, gi].toarray()
        return np.log1p(X / np.maximum(self.lib[ii], 1)[:, None] * 1e4)

    # ---- within donors
    def paired(self, mask_a, mask_b, gene, ctrl, min_donors=4, ambient=False):
        A, B = self.pb(mask_a, ambient=ambient), self.pb(mask_b, ambient=ambient)
        d = A.index.intersection(B.index)
        cols = [g for g in [gene] + ctrl if g in A.columns]
        D = A.loc[d, cols] - B.loc[d, cols]
        coh = self.cohort_of_donor.reindex(d).values
        per = []
        for c in sorted(set(coh)):
            x = D.loc[coh == c, gene]
            if len(x) >= min_donors:
                per.append(dict(cohort=c, diff=x.mean(), p=stats.wilcoxon(x, zero_method="zsplit").pvalue if (x != 0).any() else 1.0, n_donors=len(x)))
            else:
                per.append(dict(cohort=c, diff=np.nan, p=np.nan, n_donors=len(x)))
        per = pd.DataFrame(per)
        if len(d) < min_donors:
            return None, per
        lfc = D.mean(0); p = _wilcoxon_cols(D)
        return dict(stat=lfc[gene], p=p[gene], p_emp=_emp(lfc, gene, ctrl), n_donors=len(d)), per


# --------------------------------------------------------------------------------------------------- decisions
def _directional(res, per, want_positive, need_emp=False):
    """need_emp: also require empirical p < alpha against the matched controls (state and enrichment checks, as tier 1
    does for enrichment): a shift that matched control genes show equally is not specific to the gene."""
    if res is None or np.isnan(res["stat"]) or np.isnan(res["p"]):
        return "inconclusive"
    good = res["stat"] > 0 if want_positive else res["stat"] < 0
    against = per[(per.p < ALPHA) & ((per["diff"] > 0) != want_positive)] if len(per) else per
    if need_emp and not (res.get("p_emp", np.nan) < ALPHA):
        return "inconclusive"
    if res["p"] < ALPHA:
        if good:
            return "pass" if not len(against) else "inconclusive"
        return "fail"
    return "inconclusive"


def _fmt(res, per, label):
    if res is None:
        s = f"{label}: too few donors"
    else:
        s = f"{label}: pooled {res['stat']:+.2f} log2 (p {res['p']:.3g}, empirical p {res['p_emp']:.3g}"
        s += f", {res.get('n_disease', res.get('n_donors'))}" + (f" vs {res['n_ref']} donors)" if "n_ref" in res else " donors)")
    if len(per):
        s += "; per cohort " + ", ".join(f"{r.cohort} {r['diff']:+.2f} (p {r.p:.2g})" if not np.isnan(r["diff"]) else f"{r.cohort} n/a" for _, r in per.iterrows())
    return s


def run_check(R: Reference, name, gene, ct_ref, ctrl, d632, effect632, cfg, enriched632=False):
    """One tier-2 check. d632: sign of the condition effect in this dataset (+1 / -1 / 0); effect632: was that effect
    (IPF vs Control, as tier 1) significant here; enriched632: was the gene significantly over-represented in
    this cell type here. Effect-present rule (as in tier 1): a re-test of an effect or an enrichment needs that effect
    or enrichment in this dataset first; otherwise it is not testable. Returns (outcome, value, evidence, per-cohort table)."""
    if ct_ref is None:
        return "not_testable", "cell type not mapped to the reference", "", None
    if gene not in R.genes:
        return "not_testable", "gene not in the reference", "", None
    m = R.ct == ct_ref
    ev = f"{cfg['label']}#celltype={ct_ref};gene={gene}"
    if name == "rep_fine_label_persists":
        # composition: does the IPF effect persist WITHIN sub-states of the mapped cell type? Sub-states = a finer
        # partition of the reference (cfg finer_label, e.g. Leiden clusters). Per sub-state y ~ condition + cohort;
        # sub-state estimates combined by inverse variance. Without a finer partition: not testable.
        fl = cfg.get("finer_label")
        if not fl or fl not in R.obs:
            return "not_testable", "no finer partition of the reference: composition not testable", "", None
        if d632 == 0 or not effect632:
            return "not_testable", "no significant IPF-vs-Control effect in this dataset to replicate", "", None
        sub = R.obs[fl].astype(str).values
        cols = [gene] + [g for g in ctrl if g in R.genes]
        ests, rows = [], []
        for s_ in pd.Series(sub[m]).value_counts().index:
            r_ = R.condition_vec(m & (sub == s_), cols)
            if r_ is None:
                continue
            b_, se_, p_, na, nb = r_
            if not np.isfinite(se_[gene]) or se_[gene] <= 0:
                continue
            ests.append((b_, se_)); rows.append(dict(cohort=f"sub-state {s_}", diff=b_[gene], p=p_[gene], n_disease=na, n_ref=nb))
        per = pd.DataFrame(rows)
        if len(ests) < 2:
            return "not_testable", f"fewer than 2 sub-states of {ct_ref} with >= 3 donors per group: composition not testable", "", None
        W = pd.concat([1 / e[1] ** 2 for e in ests], axis=1); Bm = pd.concat([e[0] for e in ests], axis=1)
        bc = (Bm * W).sum(1) / W.sum(1); sec = 1 / np.sqrt(W.sum(1))
        pc = pd.Series(2 * stats.norm.sf(np.abs((bc / sec).values)), index=bc.index)
        res = dict(stat=bc[gene], se=sec[gene], p=pc[gene], p_emp=_emp(bc, gene, ctrl), n_donors=len(ests))
        out = _directional(res, per, d632 > 0)
        if out == "inconclusive" and -EQ < res["stat"] - 1.96 * res["se"] and res["stat"] + 1.96 * res["se"] < EQ:
            out = "fail"            # gone within sub-states (equivalence): the whole-type effect is a mix shift
        v = (f"IPF vs Control within {len(ests)} sub-states ({fl}) of {ct_ref}: combined {res['stat']:+.2f} log2 (p {res['p']:.3g}, "
             f"empirical p {res['p_emp']:.3g}); " + ", ".join(f"{r_['cohort']} {r_['diff']:+.2f}" for _, r_ in per.iterrows()))
        return out, v, ev, per.assign(check=name)
    if name in ("rep_g0_adjusted", "rep_senmayo_adjusted"):
        import tier1_checks as t1
        cols = [gene] + [g for g in ctrl if g in R.genes]
        E = R.lognorm(m, cols)
        bg, bs, dons = t1.joint_state_coefs(E, R.obs["g0_arrest_score"].values[m], R.obs["senmayo_score"].values[m], R.donor[m])
        B = bg if name == "rep_g0_adjusted" else bs
        o, p_, pe, n = t1.joint_state_test(B, 0, list(range(1, len(cols))))
        if np.isnan(o):
            return "inconclusive", "too few donors with >= 20 cells", ev, None
        coh = R.cohort_of_donor.reindex(dons).values
        per = pd.DataFrame([dict(cohort=c, diff=B[coh == c, 0].mean(), n_donors=int((coh == c).sum()),
                                 p=(stats.wilcoxon(B[coh == c, 0], zero_method="zsplit").pvalue if (coh == c).sum() >= 4 else np.nan))
                            for c in sorted(set(coh))])
        res = dict(stat=o, p=p_, p_emp=pe, n_donors=n)
        out = _directional(res, per, True, need_emp=True)
        small = out in ("pass", "fail") and abs(o) < t1.JOINT_MIN
        if small:
            out = "inconclusive"     # detectable but below the minimum effect size (t1.JOINT_MIN)
        lab = "G0-arrest, SenMayo held fixed" if name == "rep_g0_adjusted" else "SenMayo, G0-arrest held fixed"
        lab += f" (mean within-donor coefficient, minimum {t1.JOINT_MIN}" + ("; below the minimum effect size)" if small else ")")
        return out, _fmt(res, per, lab).replace(" log2 (", " (", 1), ev, per.assign(check=name)
    if name in ("rep_condition_same_dir", "rep_effect_present", "rep_condition_proxy"):
        if d632 == 0 or not effect632:
            return "not_testable", "no significant IPF-vs-Control effect in this dataset to replicate", "", None
        amb = name == "rep_effect_present" and R.Xa is not None     # whole-cell persistence on ambient-corrected counts
        res, per = R.condition(m, gene, ctrl, ambient=amb)
        lab = "IPF vs Control" + (" (ambient-corrected counts)" if amb else "")
        out = _directional(res, per, d632 > 0)
        if name == "rep_effect_present" and out == "fail":
            out = "inconclusive"    # opposite direction is not 'absent'; left to rep_condition_same_dir
        if name == "rep_effect_present" and out == "inconclusive" and res is not None and not np.isnan(res["se"]):
            # absent = equivalence: the whole 95 % interval lies within +-0.585 log2 (1.5-fold) and no cohort is significant
            lo_, hi_ = res["stat"] - 1.96 * res["se"], res["stat"] + 1.96 * res["se"]
            if -EQ < lo_ and hi_ < EQ and not (per.p < ALPHA).any():
                out = "fail"
        v = _fmt(res, per, lab) + (f"; 95 % interval {res['stat'] - 1.96 * res['se']:+.2f} to {res['stat'] + 1.96 * res['se']:+.2f}" if res is not None else "")
        return out, v, ev, per.assign(check=name)
    if name == "rep_no_condition_home":
        res, per = R.condition(m, gene, ctrl)
        if res is None:
            return "inconclusive", _fmt(res, per, "IPF vs Control"), ev, per.assign(check=name)
        lo_, hi_ = res["stat"] - 1.96 * res["se"], res["stat"] + 1.96 * res["se"]
        if res["p"] < ALPHA and abs(res["stat"]) >= 0.5:
            out = "fail"
        elif -EQ < lo_ and hi_ < EQ and not (per.p < ALPHA).any():
            out = "pass"                                  # equivalence: no 1.5-fold effect, no cohort significant
        else:
            out = "inconclusive"
        return out, _fmt(res, per, "IPF vs Control") + f"; 95 % interval {lo_:+.2f} to {hi_:+.2f}", ev, per.assign(check=name)
    if name == "rep_celltype_enriched":
        if not enriched632:
            return "not_testable", "not over-represented in this cell type in this dataset: no enrichment to replicate", "", None
        amb = R.Xa is not None
        res, per = R.paired(m, ~m, gene, ctrl, ambient=amb)
        return _directional(res, per, True, need_emp=True), _fmt(res, per, "one-vs-rest" + (" (ambient-corrected counts)" if amb else "")), ev, per.assign(check=name)
    if name in ("rep_g0_tertile", "rep_senmayo_tertile"):
        sc = R.obs["g0_arrest_score" if name == "rep_g0_tertile" else "senmayo_score"].values.astype(float)
        hi = np.zeros(len(m), bool); lo = np.zeros(len(m), bool)
        for c in np.unique(R.cohort):          # tertiles within cohort x cell type
            mc = m & (R.cohort == c)
            if mc.sum() < 30:
                continue
            q1, q2 = np.quantile(sc[mc], [1 / 3, 2 / 3])
            hi |= mc & (sc >= q2); lo |= mc & (sc <= q1)
        res, per = R.paired(hi, lo, gene, ctrl)
        return _directional(res, per, True, need_emp=True), _fmt(res, per, "top vs bottom tertile"), ev, per.assign(check=name)
    if name == "rep_cycle_not_up":
        ph = R.obs[R.cols["phase"]].astype(str).values
        res, per = R.paired(m & np.isin(ph, ["S", "G2M"]), m & (ph == "G1"), gene, ctrl)
        if res is None:
            return "inconclusive", _fmt(res, per, "S/G2M vs G1"), ev, per.assign(check=name)
        spec = res.get("p_emp", np.nan) < ALPHA          # specific to the gene, not shared by matched controls
        if res["p"] < ALPHA and res["stat"] > 0 and spec:
            out = "fail"
        elif res["stat"] <= 0 and res["p"] < ALPHA and spec:
            out = "pass"
        else:
            out = "inconclusive"
        return out, _fmt(res, per, "S/G2M vs G1"), ev, per.assign(check=name)
    return "not_testable", "check not in the tier-2 vocabulary", "", None


# --------------------------------------------------------------------------------------------------- board wiring
def add_checks(board: list[dict], mapping: dict, only_status=("alive",), tag="t2") -> pd.DataFrame:
    """Append tier-2 checks to the open explanations of the board (in place). Returns the new checks as a table.
    Function explanations get the translation of their own tier-1 checks (FROM_TIER1)."""
    rows = []
    for e in board:
        for x in e["explanations"]:
            if x["status"] not in only_status:
                continue
            if any(c["check"] in CHECKS2 for c in x["checks"]):
                continue                                   # already re-tested
            if x["kind"] == "function":
                plan = []
                for c in x["checks"]:
                    t = FROM_TIER1.get(c["check"])
                    if t and t not in [p[0] for p in plan]:
                        plan.append((t, c["if_passes"]))
            else:
                plan = DESIGN2.get(x["kind"], [])
            ctx = x.get("context", "")
            for i, (chk, ifp) in enumerate(plan, 1):
                c = dict(check_id=f"{x['id']}.{tag}.{i}", check=chk, params={"context": ctx, "reference_celltype": mapping.get(ctx, {}).get("label")},
                         predicts=CHECKS2[chk], if_passes=ifp, looked_at=False, outcome="not_run", value="", evidence="")
                x["checks"].append(c)
                rows.append(dict(gene=e["gene"], explanation=x["id"], kind=x["kind"], context=ctx, **c))
    return pd.DataFrame(rows)
