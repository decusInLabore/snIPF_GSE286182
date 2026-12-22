#!/usr/bin/env python3
"""Tier-1 discriminating tests: run every board check that needs no new data, on the object and result tables already
in the project. One function per check of the board vocabulary (bahler-function-hypotheses/scripts/board.py CHECKS).

Every check is ONE pre-specified test for one gene in one context, so its decision rule is nominal:
  pass          the predicted direction with p < alpha (or the stated condition holds)
  fail          the opposite direction with p < alpha (or the stated condition is clearly violated)
  inconclusive  anything else (too few donors, p >= alpha, missing value)
  not_testable  the data cannot answer it (layer absent, gene not in the result table ...)
These are checks of predictions, not discoveries; the genome-wide calls of the core chapters are unchanged.

run_checks(checks_table, ctx) -> DataFrame(check_id, outcome, value, evidence). ctx is a dict with the tables and
objects the checks need (see build_context).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

ALPHA = 0.05
JOINT_MIN = 0.1     # joint state model: minimum |mean within-donor coefficient| (log expression per SD of the score) for pass / fail;
                    # below it a significant coefficient is called inconclusive (negligible). Params key `joint_min_coef`.


def _state(states: pd.DataFrame, gene: str, ct: str, axis_rx: str):
    s = states[(states.gene == gene) & (states.context.astype(str) == ct) & states.axis.str.contains(axis_rx, case=False, regex=True)]
    return None if not len(s) else s.iloc[0]


def _dir_outcome(lfc, p, want_positive=True, alpha=ALPHA):
    if lfc is None or p is None or np.isnan(lfc) or np.isnan(p):
        return "inconclusive"
    good = lfc > 0 if want_positive else lfc < 0
    if p < alpha:
        return "pass" if good else "fail"
    return "inconclusive"


def check_state(ctx, gene, ct, axis_rx, want_positive=True, label=""):
    r = _state(ctx["states"], gene, ct, axis_rx)
    if r is None:
        return "not_testable", f"no {label} contrast for {ct}", ""
    return (_dir_outcome(r.log2FC, r.p_wilcoxon, want_positive),
            f"log2FC {r.log2FC:.2f}, p {r.p_wilcoxon:.3g}, {int(r.n_donors)} donors",
            f"cell_state_results.tsv#axis={r.axis};context={ct};gene={gene}")


def check_cycle_not_up(ctx, gene, ct):
    r = _state(ctx["states"], gene, ct, r"cell cycle")
    if r is None:
        return "not_testable", f"no cell-cycle contrast for {ct}", ""
    if r.p_wilcoxon < ALPHA and r.log2FC > 0:
        out = "fail"
    elif r.log2FC <= 0:
        out = "pass" if r.p_wilcoxon < ALPHA else "inconclusive"
    else:
        out = "inconclusive"
    return out, f"log2FC {r.log2FC:.2f}, p {r.p_wilcoxon:.3g}", f"cell_state_results.tsv#axis=cell cycle;context={ct};gene={gene}"


def check_disease_axis(ctx, gene, ct):
    """direction of the condition effect (DGE) must match the disease-axis tertile direction."""
    d = ctx["dge"]
    e = d[(d.gene == gene) & (d.celltype == ct)]
    r = _state(ctx["states"], gene, ct, r"disease axis")
    if r is None or not len(e):
        return "not_testable", "no disease-axis contrast or no DGE row", ""
    want = e.logFC.iloc[0] > 0
    return (_dir_outcome(r.log2FC, r.p_wilcoxon, want), f"axis log2FC {r.log2FC:.2f} (p {r.p_wilcoxon:.3g}); DGE logFC {e.logFC.iloc[0]:.2f}",
            f"cell_state_results.tsv#axis=disease axis;context={ct};gene={gene}")


def check_transitional(ctx, gene, ct):
    s = ctx["states"]
    t = s[(s.gene == gene) & s.axis.str.contains("transitional", case=False) & s.context.astype(str).str.startswith(f"{ct} vs")]
    if not len(t):
        return "not_testable", f"{ct} is not a transitional state of this design", ""
    r = t.sort_values("p_wilcoxon").iloc[0]
    return _dir_outcome(r.log2FC, r.p_wilcoxon, True), f"{r.context}: log2FC {r.log2FC:.2f}, p {r.p_wilcoxon:.3g}", \
        f"cell_state_results.tsv#axis=transitional;context={r.context};gene={gene}"


def _donor_condition(pb_mat: pd.DataFrame, gene: str, cond_of_donor: pd.Series, levels):
    """donor-level log2 CPM of one gene -> (values A, values B)."""
    v = pb_mat[gene]
    a = v[cond_of_donor.reindex(v.index).values == levels[0]]
    b = v[cond_of_donor.reindex(v.index).values == levels[1]]
    return a, b


def condition_replica(ctx, gene, ct, mask=None, layer_pb="pb_counts"):
    """IPF-vs-control replica on donor pseudobulks (log2 CPM, >= 10 nuclei) within a cell type (optionally a mask
    of nuclei): difference of donor means and Mann-Whitney p. Returns (diff, p, n_a, n_b, per-donor values)."""
    obs = ctx["obs"]; C = ctx["cols"]
    m = (obs[C["celltype"]].astype(str).values == ct)
    if mask is not None:
        m &= mask
    keys = np.where(m, obs[C["donor"]].astype(str).values, None)
    M, n = ctx[layer_pb].aggregate(keys, min_cells=10)
    if gene not in M.columns or len(M) < 6:
        return np.nan, np.nan, 0, 0, None
    a, b = _donor_condition(M, gene, ctx["cond_of_donor"], ctx["levels"])
    if len(a) < 3 or len(b) < 3:
        return np.nan, np.nan, len(a), len(b), None
    return a.mean() - b.mean(), stats.mannwhitneyu(a, b).pvalue, len(a), len(b), (a, b)


def check_fine_label(ctx, gene, ct):
    obs = ctx["obs"]; C = ctx["cols"]
    if not C.get("fine_label") or C["fine_label"] not in obs:
        return "not_testable", "no fine annotation column", ""
    sub = obs[obs[C["celltype"]].astype(str) == ct][C["fine_label"]].astype(str)
    if not len(sub):
        return "not_testable", "cell type absent", ""
    top = sub.value_counts().index[0]
    full = condition_replica(ctx, gene, ct)
    fine = condition_replica(ctx, gene, ct, mask=(obs[C["fine_label"]].astype(str).values == top))
    if np.isnan(full[0]) or np.isnan(fine[0]):
        return "inconclusive", f"too few donors within '{top}'", ""
    if not full[1] < ALPHA:      # nothing to persist: a sign change of a null effect is not a failure
        return "inconclusive", f"no condition effect in all {ct} to test (diff {full[0]:.2f}, p {full[1]:.3g}); dominant fine label '{top}'", ""
    same = np.sign(full[0]) == np.sign(fine[0]) and abs(fine[0]) >= 0.5 * abs(full[0])
    out = "pass" if same and fine[1] < ALPHA else ("fail" if not same else "inconclusive")
    return out, (f"all {ct}: diff {full[0]:.2f} (p {full[1]:.3g}); within '{top}' ({(sub == top).mean():.0%} of nuclei): "
                 f"diff {fine[0]:.2f} (p {fine[1]:.3g})"), f"replica on donor pseudobulks#celltype={ct};fine={top}"


def check_ambient_dge(ctx, gene, ct):
    a, b = ctx.get("dge_raw"), ctx["dge"]
    if a is None:
        return "not_testable", "no raw-count DGE to compare", ""
    ra, rb = a[(a.gene == gene) & (a.celltype == ct)], b[(b.gene == gene) & (b.celltype == ct)]
    if not len(ra) or not len(rb):
        return "not_testable", "gene not in both DGE tables", ""
    la, lb, pb_ = ra.logFC.iloc[0], rb.logFC.iloc[0], rb.padj.iloc[0]
    if not (ra.padj.iloc[0] < ALPHA or pb_ < ALPHA):
        return "inconclusive", f"no effect to test: raw padj {ra.padj.iloc[0]:.3g}, decontX padj {pb_:.3g}", ""
    persists = np.sign(la) == np.sign(lb) and abs(lb) >= 0.5 * abs(la)
    out = "pass" if persists and pb_ < ALPHA else ("fail" if not persists else "inconclusive")
    return out, f"raw counts logFC {la:.2f} (padj {ra.padj.iloc[0]:.3g}) -> decontX logFC {lb:.2f} (padj {pb_:.3g})", \
        f"dge raw vs decontX#gene={gene};celltype={ct}"


def check_ambient_celltype(ctx, gene, ct):
    if ctx.get("pb_ambient") is None:
        return "not_testable", "no ambient-corrected layer", ""
    ev = ctx["evidence"]
    if not len(ev[(ev.gene == gene) & (ev.context.astype(str) == ct) & ev.significant.astype(bool)
                  & ev.axis.str.contains("cell type over", case=False)]):
        return "not_testable", f"no cell-type over-representation of {gene} in {ct} to re-test (ambient for condition effects: ambient_dge_persists)", ""
    import orphan_scan as osc   # core library on sys.path
    C = ctx["cols"]; obs = ctx["obs"]
    r = osc.celltype_one_vs_rest(ctx["pb_ambient"], obs[C["celltype"]].values, obs[C["donor"]].values, [gene],
                                 ctx["ctrl"], celltypes=[ct])
    if not len(r):
        return "inconclusive", "too few donors", ""
    r = r.iloc[0]
    out = _dir_outcome(r.log2FC, r.p_wilcoxon, True)
    if out == "pass" and not r.p_empirical < ALPHA:   # as in the core call: beyond the expression-matched controls too
        out = "inconclusive"
    return out, f"decontX counts: log2FC {r.log2FC:.2f} vs rest, p {r.p_wilcoxon:.3g}, empirical p {r.p_empirical:.3g}", \
        f"one-vs-rest on {C.get('ambient_layer', 'decontX')}#celltype={ct};gene={gene}"


def check_lodo(ctx, gene, ct, kind_hint=""):
    """leave-one-donor-out on the condition replica (condition hits) or on the paired one-vs-rest contrast."""
    obs = ctx["obs"]; C = ctx["cols"]
    ev = ctx["evidence"]
    has_cond = len(ev[(ev.gene == gene) & (ev.context.astype(str) == ct) & ev.significant.astype(bool)
                      & ev.axis.str.contains("IPF vs|trend", regex=True)]) > 0
    full = condition_replica(ctx, gene, ct) if has_cond else (np.nan, np.nan, 0, 0, None)
    if full[4] is not None and not np.isnan(full[0]):
        if not full[1] < ALPHA:   # sign flips of a non-significant replica are noise, not donor dependence
            return "inconclusive", f"condition replica not significant (diff {full[0]:.2f}, p {full[1]:.3g}): no effect to test", ""
        a, b = full[4]
        diffs = []
        for d in list(a.index) + list(b.index):
            aa, bb = a.drop(d, errors="ignore"), b.drop(d, errors="ignore")
            diffs.append(aa.mean() - bb.mean())
        flips = int(np.sum(np.sign(diffs) != np.sign(full[0])))
        # share: largest single-donor contribution to the difference of means
        contrib = pd.concat([(a - b.mean()) / len(a), -(b - a.mean()) / len(b)])
        share = float(contrib.abs().max() / contrib.abs().sum())
        ok = flips == 0 and share <= 0.5
        return ("pass" if ok else "fail"), f"condition replica diff {full[0]:.2f}; sign flips on leaving one donor out: {flips}/{len(diffs)}; largest donor share {share:.0%}", \
            f"replica on donor pseudobulks#celltype={ct};gene={gene}"
    # paired one-vs-rest
    import orphan_scan as osc
    ctv = obs[C["celltype"]].astype(str).values; don = obs[C["donor"]].astype(str).values
    A, _ = ctx["pb_counts"].aggregate(np.where(ctv == ct, don, None), min_cells=10)
    B, _ = ctx["pb_counts"].aggregate(np.where(ctv != ct, don, None), min_cells=10)
    d = A.index.intersection(B.index)
    if gene not in A.columns or len(d) < 5:
        return "inconclusive", "too few donors", ""
    D = (A.loc[d, gene] - B.loc[d, gene])
    if not stats.wilcoxon(D).pvalue < ALPHA:
        return "inconclusive", f"no paired one-vs-rest effect to test (mean {D.mean():.2f}, Wilcoxon p {stats.wilcoxon(D).pvalue:.3g})", ""
    lo = [D.drop(x).mean() for x in d]
    flips = int(np.sum(np.sign(lo) != np.sign(D.mean())))
    share = float(D.abs().max() / D.abs().sum()) if D.abs().sum() > 0 else np.nan
    ok = flips == 0 and share <= 0.5
    return ("pass" if ok else "fail"), f"paired one-vs-rest mean {D.mean():.2f}; sign flips {flips}/{len(d)}; largest donor share {share:.0%}", \
        f"paired one-vs-rest#celltype={ct};gene={gene}"


def check_no_condition_home(ctx, gene, ct, max_effect=1.0):
    """Identity predicts no condition effect in the home cell type. Absence of a significant row is not enough: pass
    only if the donor-level replica could have detected a max_effect (log2) difference (MDE at alpha 0.05, power 0.8)
    and the observed difference is below it with p >= ALPHA; fail on a significant condition / trend row."""
    ev = ctx["evidence"]
    e = ev[(ev.gene == gene) & (ev.context.astype(str) == ct) & ev.axis.str.contains("IPF vs|trend", regex=True) & ev.significant.astype(bool)]
    if len(e):
        return "fail", f"{len(e)} significant condition/trend effect(s) in {ct}", f"evidence_long.tsv#gene={gene};context={ct}"
    full = condition_replica(ctx, gene, ct)
    if full[4] is None or np.isnan(full[0]):
        return "inconclusive", f"no significant condition effect in {ct}, but too few donors to rule one out", ""
    a, b = full[4]
    mde = (1.96 + 0.84) * float(np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b)))
    ok = mde <= max_effect and abs(full[0]) < max_effect and full[1] >= ALPHA
    return ("pass" if ok else "inconclusive"), (f"no significant condition effect in {ct}; replica diff {full[0]:.2f} (p {full[1]:.3g}), "
                                                 f"detectable difference {mde:.2f} log2 ({len(a)} vs {len(b)} donors)"), \
        f"replica on donor pseudobulks#celltype={ct};gene={gene}"


def check_coexpression(ctx, gene, theme):
    o = ctx.get("coexp_ora")
    if o is None or not theme:
        return "not_testable", "no co-expression results or no theme named", ""
    r = o[(o.gene == gene) & o.gene_set.str.contains(theme, case=False, regex=False)]
    if not len(r):
        return "fail", f"no partner-set enrichment matching '{theme}'", f"coexpression_ora.tsv#gene={gene}"
    best = r.sort_values("padj").iloc[0]
    return ("pass" if best.padj < ALPHA else "inconclusive"), f"{best.gene_set}: padj {best.padj:.3g}", f"coexpression_ora.tsv#gene={gene};set={best.gene_set}"


def check_yeast(ctx, gene, theme="quiescence_G0_survival"):
    th, gm = ctx.get("pombase_themes"), ctx["gene_map"]
    if th is None:
        return "not_testable", "no PomBase evidence", ""
    yids = gm[gm.dataset_symbol == gene].yeast_systematic_id.unique()
    t = th[th.yeast_systematic_id.isin(yids) & (th.theme == theme)]
    if not len(yids):
        return "not_testable", "no yeast ortholog", ""
    if len(t) and t.n_abnormal.sum() > 0:
        return "pass", f"{', '.join(yids)}: {t.examples.iloc[0]}", f"pombase_phenotype_themes.tsv#gene={','.join(yids)};theme={theme}"
    return "inconclusive", f"{', '.join(yids)}: no abnormal {theme} deletion phenotype recorded", f"pombase_phenotype_themes.tsv#gene={','.join(yids)}"


# --------------------------------------------------------------------------------------------------- joint state model
def joint_state_coefs(E, g0, sen, donor, min_cells=20):
    """Within-donor joint model of quiescence and senescence. E: cells x genes (dense, log-normalised expression of the
    gene and its matched controls, cells of ONE cell type); g0, sen: per-cell G0-arrest and SenMayo scores; donor: per
    cell. For every donor with >= min_cells cells: OLS  expr ~ z(g0) + z(sen)  (scores z-scored within the donor), so
    each coefficient is the association with one programme holding the other fixed. Condition is constant within a
    donor, so it cannot confound. Returns two DataFrames donors x genes: b_g0, b_sen."""
    E = np.asarray(E, float); donor = np.asarray(donor, dtype=object)
    rows_g, rows_s, idx = [], [], []
    for d in pd.unique(donor):
        m = donor == d
        if m.sum() < min_cells:
            continue
        a, b = np.asarray(g0, float)[m], np.asarray(sen, float)[m]
        if a.std() == 0 or b.std() == 0:
            continue
        X = np.column_stack([np.ones(m.sum()), (a - a.mean()) / a.std(), (b - b.mean()) / b.std()])
        beta, *_ = np.linalg.lstsq(X, E[m], rcond=None)
        rows_g.append(beta[1]); rows_s.append(beta[2]); idx.append(d)
    return np.array(rows_g), np.array(rows_s), idx


def joint_state_test(Bmat, gene_pos, ctrl_pos, min_donors=4):
    """Bmat donors x genes of one coefficient. Returns (mean coefficient, Wilcoxon p over donors, empirical p of the
    mean against the matched controls, n donors)."""
    if Bmat.ndim != 2 or Bmat.shape[0] < min_donors:
        return np.nan, np.nan, np.nan, Bmat.shape[0] if Bmat.ndim == 2 else 0
    x = Bmat[:, gene_pos]
    p = stats.wilcoxon(x, zero_method="zsplit").pvalue if np.any(x != 0) else 1.0
    o = x.mean(); c = Bmat[:, ctrl_pos].mean(0) if len(ctrl_pos) else np.array([])
    pe = min(1.0, 2 * min((1 + (c >= o).sum()) / (len(c) + 1), (1 + (c <= o).sum()) / (len(c) + 1))) if len(c) >= 20 else np.nan
    return o, p, pe, Bmat.shape[0]


def check_joint_state(ctx, gene, ct, which="g0"):
    """quiescence vs senescence: the gene's association with one programme holding the other fixed, within donor.
    pass = positive mean coefficient >= JOINT_MIN with Wilcoxon p < alpha AND empirical p < alpha against matched
    controls; fail = negative with |coefficient| >= JOINT_MIN and both p < alpha; a significant coefficient below
    JOINT_MIN is inconclusive (statistically detectable but negligible); else inconclusive."""
    J = ctx.get("joint")
    if J is None:
        return "not_testable", "no state scores / expression for the joint model", ""
    obs = ctx["obs"]; C = ctx["cols"]
    m = obs[C["celltype"]].astype(str).values == ct
    if m.sum() < 60:
        return "not_testable", f"too few nuclei in {ct}", ""
    ctrl = ctx["ctrl"]; cg = ctrl.loc[ctrl.orphan_gene == gene, "control_gene"].tolist()
    genes = [gene] + [g for g in cg if g in J["genes"]]
    if gene not in J["genes"]:
        return "not_testable", "gene not in the expression matrix", ""
    E = J["expr"](genes, m)
    bg, bs, _ = joint_state_coefs(E, J["g0"][m], J["sen"][m], obs[C["donor"]].astype(str).values[m])
    B = bg if which == "g0" else bs
    o, p, pe, n = joint_state_test(B, 0, list(range(1, len(genes))))
    if np.isnan(o):
        return "inconclusive", f"too few donors with >= 20 nuclei in {ct}", ""
    out = "inconclusive"
    if p < ALPHA and pe < ALPHA and abs(o) >= JOINT_MIN:
        out = "pass" if o > 0 else "fail"
    small = " - below the minimum effect size" if p < ALPHA and pe < ALPHA and abs(o) < JOINT_MIN else ""
    lab = "G0-arrest, SenMayo held fixed" if which == "g0" else "SenMayo, G0-arrest held fixed"
    return out, f"{lab}: mean within-donor coefficient {o:+.3f} (minimum {JOINT_MIN}; Wilcoxon p {p:.3g}, empirical p {pe:.3g}, {n} donors){small}", \
        f"joint state model#celltype={ct};gene={gene}"


def run_checks(checks: pd.DataFrame, ctx: dict) -> pd.DataFrame:
    rows = []
    for c in checks.itertuples():
        g, ct, name = c.gene, str(c.context), c.check
        p = c.params if isinstance(getattr(c, "params", None), dict) else {}
        ct = p.get("context", ct)
        try:
            if name == "g0_tertile":
                o = check_state(ctx, g, ct, r"G0 arrest", True, "G0-arrest")
            elif name == "senmayo_tertile":
                o = check_state(ctx, g, ct, r"SenMayo|senescence", True, "SenMayo")
            elif name == "cycle_not_up":
                o = check_cycle_not_up(ctx, g, ct)
            elif name == "disease_axis_tertile":
                o = check_disease_axis(ctx, g, ct)
            elif name == "fine_label_persists":
                o = check_fine_label(ctx, g, ct)
            elif name == "transitional_up":
                o = check_transitional(ctx, g, ct)
            elif name == "ambient_dge_persists":
                o = check_ambient_dge(ctx, g, ct)
            elif name == "ambient_celltype_persists":
                o = check_ambient_celltype(ctx, g, ct)
            elif name == "lodo_stable":
                o = check_lodo(ctx, g, ct)
            elif name == "no_condition_effect_home":
                o = check_no_condition_home(ctx, g, ct)
            elif name == "g0_adjusted":
                o = check_joint_state(ctx, g, ct, "g0")
            elif name == "senmayo_adjusted":
                o = check_joint_state(ctx, g, ct, "sen")
            elif name == "coexpression_theme":
                o = check_coexpression(ctx, g, p.get("theme", ""))
            elif name == "yeast_phenotype":
                o = check_yeast(ctx, g, p.get("theme", "quiescence_G0_survival"))
            else:
                o = ("not_testable", "check not in the vocabulary", "")
        except Exception as e:  # noqa: BLE001 - one failing check must not stop the others
            o = ("not_testable", f"error: {e}", "")
        rows.append(dict(check_id=c.check_id, gene=g, context=ct, check=name, outcome=o[0], value=o[1], evidence=o[2]))
    return pd.DataFrame(rows)
