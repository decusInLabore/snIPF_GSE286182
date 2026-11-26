#!/usr/bin/env python3
"""rare_state_core.py - transferable core of skill sc-HAS1-PLIN2-fib-deep-research.

Can a rare cell state described in a single-cell (whole-cell) reference be found in single-nucleus data?
Functions (numpy / scipy / pandas / statsmodels only; AnnData optional):
  detection_audit()          per-gene detection in the target nuclei, decontX retention, ambient ratio vs likely ambient sources
  select_nucleus_aware()     signature rule: detected >= min_det, retained >= min_ret, ambient ratio <= max_amb, 15-30 genes
  matched_null_scores()      per-nucleus score vs K detection-matched random sets: score, null z, empirical p, BH q
  subcluster_enrichment()    cluster mean vs null of cluster means AND vs the rest (one-sided Wilcoxon); BH per resolution
  consensus_calls()          evidence lines -> n_lines, consensus (all lines)
  decision_gate()            'discrete' | 'programme' | 'not_resolvable' from the consensus / control / score evidence
  programme_labels()         top-decile programme states within the target compartment (overlap -> higher percentile rank)
  ciede2000(), pick_family_colours()   new category colours: family shade, dE00 >= 15 to palette, >= 25 between new colours
CLI:  python rare_state_core.py --demo        (synthetic smoke test, ~10 s)
Project 632 values are in params.yaml and SKILL.md (Project 632 worked example).
"""
import argparse, itertools
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from statsmodels.stats.multitest import multipletests


# ---------------------------------------------------------------- detectability
def detection_audit(X_counts, X_dx, genes, target_mask, ambient_masks, ref_pct=None, det_dx=0.5):
    """X_counts / X_dx: cells x genes raw and decontX counts (sparse); target_mask: bool (e.g. fibroblast nuclei);
    ambient_masks: dict name -> bool mask of candidate ambient sources (macrophages, AT2, ...).
    Returns one row per gene: pct_raw, pct_dx (decontX >= det_dx), retained fraction, ambient ratio, capture ratio vs reference."""
    Xc, Xd = sp.csr_matrix(X_counts), sp.csr_matrix(X_dx)
    def cp10k_mean(X, m):
        lib = np.asarray(X[m].sum(1)).ravel().clip(1)
        return np.asarray((sp.diags(1e4 / lib) @ X[m]).mean(0)).ravel()
    t = np.asarray(target_mask, bool)
    out = pd.DataFrame(index=pd.Index(genes, name="gene"))
    out["pct_raw"] = 100 * np.asarray((Xc[t] > 0).mean(0)).ravel()
    out["pct_dx"] = 100 * np.asarray((Xd[t] >= det_dx).mean(0)).ravel()
    raw_sum, dx_sum = np.asarray(Xc[t].sum(0)).ravel(), np.asarray(Xd[t].sum(0)).ravel()
    out["retained_frac"] = np.where(raw_sum > 0, dx_sum / np.maximum(raw_sum, 1e-9), np.nan)
    tm = cp10k_mean(Xd, t); out["mean_cp10k_target"] = tm
    amb = np.vstack([cp10k_mean(Xd, np.asarray(m, bool)) for m in ambient_masks.values()]) if ambient_masks else np.zeros((1, len(genes)))
    out["ambient_source"] = np.array(list(ambient_masks) or ["none"])[amb.argmax(0)]
    out["ambient_ratio"] = amb.max(0) / np.maximum(tm, 1e-9)
    if ref_pct is not None:
        out["capture_ratio_vs_ref"] = out.pct_dx / pd.Series(ref_pct).reindex(out.index).clip(lower=1e-3)
    return out


def select_nucleus_aware(ref_de, audit, min_det=5.0, min_ret=0.6, max_amb=1.5, n_min=15, n_max=30, support=None):
    """ref_de: DataFrame gene, log2FC (consensus reference genes, one direction); support: optional support-tier genes to fill up to n_min.
    Returns (genes, log) - genes ranked by |log2FC| that pass the nucleus rules."""
    a = audit.reindex(ref_de.gene)
    ok = (a.pct_dx.values >= min_det) & (a.retained_frac.fillna(0).values >= min_ret) & (a.ambient_ratio.values <= max_amb)
    keep = ref_de[ok].reindex(ref_de[ok].log2FC.abs().sort_values(ascending=False).index).gene.tolist()[:n_max]
    filled = []
    if len(keep) < n_min and support is not None:
        s = support[~support.gene.isin(keep)]; sa = audit.reindex(s.gene)
        sok = (sa.pct_dx.values >= min_det) & (sa.retained_frac.fillna(0).values >= min_ret) & (sa.ambient_ratio.values <= max_amb)
        filled = s[sok].gene.tolist()[: n_min - len(keep)]
    return keep + filled, dict(n_reference=len(ref_de), n_pass=int(ok.sum()), n_kept=len(keep), n_support_fill=len(filled))


# ---------------------------------------------------------------- scoring with a matched null
def matched_null_scores(X, genes, pos, neg, det_rate, target_mask, K=1000, n_bins=20, seed=632):
    """X: cells x genes log1p CP10k (sparse); det_rate: per-gene detection rate in the target cells (0-1).
    score = mean(pos) - mean(neg); null: every signature gene replaced by a random gene of the same detection bin (20 quantile bins
    of log10 detection), K sets. Returns DataFrame score, nullz, p (one-sided, (1 + #null >= obs) / (K + 1)), q (BH over target cells)
    and the null matrix (cells x K) for cluster-level tests."""
    X = sp.csr_matrix(X); gidx = {g: i for i, g in enumerate(genes)}; rng = np.random.default_rng(seed)
    det = np.asarray(det_rate, float); cand = np.where(det > 0)[0]
    bins = pd.qcut(np.log10(det[cand]), n_bins, labels=False, duplicates="drop")
    bin_of = np.full(len(genes), -1); bin_of[cand] = bins; members = {b: cand[bins == b] for b in np.unique(bins)}
    excl = np.array([gidx[g] for g in list(pos) + list(neg)])
    def set_matrix(gl):
        rows = []
        for g in gl:
            b = bin_of[gidx[g]]; pool = members[b] if b >= 0 else members[min(members)]
            rows.append(rng.choice(pool[~np.isin(pool, excl)], K))
        r = np.concatenate(rows); c = np.tile(np.arange(K), len(gl))
        return sp.csr_matrix((np.full(len(r), 1.0 / len(gl)), (r, c)), shape=(len(genes), K))
    def vec(gl):
        v = np.zeros(len(genes)); v[[gidx[g] for g in gl]] = 1.0 / len(gl); return v
    o = X @ vec(pos); N = (X @ set_matrix(pos)).toarray()
    if len(neg):
        o = o - X @ vec(neg); N = N - (X @ set_matrix(neg)).toarray()
    p = (1 + (N >= o[:, None]).sum(1)) / (K + 1); z = (o - N.mean(1)) / N.std(1).clip(1e-9)
    t = np.asarray(target_mask, bool); q = np.full(len(o), np.nan); q[t] = multipletests(p[t], method="fdr_bh")[1]
    return pd.DataFrame(dict(score=o, nullz=z, p=p, q=q)), N


def subcluster_enrichment(score, null, labels, q_cut=0.05):
    """score: per-cell observed score (target cells), null: cells x K null scores, labels: cluster per cell.
    Enriched = cluster mean above the null of cluster means (BH q < q_cut) AND higher than the rest (one-sided Wilcoxon, BH q < q_cut, median diff > 0)."""
    score, labels = np.asarray(score), np.asarray(labels).astype(str); rows = []
    for c in np.unique(labels):
        m = labels == c; om, nm = score[m].mean(), null[m].mean(0)
        rows.append(dict(cluster=c, n=int(m.sum()), null_z=(om - nm.mean()) / max(nm.std(), 1e-9), p_null=(1 + (nm >= om).sum()) / (len(nm) + 1),
                         delta_median=np.median(score[m]) - np.median(score[~m]),
                         p_rest=stats.mannwhitneyu(score[m], score[~m], alternative="greater").pvalue if (~m).any() else 1.0))
    d = pd.DataFrame(rows); d["q_null"] = multipletests(d.p_null, method="fdr_bh")[1]; d["q_rest"] = multipletests(d.p_rest, method="fdr_bh")[1]
    d["enriched"] = (d.q_null < q_cut) & (d.q_rest < q_cut) & (d.delta_median > 0)
    return d


# ---------------------------------------------------------------- decision gate
def consensus_calls(lines):
    """lines: dict name -> bool array (c1 subcluster enriched, c2 nucleus q < 0.05, c3 transfer label p >= 0.5)."""
    L = pd.DataFrame(lines); L["n_lines"] = L.sum(1); L["consensus"] = L.n_lines == len(lines); return L


def decision_gate(n_consensus, n_two_lines, n_subjects_consensus, pct_q05, pct_q05_positive_control, marker_pct_detected,
                  min_consensus=30, min_subjects=3, min_marker_pct=1.0, min_control_pct=10.0):
    """Gate used in project 632 (thresholds in params.yaml -> gate):
    discrete       >= min_consensus consensus nuclei from >= min_subjects subjects (then validate: doublets, ambient, marker dot plot);
    programme      no discrete support, but the positive control shows the score has power (>= min_control_pct % nuclei q < 0.05)
                   -> label the top decile of the score within the compartment as a PROGRAMME state (analyst decision);
    not_resolvable otherwise (and always report the defining-marker detection)."""
    if n_consensus >= min_consensus and n_subjects_consensus >= min_subjects and marker_pct_detected >= min_marker_pct:
        return "discrete"
    if pct_q05_positive_control >= min_control_pct:
        return "programme"
    return "not_resolvable"


def programme_labels(nullz, base_labels, target_mask, names, top=0.9):
    """nullz: dict state -> per-cell null z (NaN outside target); names: dict state -> level name.
    Top decile within the target cells; cells in two deciles go to the state with the higher within-target percentile rank (ties: first state)."""
    t = np.asarray(target_mask, bool); lab = pd.Series(np.asarray(base_labels).astype(object))
    Z = pd.DataFrame({k: pd.Series(v)[t].values for k, v in nullz.items()})
    flags = Z.ge(Z.quantile(top)); pr = Z.rank(pct=True)
    idx = np.where(t)[0]; has = flags.any(axis=1).values
    winner = pr[has].where(flags[has], -1.0).idxmax(axis=1)    # higher percentile rank among the flagged states; ties -> first state
    lab.iloc[idx[has]] = [names[w] for w in winner]
    return lab.values, flags.set_index(idx)


# ---------------------------------------------------------------- colours (CIEDE2000)
def _hex2rgb(h): h = h.lstrip("#"); return np.array([int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)])
def _to_hex(r): return "#" + "".join(f"{int(round(x * 255)):02X}" for x in r)
def rgb2lab(rgb):
    rgb = np.atleast_2d(rgb); c = np.where(rgb > 0.04045, ((rgb + 0.055) / 1.055) ** 2.4, rgb / 12.92)
    M = np.array([[0.4124564, 0.3575761, 0.1804375], [0.2126729, 0.7151522, 0.0721750], [0.0193339, 0.1191920, 0.9503041]])
    xyz = c @ M.T / np.array([0.95047, 1.0, 1.08883]); f = np.where(xyz > 216 / 24389, np.cbrt(xyz), (24389 / 27 * xyz + 16) / 116)
    return np.stack([116 * f[:, 1] - 16, 500 * (f[:, 0] - f[:, 1]), 200 * (f[:, 1] - f[:, 2])], 1)
def ciede2000(l1, l2):
    """Sharma et al. 2005; checked against their published test pairs (see _selftest)."""
    l1, l2 = np.broadcast_arrays(np.atleast_2d(l1), np.atleast_2d(l2)); L1, a1, b1 = l1.T; L2, a2, b2 = l2.T
    Cb = (np.hypot(a1, b1) + np.hypot(a2, b2)) / 2; G = 0.5 * (1 - np.sqrt(Cb ** 7 / (Cb ** 7 + 25 ** 7)))
    a1p, a2p = (1 + G) * a1, (1 + G) * a2; C1p, C2p = np.hypot(a1p, b1), np.hypot(a2p, b2)
    h1 = np.degrees(np.arctan2(b1, a1p)) % 360; h2 = np.degrees(np.arctan2(b2, a2p)) % 360
    dL, dC, dh = L2 - L1, C2p - C1p, h2 - h1
    dh = np.where(C1p * C2p == 0, 0, np.where(dh > 180, dh - 360, np.where(dh < -180, dh + 360, dh)))
    dH = 2 * np.sqrt(C1p * C2p) * np.sin(np.radians(dh / 2)); Lb = (L1 + L2) / 2; Cbp = (C1p + C2p) / 2; hs = h1 + h2
    hb = np.where(C1p * C2p == 0, hs, np.where(np.abs(h1 - h2) <= 180, hs / 2, np.where(hs < 360, (hs + 360) / 2, (hs - 360) / 2)))
    T = 1 - 0.17 * np.cos(np.radians(hb - 30)) + 0.24 * np.cos(np.radians(2 * hb)) + 0.32 * np.cos(np.radians(3 * hb + 6)) - 0.20 * np.cos(np.radians(4 * hb - 63))
    RC = 2 * np.sqrt(Cbp ** 7 / (Cbp ** 7 + 25 ** 7)); RT = -np.sin(np.radians(2 * 30 * np.exp(-((hb - 275) / 25) ** 2))) * RC
    SL = 1 + 0.015 * (Lb - 50) ** 2 / np.sqrt(20 + (Lb - 50) ** 2); SC = 1 + 0.045 * Cbp; SH = 1 + 0.015 * Cbp * T
    return np.sqrt((dL / SL) ** 2 + (dC / SC) ** 2 + (dH / SH) ** 2 + RT * (dC / SC) * (dH / SH))
def _selftest():
    for a, b, d in [((50, 2.6772, -79.7751), (50, 0, -82.7485), 2.0425), ((50, 2.5, 0), (73, 25, -18), 27.1492),
                    ((90.9257, -0.5406, -0.9208), (88.6381, -0.8985, -0.7239), 1.5381)]:
        assert abs(ciede2000(np.array(a), np.array(b))[0] - d) < 1e-4


def pick_family_colours(palette, anchors, hue_win, de_palette=15, de_pair=25, L_range=(30, 78), C_min=25, step=5):
    """palette: dict level -> hex (existing colours); anchors: dict new_level -> anchor level (family); hue_win: dict new_level -> degrees.
    Grid search over sRGB (step 5): hue within hue_win of the anchor, L* in L_range, C* >= C_min, dE00 >= de_palette to every palette
    colour; first new level maximises the minimum dE00, every further one does so subject to dE00 >= de_pair to the ones already chosen."""
    _selftest()
    PL = rgb2lab(np.array([_hex2rgb(h) for h in palette.values()]))
    g = np.arange(0, 256, step); GR = np.array(list(itertools.product(g, g, g))) / 255; GL = rgb2lab(GR)
    MIND = np.stack([ciede2000(GL, p[None]) for p in PL], 1).min(1)
    HUE = np.degrees(np.arctan2(GL[:, 2], GL[:, 1])) % 360; CHR = np.hypot(GL[:, 1], GL[:, 2])
    ok = (CHR >= C_min) & (GL[:, 0] >= L_range[0]) & (GL[:, 0] <= L_range[1]) & (MIND >= de_palette)
    chosen = {}
    for lv, anc in anchors.items():
        la = rgb2lab(_hex2rgb(palette[anc]))[0]; h = np.degrees(np.arctan2(la[2], la[1])) % 360
        m = ok & (np.abs((HUE - h + 180) % 360 - 180) <= hue_win[lv])
        for c in chosen.values(): m &= ciede2000(GL, rgb2lab(_hex2rgb(c))[0][None]) >= de_pair
        if not m.any(): raise ValueError(f"no colour for {lv}: widen hue_win or use the Crick-palette fallback")
        i = np.where(m)[0][np.argmax(MIND[m])]; chosen[lv] = _to_hex(GR[i])
    return chosen


# ---------------------------------------------------------------- demo
def demo():
    rng = np.random.default_rng(1); n, G = 3000, 400
    genes = [f"G{i}" for i in range(G)]; det = rng.uniform(0.01, 0.6, G)
    X = sp.csr_matrix((rng.random((n, G)) < det) * rng.gamma(2, 0.5, (n, G)))
    prog = np.zeros(n, bool); prog[:150] = True                       # a real programme in 5 % of cells (positive control)
    Xd = X.toarray(); Xd[np.ix_(prog, range(10))] += 2.0; X = sp.csr_matrix(Xd)
    target = np.ones(n, bool); dr = np.asarray((X > 0).mean(0)).ravel()
    pc, N = matched_null_scores(X, genes, genes[:10], [], dr, target, K=1000)   # K=200 would give min p 0.005: no BH power (gotcha)
    rnd, Nr = matched_null_scores(X, genes, genes[200:212], [], dr, target, K=1000)
    print(f"positive control: {100 * (pc.q < 0.05).mean():.1f} % cells q < 0.05 (true 5 %); random set: {100 * (rnd.q < 0.05).mean():.1f} %")
    lab = np.where(np.arange(n) < 300, "c0", np.where(np.arange(n) < 1500, "c1", "c2"))
    print(subcluster_enrichment(pc.score.values, N, lab)[["cluster", "n", "null_z", "q_null", "enriched"]].to_string(index=False))
    L = consensus_calls(dict(c1=lab == "c0", c2=(pc.q < 0.05).values, c3=prog))
    print("consensus cells:", int(L.consensus.sum()), "| gate:", decision_gate(int(L.consensus.sum()), int((L.n_lines >= 2).sum()), 5,
          100 * (rnd.q < 0.05).mean(), 100 * (pc.q < 0.05).mean(), 5.0))
    labs, flags = programme_labels({"A": pd.Series(pc.nullz.values), "B": pd.Series(rnd.nullz.values)}, np.repeat("Fib", n), target,
                                   {"A": "Aprog_high_Fib", "B": "Bprog_high_Fib"})
    print(pd.Series(labs).value_counts().to_string())
    print(pick_family_colours({"Fib": "#BE32CD", "Adv": "#966AE6", "Mac": "#FF7F00"}, {"Aprog_high_Fib": "Fib", "Bprog_high_Fib": "Adv"},
                              {"Aprog_high_Fib": 10, "Bprog_high_Fib": 20}, step=15))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--demo", action="store_true", help="synthetic smoke test")
    a = ap.parse_args()
    demo() if a.demo else ap.print_help()
