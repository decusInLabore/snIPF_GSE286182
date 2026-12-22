#!/usr/bin/env python3
"""Observation harvest for a gene-list scan: patterns among the scanned genes that the scan did not ask about.

Reads the core result tables of bahler-gene-scan-core (one folder) and, for the co-variation and composition sweeps,
the AnnData object through the core pseudobulk engine. Every observation is a row with a stable id, a kind, the genes,
the context, a strength, a one-sentence statement, a pointer to the evidence (file#filter) and verdict 'pending'
(the analyst later sets keep / explain / dismiss). Nothing here is a conclusion: tier is always 'measured' for the
numbers and the statement only says what was seen.

Kinds
  O1 against_working_hypothesis  gene behaves like a proliferation gene (up in S/G2M, down in the G0-arrest or
                                 SenMayo top tertile) although the lab hypothesis places it in quiescent cells
  O2 paralog_discordance         paralogs of one yeast gene move in opposite directions, or peak in different cell types
  O3 orphan_covariation          scanned genes co-vary as one programme across donors more than matched controls do
  O4 composition_vs_expression   gene marks a cell type whose abundance changes with the condition
  O5 effect_outside_home_type    disease/trend effect in a cell type other than the gene's own enriched cell type
  O6 set_level_shift             the scanned set as a whole moves more (or less) than matched control sets
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

COLS = ["obs_id", "kind", "genes", "context", "strength", "statement", "evidence", "tier", "verdict", "verdict_note"]


def _row(kind, genes, context, strength, statement, evidence):
    return dict(kind=kind, genes=genes if isinstance(genes, str) else ",".join(genes), context=context,
                strength=float(strength), statement=statement, evidence=evidence, tier="measured",
                verdict="pending", verdict_note="")


def against_hypothesis(states: pd.DataFrame) -> list[dict]:
    """O1: significant state calls pointing to proliferation rather than quiescence/senescence."""
    out = []
    s = states[states.significant.astype(bool)]
    rules = [(s.axis.str.startswith("cell cycle") & (s.log2FC > 0), "up in S/G2M nuclei"),
             (s.axis.str.contains("G0", case=False) & (s.log2FC < 0), "down in the G0-arrest top tertile"),
             (s.axis.str.contains("SenMayo|senescen", case=False) & (s.log2FC < 0), "down in the SenMayo top tertile")]
    for m, what in rules:
        for _, r in s[m].iterrows():
            out.append(_row("O1_against_working_hypothesis", r.gene, r.context, abs(r.log2FC),
                            f"{r.gene} is {what} in {r.context} (log2FC {r.log2FC:.2f}, {int(r.n_donors)} donors): the "
                            f"opposite of a quiescence-programme gene.", f"cell_state_results.tsv#axis={r.axis};context={r.context};gene={r.gene}"))
    return out


def paralog_discordance(gene_map: pd.DataFrame, cond: pd.DataFrame, tau: pd.DataFrame | None) -> list[dict]:
    """O2: within a paralog family (>= 2 dataset genes): opposite significant condition effects in one cell type, or
    tissue-specific (tau >= 0.5) members peaking in different cell types."""
    out = []
    fam = gene_map[gene_map.dataset_symbol.fillna("") != ""].groupby("paralog_family").dataset_symbol.apply(lambda s: sorted(set(s)))
    fam = fam[fam.apply(len) >= 2]
    sig = cond[cond.significant.astype(bool)]
    for f, genes in fam.items():
        d = sig[sig.gene.isin(genes)]
        for ct, g in d.groupby("celltype"):
            if (g.logFC > 0).any() and (g.logFC < 0).any():
                up, dn = g[g.logFC > 0].gene.tolist(), g[g.logFC < 0].gene.tolist()
                out.append(_row("O2_paralog_discordance", genes, ct, g.logFC.abs().min(),
                                f"Paralogs of one yeast gene move apart in {ct}: {', '.join(up)} up, {', '.join(dn)} down with the condition.",
                                f"condition table#celltype={ct};genes={','.join(genes)}"))
        if tau is not None and len(tau):
            t = tau[tau.gene.isin(genes) & (tau.tau >= 0.5)]
            if t.top_celltype.nunique() >= 2:
                out.append(_row("O2_paralog_discordance", t.gene.tolist(), "tissue specificity", t.tau.min(),
                                "Specific paralogs of one yeast gene peak in different cell types: " +
                                ", ".join(f"{g} -> {c}" for g, c in zip(t.gene, t.top_celltype)) + " (possible subfunctionalisation).",
                                f"celltype_tau.tsv#genes={','.join(genes)}"))
    return out


def centred_pseudobulk(pb, celltype, donor, min_cells=10, min_keys_per_type=4):
    """log2 CPM per cell type x donor, each gene centred within its cell type, so the remaining covariation is donor /
    disease driven and not cell identity. Returns (matrix keys x genes, cell type of each key)."""
    keys = pd.Series([f"{c}||{d}" for c, d in zip(celltype, donor)])
    M, n = pb.aggregate(keys.values, min_cells=min_cells)
    ct = pd.Series([k.split("||")[0] for k in M.index], index=M.index)
    keep = ct.map(ct.value_counts()) >= min_keys_per_type
    M, ct = M[keep.values], ct[keep.values]
    return M - M.groupby(ct.values).transform("mean"), ct


def orphan_covariation(Mc: pd.DataFrame, orphans, ctrl_tbl: pd.DataFrame, r_cut=0.5, min_module=3, n_null=200, seed=632):
    """O3: modules of scanned genes that co-vary (Pearson r of centred pseudobulk profiles). A module's mean pairwise r
    is compared with modules built by swapping every member for one of its own matched control genes (n_null draws)."""
    rng = np.random.default_rng(seed)
    g = [x for x in orphans if x in Mc.columns and Mc[x].std() > 0]
    if len(g) < min_module:
        return [], pd.DataFrame()
    R = Mc[g].corr().fillna(0)
    D = squareform(np.clip(1 - R.values, 0, 2), checks=False)
    cl = fcluster(linkage(D, "average"), t=1 - r_cut, criterion="distance")
    ctrl = ctrl_tbl[ctrl_tbl.control_gene.isin(Mc.columns)].groupby("orphan_gene").control_gene.apply(list)
    out, mods = [], []
    for k in np.unique(cl):
        mem = [x for x, c in zip(g, cl) if c == k]
        if len(mem) < min_module:
            continue
        sub = R.loc[mem, mem].values
        obs_r = sub[np.triu_indices(len(mem), 1)].mean()
        null = []
        for _ in range(n_null):
            sw = [rng.choice(ctrl[m]) for m in mem if m in ctrl.index and len(ctrl[m])]
            if len(sw) < min_module:
                continue
            rr = Mc[sw].corr().values
            null.append(np.nanmean(rr[np.triu_indices(len(sw), 1)]))
        null = np.asarray(null)
        p = (1 + (null >= obs_r).sum()) / (len(null) + 1) if len(null) else np.nan
        mods.append(dict(module=f"M{k}", n_genes=len(mem), genes=",".join(mem), mean_r=obs_r,
                         null_mean_r=float(np.nanmean(null)) if len(null) else np.nan, p_empirical=p))
        if p < 0.05:
            out.append(_row("O3_orphan_covariation", mem, "all cell types (centred)", obs_r - np.nanmean(null),
                            f"{len(mem)} scanned genes co-vary across donors within cell types (mean r {obs_r:.2f} vs "
                            f"{np.nanmean(null):.2f} for matched-control modules, empirical p {p:.3f}): a shared programme?",
                            f"orphan_modules.tsv#module=M{k}"))
    return out, pd.DataFrame(mods)


def composition_shift(obs: pd.DataFrame, celltype, donor, condition, levels=None):
    """Per cell type: fraction of each donor's nuclei, compared between the two condition levels (Mann-Whitney).
    Returns a table with median fractions, log2 ratio and p (BH)."""
    df = obs[[celltype, donor, condition]].astype(str)
    lv = levels or sorted(df[condition].unique())[:2]
    frac = df.groupby([donor, celltype]).size().unstack(fill_value=0)
    frac = frac.div(frac.sum(1), axis=0)
    cond = df.drop_duplicates(donor).set_index(donor)[condition]
    rows = []
    for ct in frac.columns:
        a, b = frac.loc[cond[cond == lv[0]].index, ct], frac.loc[cond[cond == lv[1]].index, ct]
        p = stats.mannwhitneyu(a, b).pvalue if len(a) >= 3 and len(b) >= 3 else np.nan
        rows.append(dict(celltype=ct, **{f"median_frac_{lv[0]}": a.median(), f"median_frac_{lv[1]}": b.median()},
                         log2_ratio=np.log2((a.median() + 1e-4) / (b.median() + 1e-4)), p=p))
    r = pd.DataFrame(rows)
    r["padj"] = stats.false_discovery_control(r.p.fillna(1)) if len(r) else []
    return r, lv


def composition_vs_expression(ct_res: pd.DataFrame, comp: pd.DataFrame, lv) -> list[dict]:
    """O4: genes over-represented in a cell type whose abundance changes between conditions (padj < 0.05)."""
    out = []
    ch = comp[comp.padj < 0.05].set_index("celltype")
    for _, r in ct_res[ct_res.significant.astype(bool) & (ct_res.log2FC > 0)].iterrows():
        if r.celltype in ch.index:
            c = ch.loc[r.celltype]
            out.append(_row("O4_composition_vs_expression", r.gene, r.celltype, abs(c.log2_ratio),
                            f"{r.gene} marks {r.celltype} (log2FC {r.log2FC:.2f} vs rest), a cell type whose share of nuclei "
                            f"differs between {lv[0]} and {lv[1]} (log2 ratio {c.log2_ratio:.2f}, padj {c.padj:.3g}): any "
                            f"tissue-level change of {r.gene} may be composition.", f"composition_shift.tsv#celltype={r.celltype}"))
    return out


def effect_outside_home(ct_res: pd.DataFrame, cond: pd.DataFrame, trend: pd.DataFrame | None) -> list[dict]:
    """O5: significant condition/trend effect in a cell type the gene is not over-represented in, while it is
    over-represented elsewhere (induced or ectopic expression)."""
    out = []
    home = ct_res[ct_res.significant.astype(bool) & (ct_res.log2FC > 0)].groupby("gene").celltype.apply(set)
    eff = [cond[cond.significant.astype(bool)][["gene", "celltype", "logFC"]].assign(src="condition")]
    if trend is not None and len(trend):
        t = trend[trend.significant.astype(bool)]
        lc = [c for c in t.columns if c.startswith("lfc_")][:1]
        if lc:
            eff.append(t[["gene", "celltype", lc[0]]].rename(columns={lc[0]: "logFC"}).assign(src="trend"))
    e = pd.concat(eff, ignore_index=True)
    for _, r in e.iterrows():
        if r.gene in home.index and r.celltype not in home[r.gene]:
            out.append(_row("O5_effect_outside_home_type", r.gene, r.celltype, abs(r.logFC),
                            f"{r.gene} changes ({r.src}, log2FC {r.logFC:.2f}) in {r.celltype}, not in its own enriched cell "
                            f"type(s) {', '.join(sorted(home[r.gene]))}.", f"{r.src} table#gene={r.gene};celltype={r.celltype}"))
    return out


def set_level(calib: pd.DataFrame, label: str, alpha=0.05) -> list[dict]:
    """O6: cell types where the scanned set responds more or less than matched control sets."""
    out = []
    pcol = "fdr_frac" if "fdr_frac" in calib.columns else "p_frac"
    for _, r in calib[calib[pcol] < alpha].iterrows():
        ctx = r.get("context", r.get("celltype", ""))
        fo, fc = r.get("frac_sig_orphans", np.nan), r.get("frac_sig_controls_mean", np.nan)
        out.append(_row("O6_set_level_shift", "set", ctx, abs(fo - fc),
                        f"In {ctx}, {fo:.1%} of the scanned genes respond to {label} vs {fc:.1%} of matched control sets "
                        f"({pcol} {r[pcol]:.3g}).", f"{label} set calibration#context={ctx}"))
    return out


def assemble(rows: list[dict], out_tsv: Path | None = None) -> pd.DataFrame:
    df = pd.DataFrame(rows)
    if not len(df):
        return pd.DataFrame(columns=COLS)
    df = df.sort_values(["kind", "strength"], ascending=[True, False]).reset_index(drop=True)
    df.insert(0, "obs_id", [f"OBS{i + 1:03d}" for i in range(len(df))])
    df = df[COLS]
    if out_tsv is not None:
        prev = Path(out_tsv)
        if prev.exists():   # keep analyst verdicts across re-runs (matched on kind + genes + context)
            old = pd.read_csv(prev, sep="\t", dtype=str, keep_default_na=False)
            key = ["kind", "genes", "context"]
            v = old[old.verdict != "pending"].set_index(key)[["verdict", "verdict_note"]]
            if len(v):
                idx = df.set_index(key).index
                hit = idx.isin(v.index)
                df.loc[hit, ["verdict", "verdict_note"]] = v.reindex(idx[hit]).values
        df.to_csv(out_tsv, sep="\t", index=False)
    return df
