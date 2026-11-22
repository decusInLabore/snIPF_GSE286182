"""proportions.py - python half of sc-cell-proportion-analysis (self-contained).

    import proportions as pr
    P = pr.load_params("design.yaml", "da_proportions")
    obs = pr.read_obs(h5ad_path)                         # obs only (backed read)
    smp, counts, props, long_csv = pr.count_tables(obs, P, out_dir)
    # R: source("proportions.R"); run_sccomp(long_csv, out_dir, ...); run_propeller(long_csv, out_dir, ...)
    eff, ref = pr.run_sccoda(counts, smp, P, out_dir)
    t = pr.combine(out_dir, counts, props, smp, P)       # calls + concordance
"""
import os
from pathlib import Path
import numpy as np
import pandas as pd


def load_params(path, section):
    import yaml
    return yaml.safe_load(Path(path).read_text())[section]


def resolve_object_mode(cfg_flag=True, chapter_flag=None, env_var="SC_USE_GEOSKETCH"):
    if chapter_flag is False:
        return False
    env = os.environ.get(env_var, "")
    return env == "1" if env in ("0", "1") else bool(cfg_flag if chapter_flag is None else chapter_flag)


def patch_pertpy_statsmodels():
    """pertpy 0.10 imports multipletests from statsmodels.sandbox.stats.multicomp (removed in statsmodels 0.15).
    Call before `import pertpy` - re-exports the function there; no package changes."""
    import statsmodels.sandbox.stats.multicomp as mc
    from statsmodels.stats.multitest import multipletests
    if not hasattr(mc, "multipletests"):
        mc.multipletests = multipletests


def read_obs(h5ad):
    import anndata as ad
    a = ad.read_h5ad(h5ad, backed="r"); o = a.obs.copy(); a.file.close(); return o


def count_tables(obs, P, out_dir):
    """sample table, cells per sample x cell type, proportions, long CSV (sample, cell_group, abundance, group, <covariates>)"""
    out = Path(out_dir); out.mkdir(parents=True, exist_ok=True)
    S, C, F, cov = P["sample"], P["celltype"], P["factor"], list(P.get("covariates") or [])
    o = obs.copy(); o[S] = o[S].astype(str); o[C] = o[C].astype(str)
    agg = {"group": (F, "first"), "cells": (C, "size")}; agg.update({c: (c, "first") for c in cov})
    smp = o.groupby(S, observed=True).agg(**agg).reset_index()
    for c in ["group"] + cov: smp[c] = smp[c].astype(str)
    smp = smp[smp.group.isin([P["numerator"], P["denominator"]])].sort_values(["group"] + cov + [S]).reset_index(drop=True)
    clusters = list(o[C].value_counts().index)
    counts = pd.crosstab(o[S], o[C]).reindex(index=smp[S], columns=clusters, fill_value=0)
    props = counts.div(counts.sum(1), axis=0)
    long = counts.rename_axis("sample").reset_index().melt(id_vars="sample", var_name="cell_group", value_name="abundance")
    long = long.merge(smp.rename(columns={S: "sample"})[["sample", "group"] + cov], on="sample")
    long_csv = str(out / "counts_long.csv"); long.to_csv(long_csv, index=False)
    return smp, counts, props, long_csv


def run_sccoda(counts, smp, P, out_dir):
    """scCODA (pertpy) with automatic reference; formula C(group, Treatment(den)) [+ C(cov)]"""
    patch_pertpy_statsmodels()
    import anndata as ad, pertpy as pt
    S, cov = P["sample"], list(P.get("covariates") or [])
    sa = ad.AnnData(X=counts.astype("float64").values, obs=smp.set_index(S).loc[counts.index, ["group"] + cov].astype(str),
                    var=pd.DataFrame(index=counts.columns.astype(str)))
    m = pt.tl.Sccoda(); md = m.load(sa, type="sample_level")
    form = f"C(group, Treatment('{P['denominator']}'))" + "".join(f" + C({c})" for c in cov)
    md = m.prepare(md, formula=form, reference_cell_type="automatic", modality_key="coda")
    m.run_nuts(md, modality_key="coda", num_samples=P["sccoda_samples"], num_warmup=P["sccoda_warmup"], rng_key=P["seed"])
    m.set_fdr(md, est_fdr=P["sccoda_fdr"], modality_key="coda")
    keys = [k for k in md["coda"].varm.keys() if k.startswith("effect_df_") and "group" in k]
    assert len(keys) == 1, keys
    eff = pd.DataFrame(md["coda"].varm[keys[0]]).copy(); eff.index = list(md["coda"].var_names); eff = eff.rename_axis("cell_group").reset_index()
    ref = md["coda"].uns["scCODA_params"]["reference_cell_type"]
    eff["reference_cell_type"] = ref; eff["credible"] = eff["Final Parameter"] != 0
    eff.to_csv(Path(out_dir) / "sccoda_results.csv", index=False)
    return eff, ref


def combine(out_dir, counts, props, smp, P):
    """merge sccomp / propeller / scCODA results; Up / Down / NS calls and concordance (>= 2 methods)"""
    out = Path(out_dir); S, NUM, DEN, FDR = P["sample"], P["numerator"], P["denominator"], P["fdr"]
    cl = list(counts.columns)
    sc = pd.read_csv(out / "sccomp_results.csv").set_index("cell_group").reindex(cl)
    pr = pd.read_csv(out / "propeller_results.csv").set_index("cell_group").reindex(cl)
    co = pd.read_csv(out / "sccoda_results.csv").set_index("cell_group").reindex(cl)
    mN, mD = props.loc[smp.loc[smp.group == NUM, S]].mean(), props.loc[smp.loc[smp.group == DEN, S]].mean()
    t = pd.DataFrame({"cell_type": cl, f"mean_pct_{NUM}": 100 * mN.values, f"mean_pct_{DEN}": 100 * mD.values})
    t["log2_ratio_of_means"] = np.log2((mN.values + 1e-6) / (mD.values + 1e-6))
    for c in ["c_effect", "c_lower", "c_upper", "c_FDR", "v_effect", "v_lower", "v_upper", "v_FDR"]:
        if c in sc: t[f"sccomp_{c}"] = sc[c].values
    t["propeller_PropRatio"], t["propeller_t"], t["propeller_P"], t["propeller_FDR"] = pr.PropRatio.values, pr.Tstatistic.values, pr["P.Value"].values, pr.FDR.values
    ref = co.reference_cell_type.dropna().iloc[0]
    t["sccoda_log2FC"], t["sccoda_inclusion_prob"] = co["log2-fold change"].values, co["Inclusion probability"].values
    t["sccoda_credible"], t["sccoda_reference"] = co.credible.fillna(False).values.astype(bool), [x == ref for x in cl]
    call = lambda e, s: np.where(s, np.where(e > 0, "Up", "Down"), "NS")
    t["sccomp_composition"] = call(t.sccomp_c_effect, t.sccomp_c_FDR < FDR); t["sccomp_variability"] = call(t.sccomp_v_effect, t.sccomp_v_FDR < FDR)
    t["propeller_call"] = call(t.propeller_t, t.propeller_FDR < FDR)
    t["sccoda_call"] = np.where(t.sccoda_reference, "reference", call(t.sccoda_log2FC, t.sccoda_credible))
    c3 = t[["sccomp_composition", "propeller_call", "sccoda_call"]]; t["n_methods_Up"], t["n_methods_Down"] = (c3 == "Up").sum(1), (c3 == "Down").sum(1)
    t["concordance"] = np.select([(t.n_methods_Up >= 2) & (t.n_methods_Down == 0), (t.n_methods_Down >= 2) & (t.n_methods_Up == 0),
                                  (t.n_methods_Up > 0) & (t.n_methods_Down > 0), (t.n_methods_Up + t.n_methods_Down) == 1],
                                 ["Up (>=2 methods)", "Down (>=2 methods)", "conflicting", "1 method"], "NS")
    t.attrs["propeller_sign_agreement"] = float(np.mean(np.sign(t.propeller_t) == np.sign(t.log2_ratio_of_means)))
    t.to_csv(out / "da_proportions_results.csv", index=False); return t
