"""08_discovery: discriminating check H01.b (doublets) vs H01.a (ambient), analyst approved 2026-12-21.

READ-ONLY: no nucleus is removed and no sample is altered; the object is only read. Doublets called by scDblFinder were
already removed upstream (book 01), so this asks whether residual doublet-like nuclei carry the shared signal.

For each nucleus in a NON-producer cell type: fraction of raw UMIs (layer 'counts') from each shared gene class
(collagen, airway-secretory, immunoglobulin, mitochondrial). Predictions:
  ambient (H01.a) -> broad low-level shift in IPF, weak relation to scDblFinder score, increase not concentrated
                     in the top nuclei, related to decontX_contamination;
  doublets (H01.b) -> a minority of nuclei with high fractions, high scDblFinder score and high UMI counts, carrying
                     most of the IPF excess.
Writes workdir/08_discovery/doublet_check only.
"""
import json
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad
from scipy import stats

PROJ = Path("/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182")
OUT = PROJ / "workdir/08_discovery/doublet_check"; OUT.mkdir(parents=True, exist_ok=True)
CLASSES = {"collagen": ["COL1A1", "COL1A2", "COL3A1"],
           "airway_secretory": ["SCGB3A1", "BPIFB1", "MUC5B"],
           "immunoglobulin": ["IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGLC2"],
           "mitochondrial": None}                      # all MT- genes
# airway-secretory genes: average expression is itself inflated by ambient RNA, so the data-driven rule marks almost every
# type as a producer; producers are fixed to the airway epithelial types (assumption, stated in the report)
SECRETORY_PRODUCERS = ["Secretory", "SecretorySFTPB", "Serous", "Mucosal", "Basal", "Ciliated", "Deuterosome", "AlvIntermediate", "AberrantBasaloid"]
CONTRACT = set(pd.read_csv(PROJ / "workdir/08_discovery/discovery/input/contrasts.tsv", sep="\t", usecols=["group"]).group)

a = ad.read_h5ad(PROJ / "data/anndata/SNIPF632_geosketch.h5ad")
obs = a.obs[["clusterName", "sample_group", "meta_Subject", "sampleName", "scDblFinder_score", "decontX_contamination"]].copy()
obs["clusterName"] = obs.clusterName.astype(str)
X = a.layers["counts"].tocsc()
tot = np.asarray(X.sum(1)).ravel(); obs["n_umi"] = tot
avg = pd.read_csv(PROJ / "workdir/analysis/average_expression_clusterName_geosketch.csv", index_col=0)

res, shape_rows, prod_rows = [], [], []
for cls, genes in CLASSES.items():
    genes = [g for g in a.var_names if g.startswith("MT-")] if genes is None else [g for g in genes if g in a.var_names]
    idx = [a.var_names.get_loc(g) for g in genes]
    frac = np.asarray(X[:, idx].sum(1)).ravel() / np.maximum(tot, 1)
    col = f"frac_{cls}"; obs[col] = frac
    # producers: cell types with mean expression >= 25 % of the maximum for any gene of the class
    sub = avg.loc[[g for g in genes if g in avg.index]]
    producers = [] if cls == "mitochondrial" else SECRETORY_PRODUCERS if cls == "airway_secretory" else sorted(set(sub.columns[(sub.div(sub.max(axis=1), axis=0) >= 0.25).any(axis=0)]))  # MT: no producer type
    prod_rows.append({"class": cls, "n_genes": len(genes), "producer_celltypes": ",".join(producers)})
    np_ = obs[obs.clusterName.isin(CONTRACT - set(producers))]
    for ct, d in np_.groupby("clusterName"):
        for grp, e in d.groupby("sample_group", observed=True):
            if len(e) < 30:
                continue
            res.append({"class": cls, "celltype": ct, "group": grp, "nuclei": len(e),
                        "median_frac": e[col].median(), "mean_frac": e[col].mean(),
                        "pct_nuclei_with_any": 100 * (e[col] > 0).mean(),
                        "rho_vs_scDblFinder": stats.spearmanr(e[col], e.scDblFinder_score, nan_policy="omit")[0],
                        "rho_vs_n_umi": stats.spearmanr(e[col], e.n_umi)[0],
                        "rho_vs_decontX_contam": stats.spearmanr(e[col], e.decontX_contamination, nan_policy="omit")[0]})
        # where does the IPF excess sit? share of the IPF-Control difference in mean carried by the top 5 % nuclei
        ipf, ctl = d[d.sample_group == "IPF"][col], d[d.sample_group == "Control"][col]
        if len(ipf) >= 30 and len(ctl) >= 30 and ipf.mean() > ctl.mean():
            q95 = ipf.quantile(0.95)
            capped = ipf.clip(upper=q95)                          # IPF mean if the top 5 % were no higher than the 95th pct
            excess = ipf.mean() - ctl.mean()
            top = d[(d.sample_group == "IPF") & (d[col] >= q95)]
            rest = d[(d.sample_group == "IPF") & (d[col] < q95)]
            shape_rows.append({"class": cls, "celltype": ct, "ipf_mean": ipf.mean(), "ctl_mean": ctl.mean(),
                               "share_of_excess_in_top5pct": round((ipf.mean() - capped.mean()) / excess, 3),
                               "pct_any_ipf": round(100 * (ipf > 0).mean(), 1), "pct_any_ctl": round(100 * (ctl > 0).mean(), 1),
                               "top5_median_scDbl": round(top.scDblFinder_score.median(), 3),
                               "rest_median_scDbl": round(rest.scDblFinder_score.median(), 3),
                               "top5_median_umi": int(top.n_umi.median()), "rest_median_umi": int(rest.n_umi.median()),
                               "mannwhitney_p_ipf_vs_ctl": stats.mannwhitneyu(ipf, ctl).pvalue})

r = pd.DataFrame(res); s = pd.DataFrame(shape_rows); pr = pd.DataFrame(prod_rows)
r.to_csv(OUT / "nonproducer_fraction_by_celltype_group.csv", index=False)
s.to_csv(OUT / "ipf_excess_concentration.csv", index=False)
pr.to_csv(OUT / "producer_celltypes.csv", index=False)
obs[[c for c in obs.columns if c.startswith("frac_")] + ["clusterName", "sample_group", "meta_Subject", "scDblFinder_score",
     "decontX_contamination", "n_umi"]].to_csv(OUT / "per_nucleus_fractions.csv.gz")

# per-core level: does the non-producer fraction follow core contamination (ambient) more than core doublet score?
core = []
for cls in CLASSES:
    prods = set(filter(None, str(pr.loc[pr["class"] == cls, "producer_celltypes"].iloc[0]).replace("nan", "").split(",")))
    d = obs[obs.clusterName.isin(CONTRACT - prods)].groupby("sampleName", observed=True).agg(
        frac=(f"frac_{cls}", "mean"), dbl=("scDblFinder_score", "mean"), contam=("decontX_contamination", "mean"),
        grp=("sample_group", "first"))
    core.append({"class": cls, "cores": len(d), "rho_core_frac_vs_mean_scDbl": stats.spearmanr(d.frac, d.dbl)[0],
                 "rho_core_frac_vs_mean_contam": stats.spearmanr(d.frac, d.contam)[0]})
pd.DataFrame(core).to_csv(OUT / "core_level_correlations.csv", index=False)

summ = {"nuclei": int(a.n_obs), "removed": 0,
        "median_share_of_excess_in_top5pct": s.groupby("class").share_of_excess_in_top5pct.median().round(3).to_dict(),
        "median_rho_vs_scDblFinder": r.groupby("class").rho_vs_scDblFinder.median().round(3).to_dict(),
        "median_rho_vs_decontX_contam": r.groupby("class").rho_vs_decontX_contam.median().round(3).to_dict(),
        "core_level": pd.DataFrame(core).round(3).to_dict("records")}
(OUT / "summary.json").write_text(json.dumps(summ, indent=2)); print(json.dumps(summ, indent=2))
