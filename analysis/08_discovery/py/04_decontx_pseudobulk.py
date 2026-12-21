"""08_discovery: discriminating check for H01.a / H04.a (analyst approved 2026-12-21).

Patient-level pseudobulk IPF vs Control per cell type, run twice with identical code on the geosketch object:
layer 'counts' (reproduces book 03_dge_analysis, sanity check) and layer 'decontX_counts' (rounded to integers;
DecontX per core, background = NULL). Then compares the shared genes of observation O2 in their producer vs
non-producer cell types. Reads SNIPF632_geosketch.h5ad read-only; writes workdir/08_discovery/decontx_check only.
"""
import json, os, subprocess
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, fast_matrix_market as fmm

PROJ = Path("/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182")
MOD = PROJ / "scripts/snIPF_GSE286182/analysis"
OUT = PROJ / "workdir/08_discovery/decontx_check"
WRK = PROJ / "workdir/08_discovery/discovery/work"
REF03 = PROJ / "workdir/03_dge_analysis/geosketch/dge_results_long.csv"
PADJ, LFC = 0.05, 0.5

adata = ad.read_h5ad(PROJ / "data/anndata/SNIPF632_geosketch.h5ad")
obs = adata.obs
cts = sorted(obs.clusterName.astype(str).unique())
contr = pd.DataFrame([dict(contrast=f"DGE_{c}_IPF_vs_{c}_Control", group_a=f"{c}|IPF", group_b=f"{c}|Control") for c in cts])
key = obs.clusterName.astype(str) + "|" + obs.sample_group.astype(str) + "||" + obs.meta_Subject.astype(str)
groups = key.groupby(key.values).indices
meta = {"n_nuclei": int(adata.n_obs), "n_genes": int(adata.n_vars)}

for layer in ("counts", "decontX_counts"):
    d = OUT / layer; (d / "pb").mkdir(parents=True, exist_ok=True)
    X = adata.layers[layer].tocsr()
    rows, mats = [], []
    for k, idx in groups.items():
        grp, s = k.split("||")
        rows.append(dict(pb_id=k, group=grp, unit=s, n_cells=len(idx)))
        mats.append(sp.csr_matrix(X[idx].sum(0)))
    P = sp.vstack(mats).tocsr()
    meta[f"{layer}_total_umi"] = float(P.sum())
    meta[f"{layer}_integer"] = bool(np.allclose(P.data, np.round(P.data)))
    P.data = np.round(P.data)                       # decontX counts are fractional; glmGamPoi on rounded counts
    fmm.mmwrite(str(d / "pb/counts.mtx"), P.T.tocoo())
    pd.DataFrame(rows).to_csv(d / "pb/coldata.csv", index=False)
    pd.Series(adata.var_names).to_csv(d / "pb/genes.txt", index=False, header=False)
    contr.to_csv(d / "contrasts.csv", index=False)
    subprocess.run(["Rscript", str(MOD / "08_discovery/R/04_glmgampoi_patient.R"), str(d)], check=True)
meta["umi_removed_by_decontX"] = round(1 - meta["decontX_counts_total_umi"] / meta["counts_total_umi"], 4)

# ---- comparison --------------------------------------------------------------------------------------------------
def load(layer):
    r = pd.read_csv(OUT / layer / "dge_results_long.csv")
    r["celltype"] = r.contrast.str.replace(r"^DGE_(.*)_IPF_vs_.*$", r"\1", regex=True)
    return r[["celltype", "gene", "logFC", "padj"]]
raw, dcx = load("counts"), load("decontX_counts")

# sanity: the 'counts' run must reproduce book 03
r03 = pd.read_csv(REF03, usecols=["gene", "logFC", "contrast"])
r03["celltype"] = r03.contrast.str.replace(r"^DGE_(.*)_IPF_vs_.*$", r"\1", regex=True)
chk = raw.merge(r03, on=["celltype", "gene"], suffixes=("", "_03"))
meta["sanity_counts_vs_book03_max_abs_dlogFC"] = float((chk.logFC - chk.logFC_03).abs().max())

m = raw.merge(dcx, on=["celltype", "gene"], how="outer", suffixes=("_raw", "_dcx"))
m["sig_raw"] = (m.padj_raw < PADJ) & (m.logFC_raw.abs() >= LFC)
m["sig_dcx"] = (m.padj_dcx < PADJ) & (m.logFC_dcx.abs() >= LFC)
# restrict to the 16 contract cell types for comparability with the discovery chapters
contract_ct = set(pd.read_csv(PROJ / "workdir/08_discovery/discovery/input/contrasts.tsv", sep="\t", usecols=["group"]).group)
m = m[m.celltype.isin(contract_ct)]
m.to_csv(OUT / "dge_raw_vs_decontx_long.csv", index=False)

per_ct = m.groupby("celltype").agg(sig_raw=("sig_raw", "sum"), sig_dcx=("sig_dcx", "sum"),
                                   both=("sig_raw", lambda s: int((s & m.loc[s.index, "sig_dcx"]).sum()))).reset_index()
rho = m.dropna(subset=["logFC_raw", "logFC_dcx"]).groupby("celltype").apply(
    lambda d: d.logFC_raw.corr(d.logFC_dcx, method="spearman")).rename("spearman_logFC").reset_index()
per_ct = per_ct.merge(rho, on="celltype")
per_ct.to_csv(OUT / "per_celltype_raw_vs_decontx.csv", index=False)

# producer type of each shared gene = cell type with the highest mean expression (book 01 average expression)
avg = pd.read_csv(PROJ / "workdir/analysis/average_expression_clusterName_geosketch.csv", index_col=0)
o2 = pd.read_csv(WRK / "obs2_recurrent_genes.tsv", sep="\t")
shared = o2[o2.n_celltypes >= 8].symbol.tolist()
rows = []
for g in shared:
    prod = avg.loc[g].idxmax() if g in avg.index else None
    d = m[m.gene == g]
    nonp = d[d.celltype != prod]
    rows.append({"gene": g, "producer": prod, "producer_in_contract": prod in contract_ct,
                 "n_sig_raw": int(d.sig_raw.sum()), "n_sig_dcx": int(d.sig_dcx.sum()),
                 "nonproducer_median_logFC_raw": round(nonp.logFC_raw.median(), 3),
                 "nonproducer_median_logFC_dcx": round(nonp.logFC_dcx.median(), 3),
                 "nonproducer_sig_raw": int(nonp.sig_raw.sum()), "nonproducer_sig_dcx": int(nonp.sig_dcx.sum()),
                 "producer_logFC_raw": round(d[d.celltype == prod].logFC_raw.mean(), 3) if prod in contract_ct else np.nan,
                 "producer_logFC_dcx": round(d[d.celltype == prod].logFC_dcx.mean(), 3) if prod in contract_ct else np.nan})
sg = pd.DataFrame(rows)
sg.to_csv(OUT / "shared_genes_raw_vs_decontx.csv", index=False)
meta.update({"shared_genes": len(sg),
             "nonproducer_sig_raw_total": int(sg.nonproducer_sig_raw.sum()),
             "nonproducer_sig_dcx_total": int(sg.nonproducer_sig_dcx.sum()),
             "sig_raw_total": int(per_ct.sig_raw.sum()), "sig_dcx_total": int(per_ct.sig_dcx.sum())})
(OUT / "summary.json").write_text(json.dumps(meta, indent=2)); print(json.dumps(meta, indent=2))
