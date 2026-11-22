"""pseudobulk_dge.py - python half of the sc-pseudobulk-dge-glmgampoi recipe (self-contained; no project imports).

    from pseudobulk_dge import *
    P = load_params("design.yaml", "dge")
    ctr = build_contrasts(adata.obs, P)
    make_pseudobulk(adata, ctr, P, out_dir)            # -> out_dir/pb/{counts.mtx, genes.txt, coldata.csv}, contrasts.csv
    # R: Rscript glmgampoi_contrasts.R out_dir <min_cells> <min_samples> <covariate_col|NONE> <min_gene_count> <workers>
    res = annotate_results(out_dir, P)                 # -> dge_results_long_annotated.csv
    wide_table(res, out_dir); ora(res, P["gene_set_files"], out_dir, **P["ora"]); fig_v, fig_m = volcano_ma(res, contrast)
"""
import os
from pathlib import Path
import numpy as np
import pandas as pd


def load_params(path, section):
    """read one section of a YAML design / config file"""
    import yaml
    return yaml.safe_load(Path(path).read_text())[section]


def resolve_object_mode(cfg_flag=True, chapter_flag=None, env_var="SC_USE_GEOSKETCH"):
    """Central geosketch / full switch. chapter_flag False (pre-processing) always wins; else env var (0/1) > config flag."""
    if chapter_flag is False:
        return False
    env = os.environ.get(env_var, "")
    if env in ("0", "1"):
        return env == "1"
    return bool(cfg_flag if chapter_flag is None else chapter_flag)


def build_contrasts(obs, P):
    """one contrast per cell type (numerator vs denominator) + P['extra_contrasts']"""
    ct, num, den = P["celltype_col"], P["numerator"], P["denominator"]
    cov = P.get("covariate_col")
    rows = [dict(contrast=f"DGE_{c}_{num}_vs_{c}_{den}", celltype_col=ct, group_a=f"{c}|{num}", group_b=f"{c}|{den}",
                 design=f"~ group{' + ' + cov if cov else ''}", paired=False)
            for c in sorted(obs[ct].dropna().astype(str).unique())]
    for e in P.get("extra_contrasts") or []:
        rows.append(dict(contrast=f"DGE_{e['name']}", celltype_col=e["celltype_col"], group_a=e["group_a"], group_b=e["group_b"],
                         design="~ sample + group" if e.get("paired") else f"~ group{' + ' + cov if cov else ''}",
                         paired=bool(e.get("paired"))))
    return pd.DataFrame(rows)


def check_mode(P):
    """mode must be set explicitly after asking the analyst (step 0) - no silent default"""
    m = P.get("mode")
    if m not in ("pseudobulk", "pseudoreplicate"):
        raise ValueError("dge.mode not set: ask the analyst whether the DGE runs in 'pseudobulk' or 'pseudoreplicate' mode "
                         "(SKILL.md step 0) and record the answer in the config")
    return m


def assign_pseudoreplicates(obs, P):
    """pseudoreplicate mode: split the cells of every sample x condition at random into n_pseudoreplicates subsets.
    Returns a Series '<sample>_pr<k>' (the replicate id used for pseudobulking); the biological sample is kept separately."""
    s_col, c_col, k = P["sample_col"], P["condition_col"], int(P.get("n_pseudoreplicates", 3))
    rng = np.random.default_rng(int(P.get("pseudoreplicate_seed", 42)))
    pr = pd.Series(index=obs.index, dtype=object)
    for _, idx in obs.groupby([s_col, c_col], observed=True).indices.items():
        lab = np.resize(np.arange(1, k + 1), len(idx)); rng.shuffle(lab)
        pr.iloc[idx] = obs[s_col].iloc[idx].astype(str).values + "_pr" + lab.astype(str)
    return pr


def make_pseudobulk(adata, contrasts, P, out_dir):
    """sum raw counts per (cell-type column, cell type | condition, replicate); write genes x pseudobulk Matrix Market.
    replicate = biological sample (pseudobulk mode) or random pseudoreplicate within sample (pseudoreplicate mode)"""
    import scipy.sparse as sp
    mode = check_mode(P)
    out = Path(out_dir); (out / "pb").mkdir(parents=True, exist_ok=True)
    obs, X = adata.obs.copy(), adata.layers[P["counts_layer"]]
    c_col, cov = P["condition_col"], P.get("covariate_col")
    obs["_bio_sample"] = obs[P["sample_col"]].astype(str)
    obs["_replicate"] = assign_pseudoreplicates(obs, P) if mode == "pseudoreplicate" else obs["_bio_sample"]
    s_col = "_replicate"
    rows, mats = [], []
    for col in contrasts.celltype_col.unique():
        o = obs[obs[col].notna()]
        key = o[col].astype(str) + "|" + o[c_col].astype(str) + "||" + o[s_col].astype(str)
        for k, idx in key.groupby(key.values).indices.items():
            cells = adata.obs_names.get_indexer(o.index[idx]); grp, s = k.split("||")
            r = dict(pb_id=f"{col}::{k}", celltype_col=col, group=grp, condition=grp.split("|")[1], sample=s,
                     bio_sample=str(o["_bio_sample"].iloc[idx[0]]), n_cells=len(cells), mode=mode)
            if cov: r["covariate"] = str(o[cov].iloc[idx[0]])
            rows.append(r); mats.append(sp.csr_matrix(X[cells].sum(0)))
    pbm = pd.DataFrame(rows); M = sp.vstack(mats).tocsr()
    assert np.allclose(M.data[:10000], np.round(M.data[:10000])), "counts_layer must hold integer counts"
    try:
        import fast_matrix_market as fmm; fmm.mmwrite(str(out / "pb" / "counts.mtx"), M.T.tocoo())
    except ImportError:
        import scipy.io; scipy.io.mmwrite(str(out / "pb" / "counts.mtx"), M.T.tocoo())
    pbm.to_csv(out / "pb" / "coldata.csv", index=False)
    pd.Series(adata.var_names).to_csv(out / "pb" / "genes.txt", index=False, header=False)
    contrasts.to_csv(out / "contrasts.csv", index=False)
    return pbm


def annotate_results(out_dir, P):
    """rename glmGamPoi columns, apply the significance rule (2SD or fixed |logFC|), write the annotated long table"""
    out = Path(out_dir); f = out / "dge_results_long.csv"
    res = pd.read_csv(f) if f.exists() else pd.DataFrame(columns=["name", "pval", "adj_pval", "f_statistic", "df1", "df2", "lfc", "baseMean", "contrast"])
    res = res.rename(columns={"name": "gene", "lfc": "logFC", "adj_pval": "padj"})
    rule = P.get("lfc_rule", "2SD")
    cut = res.groupby("contrast").logFC.transform(lambda x: 2 * x.std()) if str(rule).upper() == "2SD" else pd.Series(float(rule), index=res.index)
    res["lfc_cut"] = cut; a = float(P.get("padj", 0.05))
    res["DGE_Status"] = np.where((res.padj < a) & (res.logFC > cut), "Up", np.where((res.padj < a) & (res.logFC < -cut), "Down", "n.s."))
    pos = res.padj[res.padj > 0]; res["lg10p"] = -np.log10(res.padj.clip(lower=pos.min() if len(pos) else 1e-300))
    res.to_csv(out / "dge_results_long_annotated.csv", index=False)
    return res


def wide_table(res, out_dir):
    """legacy wide layout: contrast_<n>_<stat>_<contrast> columns"""
    parts = []
    for i, c in enumerate(res.contrast.unique(), 1):
        d = res[res.contrast == c].set_index("gene")[["logFC", "padj", "lg10p", "baseMean"]]
        d.columns = [f"contrast_{i}_{k}_{c}" for k in d.columns]; parts.append(d)
    w = pd.concat(parts, axis=1).reset_index(names="gene") if parts else pd.DataFrame()
    w.to_csv(Path(out_dir) / "dge_results_wide.csv", index=False); return w


def read_gmt(path):
    return {l.split("\t")[0]: set(l.rstrip("\n").split("\t")[2:]) for l in open(path)}


def ora(res, gene_set_files, out_dir, min_size=10, max_size=500, min_hits=5):
    """hypergeometric over-representation of Up / Down genes per contrast; universe = genes tested in the contrast"""
    from scipy.stats import hypergeom, false_discovery_control
    gmts = {k: read_gmt(v) for k, v in gene_set_files.items()}; out = []
    for c, d in res.groupby("contrast"):
        uni = set(d.gene)
        for direction in ("Up", "Down"):
            hits = set(d.gene[d.DGE_Status == direction])
            if len(hits) < min_hits: continue
            for coll, sets in gmts.items():
                rows = []
                for n, gs in sets.items():
                    g = gs & uni
                    if not (min_size <= len(g) <= max_size): continue
                    k = len(g & hits)
                    if k == 0: continue
                    rows.append(dict(contrast=c, direction=direction, collection=coll, gene_set=n, set_size=len(g), overlap=k, n_de=len(hits),
                                     fold_enrichment=(k / len(hits)) / (len(g) / len(uni)), pval=hypergeom.sf(k - 1, len(uni), len(g), len(hits)),
                                     genes=",".join(sorted(g & hits))))
                if rows:
                    r = pd.DataFrame(rows); r["padj"] = false_discovery_control(r.pval.values); out.append(r)
    o = pd.concat(out) if out else pd.DataFrame(columns=["contrast", "direction", "collection", "gene_set", "padj"])
    o.to_csv(Path(out_dir) / "ora_results.csv", index=False); return o


def volcano_ma(d, title="", up_label="up", down_label="down", n_labels=10):
    """volcano + MA plot (matplotlib) for one contrast of the annotated table"""
    import matplotlib.pyplot as plt
    col = np.where(d.DGE_Status == "Up", "#B2182B", np.where(d.DGE_Status == "Down", "#2166AC", "#BEBEBE"))
    lab = d[d.DGE_Status != "n.s."].nsmallest(n_labels, "pval")
    fv, ax = plt.subplots(figsize=(7, 5.5)); ax.scatter(d.logFC, d.lg10p, c=col, s=6, linewidths=0)
    for _, r in lab.iterrows(): ax.annotate(r.gene, (r.logFC, r.lg10p), fontsize=7)
    cut = float(d.lfc_cut.iloc[0]); ax.axvline(cut, ls=":", c="grey"); ax.axvline(-cut, ls=":", c="grey"); ax.axhline(-np.log10(0.05), ls=":", c="grey")
    ax.set_xlabel("log fold change"); ax.set_ylabel("-log10 padj"); ax.set_title(f"{title} (red: {up_label}, blue: {down_label})", loc="left")
    fm, ax = plt.subplots(figsize=(7, 5.5)); ax.scatter(np.log10(d.baseMean + 1), d.logFC, c=col, s=6, linewidths=0); ax.axhline(0, c="black", lw=0.6)
    ax.set_xlabel("log10 mean normalised count"); ax.set_ylabel("log fold change"); ax.set_title(f"{title}: MA plot", loc="left")
    return fv, fm
