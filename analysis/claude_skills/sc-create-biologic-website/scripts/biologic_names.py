"""biologic_names.py - project id suggestion, DGE column names and plot links for a BioLOGIC website
(skill sc-create-biologic-website). Self-contained: pandas, numpy.

BioLOGIC gene-table column prefixes read by the website (GeneView, VennView, 2D scatterplot):
  contrast_<i>_logFC_<name>   log2 fold change        volcano x, MA y
  contrast_<i>_padj_<name>    adjusted p value        (VennView slider)
  contrast_<i>_lg10p_<name>   -log10(padj)            volcano y
  add_MA_cts_MA_Avg_<name>    mean log expression     MA x
  norm_counts_*  (expression per sample / cell type), add_counts_* (extra plotting columns), count_cut_off,
  contrast_X_logFC_Expressed_in_N_Percent_Cells, logFC_cut_off.
Use dge_columns() for BOTH the table upload and the report links so they cannot diverge.
"""
import html, re
import numpy as np
import pandas as pd

def suggest_project_id(folder_name, max_len=10):
    """Project id suggestion from the project folder name (the analyst confirms it):
    1. an upper-case acronym (2-6 letters, not GSE...) + the project number:  632_snRNAseq_IPF_GSE286182 -> IPF632 (project 632 sets SNIPF632 explicitly in the design yaml)
    2. else the last descriptive word if it fits:  690_..._trajectory_hepcholpsc -> hepcholpsc
    3. else first descriptive word + number, truncated. Always <= max_len, letters/digits/underscore."""
    parts = [p for p in re.split(r"[^A-Za-z0-9]+", folder_name) if p]
    num = next((p for p in parts if p.isdigit()), "")
    stop = {"scrnaseq", "snrnaseq", "rnaseq", "sc", "sn", "integration", "analysis", "project", "data", "and", "the"}
    words = [p for p in parts if not p.isdigit() and p.lower() not in stop and not re.match(r"^GSE\d+$", p, re.I)]
    acr = [w for w in words if re.fullmatch(r"[A-Z]{2,6}", w)]
    if acr:
        cand = (acr[0] + num)[:max_len]
    elif words and len(words[-1]) <= max_len:
        cand = words[-1]
    else:
        stem = (words[0] if words else "proj")[: max(1, max_len - len(num))]
        cand = stem + num
    return re.sub(r"[^A-Za-z0-9_]", "", cand)[:max_len]

def dge_columns(contrasts, project_id, site_url="https://biologic.crick.ac.uk", max_len=63):
    """contrasts: DataFrame (ordered) with column 'contrast' and optionally group_a / group_b ('<celltype>|<condition>').
    Returns one row per contrast with index i, column names, celltype and volcano / MA scatterplot URLs.
    Too long names: drop the repeated cell type of the reference group, then truncate."""
    rows = []
    for i, r in enumerate(contrasts.to_dict("records"), 1):
        pre = max(len(f"contrast_{i}_lg10p_"), len("add_MA_cts_MA_Avg_"))
        name = re.sub(r"[^A-Za-z0-9_]", "_", str(r["contrast"]))
        ga, gb = str(r.get("group_a", "")), str(r.get("group_b", ""))
        if pre + len(name) > max_len and "|" in ga and "|" in gb:
            (ca, da), (cb, db) = ga.split("|", 1), gb.split("|", 1)
            if ca == cb:
                name = re.sub(r"[^A-Za-z0-9_]", "_", f"DGE_{ca}_{da}_vs_{db}")
        name = name[: max_len - pre]
        d = dict(contrast=r["contrast"], index=i, celltype=ga.split("|")[0] if "|" in ga else None, db_name=name,
                 logFC=f"contrast_{i}_logFC_{name}", padj=f"contrast_{i}_padj_{name}",
                 lg10p=f"contrast_{i}_lg10p_{name}", ma=f"add_MA_cts_MA_Avg_{name}")
        base = f"{site_url.rstrip('/')}/{project_id}/scatterplot"
        d["volcano_url"] = f"{base}?x_axis={d['logFC']}&y_axis={d['lg10p']}"
        d["ma_url"] = f"{base}?x_axis={d['ma']}&y_axis={d['logFC']}"
        rows.append(d)
    out = pd.DataFrame(rows)
    cols = out[["logFC", "padj", "lg10p", "ma"]].values.ravel()
    if len(set(cols)) != len(cols) or max(map(len, cols)) > max_len:
        raise ValueError("BioLOGIC column names not unique or too long")
    return out

def tested_contrasts(dge_dir):
    """contrasts.csv rows whose status in dge_contrast_info.csv is 'ok' (order of contrasts.csv)."""
    con = pd.read_csv(f"{dge_dir}/contrasts.csv")
    try:
        info = pd.read_csv(f"{dge_dir}/dge_contrast_info.csv")
        con = con[con.contrast.isin(info.loc[info.status == "ok", "contrast"])]
    except FileNotFoundError:
        pass
    return con.reset_index(drop=True)

def dge_wide_table(long, cols, gene="gene", lfc="logFC", padj="padj"):
    """long DGE table (gene, logFC, padj, contrast) -> one row per gene with the BioLOGIC columns.
    padj 0 -> smallest non-zero padj before -log10; untested genes: logFC 0, padj 1, lg10p 0."""
    wide = None
    for r in cols.itertuples(index=False):
        d = long.loc[long.contrast == r.contrast, [gene, lfc, padj]].dropna(subset=[lfc]).copy()
        pmin = d.loc[d[padj] > 0, padj].min()
        d[padj] = d[padj].fillna(1.0).clip(lower=pmin)
        d["lg10p"] = -np.log10(d[padj])
        d = d.rename(columns={gene: "gene", lfc: r.logFC, padj: r.padj, "lg10p": r.lg10p})
        wide = d if wide is None else wide.merge(d, on="gene", how="outer")
    for r in cols.itertuples(index=False):
        wide[r.logFC] = wide[r.logFC].fillna(0); wide[r.padj] = wide[r.padj].fillna(1); wide[r.lg10p] = wide[r.lg10p].fillna(0)
    return wide

def legend_links(row, kind="volcano", text="here"):
    """sentence for a figure legend linking to the interactive BioLOGIC plot (kind volcano | ma)"""
    url = row["volcano_url"] if kind == "volcano" else row["ma_url"]
    what = "volcano" if kind == "volcano" else "MA"
    return f' An interactive version of this {what} plot is available on the BioLOGIC website <a href="{html.escape(url)}" target="_blank">{text}</a>.'

def ma_columns(adata, cols, contrasts, condition_col, layer=None, default_celltype_col=None):
    """MA x axis per contrast: mean log expression of the cells of the contrast's two groups, log1p(mean(expm1(lognorm)))
    (= Seurat AggregateExpression). contrasts: DataFrame with contrast, group_a, group_b ('<celltype>|<condition>') and
    celltype_col (column of obs defining the groups; sub-type contrasts may use other label columns than the main
    cell-type column). Returns gene x MA-column DataFrame to merge into the DGE wide table."""
    import scipy.sparse as sp
    X = adata.layers[layer] if layer else adata.X
    X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
    E = X.copy(); E.data = np.expm1(E.data)
    con = contrasts.set_index("contrast")
    out = pd.DataFrame({"gene": adata.var_names.astype(str)})
    for r in cols.itertuples(index=False):
        c = con.loc[r.contrast]; col = c.get("celltype_col", default_celltype_col)
        m = np.zeros(adata.n_obs, bool)
        for grp in (c.group_a, c.group_b):
            ct, cond = grp.split("|", 1)
            m |= ((adata.obs[col].astype(str) == ct) & (adata.obs[condition_col].astype(str) == cond)).values
        if not m.any(): raise ValueError(f"no cells for {r.contrast}")
        out[r.ma] = np.log1p(np.asarray(E[m].mean(axis=0)).ravel())
    return out
