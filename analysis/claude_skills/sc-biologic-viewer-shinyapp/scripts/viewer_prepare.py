"""viewer_prepare.py - AnnData -> viewer AnnData -> Seurat .rds for biologicViewerSC (skill sc-biologic-viewer-shinyapp).
Self-contained: needs anndata, numpy, pandas, pyyaml, geosketch (only if a sketch is drawn), anndata2ri + rpy2 (rds).

    import yaml, viewer_prepare as vp
    P = yaml.safe_load(open("params.yaml"))["viewer"]
    a = vp.load_object(P)                       # full or geosketch (P["use_geosketch"], default True / 50k cells)
    va = vp.viewer_anndata(a, P)                # counts layer, coordinates as metadata columns, cleaned obs
    vp.to_seurat_rds(va, "viewer_input.rds")    # then R: scripts/viewer_build.R
"""
import re
import numpy as np
import pandas as pd

def load_object(P):
    import anndata as ad
    a = ad.read_h5ad(P["input_h5ad"])
    n = int(P.get("geosketch_n", 50000))
    if P.get("use_geosketch", True) and a.n_obs > n:
        from geosketch import gs
        X = np.asarray(a.obsm[P.get("geosketch_basis", "X_pca")])
        idx = sorted(gs(X, n, replace=False, seed=int(P.get("geosketch_seed", 42))))
        a = a[idx].copy()
        print(f"geosketch: {a.n_obs:,} cells drawn on {P.get('geosketch_basis', 'X_pca')}")
    else:
        print(f"{'full object' if not P.get('use_geosketch', True) else 'object already <= sketch size'}: {a.n_obs:,} cells")
    return a

def viewer_anndata(a, P):
    """counts in X and layers['counts']; every 2-D embedding as <name>_1/<name>_2 obs columns (duplicates once);
    tSNE_1/2, PC_1..n; obs columns in P['drop_obs'] removed; cellID column."""
    import anndata as ad
    layer = P.get("counts_layer", "counts")
    X = a.layers[layer] if layer in a.layers else a.X
    v = ad.AnnData(X=X.copy(), obs=a.obs.copy(), var=pd.DataFrame(index=a.var_names.astype(str)))
    v.layers["counts"] = v.X.copy()
    seen = {}
    for name, key in (P.get("umaps") or {"UMAP": "X_umap"}).items():
        if key not in a.obsm:
            print("embedding not found:", key); continue
        e = np.asarray(a.obsm[key])[:, :2]
        if any(np.allclose(e, s) for s in seen.values()):
            print(key, "identical to an embedding already written - skipped"); continue
        v.obs[f"{name}_1"], v.obs[f"{name}_2"] = e[:, 0], e[:, 1]; seen[name] = e
    if P.get("tsne") and P["tsne"] in a.obsm:
        e = np.asarray(a.obsm[P["tsne"]]); v.obs["tSNE_1"], v.obs["tSNE_2"] = e[:, 0], e[:, 1]
    if P.get("pca") in a.obsm:            # kept as a reduction (<= 50 dims): seuratObjectToViewer needs >= 1 reduction
        v.obsm["X_pca"] = np.asarray(a.obsm[P["pca"]])[:, : int(P.get("n_pcs", 30))]
    v.obs = v.obs.drop(columns=[c for c in P.get("drop_obs", []) if c in v.obs.columns])
    v.obs["cellID"] = v.obs_names.astype(str)
    split = P.get("default_split")
    if split and split not in v.obs.columns:
        raise KeyError(f"default_split column {split} not in obs")
    if "UMAP_1" not in v.obs.columns:
        print("WARNING: no UMAP_1/UMAP_2 columns - the app starts on UMAP_1/UMAP_2; name the default embedding 'UMAP'")
    print(f"viewer object: {v.n_obs:,} cells x {v.n_vars:,} genes, {v.obs.shape[1]} metadata columns")
    return v

def to_seurat_rds(v, rds):
    """AnnData -> SingleCellExperiment (anndata2ri) -> Seurat (as.Seurat, counts = 'counts') -> saveRDS."""
    import anndata2ri, rpy2.robjects as ro
    v = v.copy()
    for df in (v.obs, v.var):
        for c in df.columns:
            if hasattr(df[c], "cat") or df[c].dtype == object or df[c].dtype == bool:
                df[c] = df[c].astype(str).astype("category")
    v.uns.clear(); v.obsp = {}; v.varm = {}
    v.obsm = {k: np.asarray(x) for k, x in v.obsm.items() if k == "X_pca"}
    anndata2ri.activate()
    try:
        sce = anndata2ri.py2rpy(v)
    finally:
        anndata2ri.deactivate()
    ro.globalenv["_sce_tmp"] = sce
    ro.r(f'''suppressMessages(library(Seurat))
      seu <- as.Seurat(`_sce_tmp`, counts = "counts", data = NULL)
      saveRDS(seu, file = "{rds}"); rm(`_sce_tmp`, seu); invisible(gc())''')
    print("written:", rds)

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
