"""sc_base.py - base conventions for single-cell / single-nuclei analyses (skill sc-rnaseq-base-skill).

scanpy first; Seurat only when an R method is needed (anndata -> Seurat one way only; R results come back as CSV).
Objects: <project_id>_full.h5ad and <project_id>_geosketch.h5ad always hold the LATEST state. Every analysis section
starts on the geosketch (USE_GEOSKETCH = True) and is re-run on the full object after review.
Paste into the notebook/chapter setup cell or import from this folder.
"""
import datetime, hashlib, json, os, re
from pathlib import Path
import numpy as np
import pandas as pd

HEX = re.compile(r"^#[0-9A-Fa-f]{6}([0-9A-Fa-f]{2})?$")

# ---------------------------------------------------------------------------------------------- design
def load_design(path):
    """design.yaml -> (design dict, samples DataFrame). The sample sheet path is relative to the yaml."""
    import yaml
    path = Path(path)
    d = yaml.safe_load(path.read_text())
    sheet = path.parent / d["samples_sheet"]
    samples = pd.read_csv(sheet, dtype=str) if sheet.exists() else pd.DataFrame()
    missing = [k for k, v in _walk(d) if isinstance(v, str) and v.strip().upper().startswith("ASK")]
    if missing:
        print("design: values still to be provided by the analyst ->", ", ".join(missing))
    return d, samples

def _walk(d, prefix=""):
    for k, v in d.items():
        if isinstance(v, dict):
            yield from _walk(v, f"{prefix}{k}.")
        else:
            yield f"{prefix}{k}", v

def object_paths(design, root):
    o = design["objects"]; base = Path(root) / o["dir"]
    return base / o["full"], base / o["geosketch"]

# ---------------------------------------------------------------------------------------------- input toggle
def load_input(design, root, use_geosketch=None, backed=None):
    """Load the latest object. use_geosketch=None -> design objects.use_geosketch (default True)."""
    import anndata as ad
    full, sk = object_paths(design, root)
    use = design["objects"].get("use_geosketch", True) if use_geosketch is None else use_geosketch
    p = sk if use else full
    a = ad.read_h5ad(p, backed=backed)
    print(f"input: {'GEOSKETCH' if use else 'FULL'} object {p.name}: {a.n_obs:,} cells x {a.n_vars:,} genes")
    return a, use

# ---------------------------------------------------------------------------------------------- geosketch
def make_geosketch(adata, n=50000, basis="X_pca", seed=42):
    """Geometric sketch of n cells on `basis`. Returns a COPY of the subset: every obsm/layers/obs column is kept
    unchanged (no embedding is recomputed). The full object gets obs['in_geosketch']."""
    from geosketch import gs
    if adata.n_obs <= n:
        idx = np.arange(adata.n_obs)
    else:
        if basis not in adata.obsm:
            raise KeyError(f"{basis} missing - compute it on the full object first")
        idx = np.sort(np.asarray(gs(np.asarray(adata.obsm[basis]), n, replace=False, seed=seed)))
    adata.obs["in_geosketch"] = False
    adata.obs.iloc[idx, adata.obs.columns.get_loc("in_geosketch")] = True
    sk = adata[idx].copy()
    sk.uns["geosketch"] = dict(n=int(len(idx)), n_full=int(adata.n_obs), basis=basis, seed=int(seed),
                               date=datetime.date.today().isoformat())
    return sk

def sketch_from_full(full, sketch_cells):
    """Refresh the geosketch from the LATEST full object, keeping the same cells (after a full run)."""
    keep = full.obs_names.intersection(pd.Index(sketch_cells))
    sk = full[keep].copy(); sk.uns["geosketch"] = dict(full.uns.get("geosketch", {}), refreshed_from_full=True)
    return sk

# ---------------------------------------------------------------------------------------------- default UMAP
def set_default_reduction(adata, key, note=""):
    """Copy the selected best embedding to obsm['X_umap'] (the default slot) and record which one it is."""
    if key not in adata.obsm:
        raise KeyError(key)
    if key != "X_umap":
        adata.obsm["X_umap"] = np.asarray(adata.obsm[key]).copy()
    hist = json.loads(adata.uns.get("default_reduction_history", "[]"))      # JSON string: h5ad-safe
    hist.append(dict(source=key, date=datetime.date.today().isoformat(), note=note))
    adata.uns["default_reduction"] = key; adata.uns["default_reduction_history"] = json.dumps(hist)
    print(f"default reduction: obsm['X_umap'] <- obsm['{key}']")

# ---------------------------------------------------------------------------------------------- conventions
def add_sample_colors(adata, colour_csv):
    """sampleColor (and groupColor) from the project colour sheet (general-figure-and-sample-styles-skill)."""
    cols = pd.read_csv(colour_csv, dtype=str).set_index("sampleName")
    s = adata.obs["sampleName"].astype(str)
    adata.obs["sampleColor"] = s.map(cols["sampleColor"]).values
    if "groupColor" in cols: adata.obs["groupColor"] = s.map(cols["groupColor"]).values
    missing = sorted(set(s[adata.obs["sampleColor"].isna()]))
    if missing: raise ValueError(f"no colour for samples: {missing[:10]}")

def add_cluster_colors(adata, palette=None, cluster="clusterName"):
    """clusterColor per clusterName (explicit palette dict wins; otherwise a stable qualitative palette)."""
    import matplotlib as mpl
    levels = list(pd.Categorical(adata.obs[cluster]).categories)
    if palette is None:
        base = list(mpl.colormaps["tab20"].colors) + list(mpl.colormaps["tab20b"].colors) + list(mpl.colormaps["tab20c"].colors)
        palette = {c: mpl.colors.to_hex(base[i % len(base)]).upper() for i, c in enumerate(levels)}
    adata.obs["clusterColor"] = adata.obs[cluster].astype(str).map(palette).values
    adata.uns[f"{cluster}_colors"] = [palette[c] for c in levels]          # scanpy uses these directly

def check_conventions(adata, strict=True):
    """sampleName/sampleColor/clusterName/clusterColor present, hex, one colour per name; lists cta_ columns."""
    issues = []
    for name, col in (("sampleName", "sampleColor"), ("clusterName", "clusterColor")):
        if name not in adata.obs: issues.append(f"missing obs['{name}']"); continue
        if col not in adata.obs: issues.append(f"missing obs['{col}']"); continue
        bad = adata.obs[col].dropna().astype(str).map(lambda v: not HEX.match(v))
        if bad.any(): issues.append(f"{col}: non-hex values {sorted(set(adata.obs.loc[bad[bad].index, col]))[:5]}")
        per = adata.obs.groupby(name, observed=True)[col].nunique()
        if (per > 1).any(): issues.append(f"{col}: >1 colour for {list(per[per > 1].index[:5])}")
    if "X_umap" not in adata.obsm: issues.append("missing obsm['X_umap'] (default reduction)")
    cta = [c for c in adata.obs.columns if c.startswith("cta_")]
    print(f"conventions: {'OK' if not issues else 'ISSUES'}; default reduction = {adata.uns.get('default_reduction', '?')}; "
          f"cta_ columns: {cta}")
    for i in issues: print("  -", i)
    if issues and strict: raise ValueError("; ".join(issues))
    return issues

# ---------------------------------------------------------------------------------------------- save latest
def save_latest(adata, design, root, which, notebook, manifest=None):
    """Write the LATEST object under its fixed name (which = 'full' | 'geosketch'), with md5 next to it and a row
    in <objects dir>/h5ad_md5_manifest.tsv (date, file, md5, size, cells, genes, notebook, sketch flag)."""
    full, sk = object_paths(design, root)
    p = full if which == "full" else sk
    p.parent.mkdir(parents=True, exist_ok=True)
    adata.uns["last_written_by"] = json.dumps(dict(notebook=notebook, which=which,
                                                   date=datetime.datetime.now().isoformat(timespec="seconds")))
    tmp = p.with_suffix(".h5ad.tmp")
    try:
        adata.write_h5ad(tmp); os.replace(tmp, p)              # atomic: the old latest object stays until success
    finally:
        if tmp.exists(): tmp.unlink()
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b""): h.update(chunk)
    md5 = h.hexdigest(); (Path(str(p) + ".md5")).write_text(f"{md5}  {p.name}\n")
    man = Path(manifest) if manifest else p.parent / "h5ad_md5_manifest.tsv"
    new = not man.exists()
    with open(man, "a") as fh:
        if new: fh.write("date\tfile\tmd5\tsize_bytes\tn_cells\tn_genes\tnotebook\twhich\n")
        fh.write(f"{datetime.datetime.now().isoformat(timespec='seconds')}\t{p.name}\t{md5}\t{p.stat().st_size}\t"
                 f"{adata.n_obs}\t{adata.n_vars}\t{notebook}\t{which}\n")
    print(f"saved {which}: {p}  ({adata.n_obs:,} cells; md5 {md5})")
    return p, md5

# ---------------------------------------------------------------------------------------------- scanpy -> Seurat (one way)
def anndata_to_seurat_rds(adata, rds, counts_layer="counts", keep_obsm=("X_pca", "X_umap")):
    """Write a Seurat object (.rds) from an AnnData via anndata2ri + SingleCellExperiment (as in the project notebook
    template). One way only: Seurat objects are NEVER converted back to AnnData; R results return as CSV
    (export_seurat_results in sc_base.R -> import_r_results here)."""
    import anndata2ri, rpy2.robjects as ro
    a = adata.copy()
    if counts_layer in a.layers: a.layers["counts"] = a.layers[counts_layer]
    for c in a.obs.columns:                                   # categories as strings (anndata2ri limitation)
        if hasattr(a.obs[c], "cat"): a.obs[c] = a.obs[c].astype(str).astype("category")
    for c in a.var.columns:
        if hasattr(a.var[c], "cat"): a.var[c] = a.var[c].astype(str).astype("category")
    a.uns.clear(); a.obsp = {}; a.varm = {}
    for k in list(a.obsm): 
        if k not in keep_obsm: del a.obsm[k]
    anndata2ri.activate()
    try:
        sce = anndata2ri.py2rpy(a)
    finally:
        anndata2ri.deactivate()
    ro.globalenv["_sce_tmp"] = sce
    ro.r(f"""
      suppressMessages(library(Seurat))
      seu <- as.Seurat(`_sce_tmp`, counts = "counts", data = if ("X" %in% SummarizedExperiment::assayNames(`_sce_tmp`)) "X" else NULL)
      saveRDS(seu, file = "{rds}")
      rm(`_sce_tmp`); invisible(gc())
    """)
    print(f"Seurat object written: {rds} ({a.n_obs:,} cells)")

def import_r_results(adata, csv, cell_col="cell_id", prefix="", overwrite=False):
    """Bring results of an R package (exported from Seurat meta.data as CSV/TSV) into the AnnData obs by cell id."""
    sep = "\t" if str(csv).endswith((".tsv", ".txt")) else ","
    res = pd.read_csv(csv, sep=sep).set_index(cell_col)
    res.columns = [f"{prefix}{c}" for c in res.columns]
    clash = [c for c in res.columns if c in adata.obs.columns]
    if clash and not overwrite: raise ValueError(f"columns exist already (use prefix or overwrite=True): {clash}")
    n_in = adata.obs_names.isin(res.index).sum()
    for c in res.columns: adata.obs[c] = res[c].reindex(adata.obs_names).values
    print(f"imported {len(res.columns)} column(s) from {Path(csv).name}: {n_in:,}/{adata.n_obs:,} cells matched")
    if n_in < adata.n_obs: print(f"  NOTE: {adata.n_obs - n_in:,} cells without a value (NA)")
    return list(res.columns)

def import_r_embedding(adata, csv, key, cell_col="cell_id"):
    """Embedding computed in R (export_seurat_reduction) -> adata.obsm[key]; cells missing in R get NaN."""
    emb = pd.read_csv(csv).set_index(cell_col).reindex(adata.obs_names)
    adata.obsm[key] = emb.to_numpy(dtype=float)
    print(f"obsm['{key}'] <- {Path(csv).name}: {emb.shape[1]} dims, {emb.notna().all(axis=1).sum():,}/{adata.n_obs:,} cells")
