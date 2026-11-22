"""milo_io.py - python half of sc-milo-differential-abundance (self-contained): inputs for miloR, results, plots.

    import milo_io as mi
    P = mi.load_params("design.yaml", "milo")
    mi.write_inputs(adata, P, out_dir)                    # cells / embedding / sample sheet CSVs
    # R: source("milo_da.R"); run_milo(out_dir, k, d, prop, num, den, covariates, alpha, mixed, max_lfc, n_cpu)
    da, edges = mi.read_results(out_dir, adata, P)        # adds UMAP coordinates of the index cells
    figs = mi.plots(da, edges, P, celltype_colors)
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


def write_inputs(adata, P, out_dir):
    """cells (barcode, sample, celltype), embedding (barcode + dims), sample sheet (sample, group, covariates)"""
    out = Path(out_dir); out.mkdir(parents=True, exist_ok=True)
    if P["embedding"] not in adata.obsm:
        raise KeyError(f"{P['embedding']} not in obsm - compute the integrated embedding on this object first")
    emb = np.asarray(adata.obsm[P["embedding"]]); d = int(P.get("d") or emb.shape[1])
    cells = pd.DataFrame({"barcode": adata.obs_names.astype(str), "sampleName": adata.obs[P["sample"]].astype(str).values,
                          "celltype": adata.obs[P["celltype"]].astype(str).values})
    cells.to_csv(out / "milo_input_cells.csv", index=False)
    pd.DataFrame(emb[:, :d], index=pd.Index(cells.barcode, name="barcode"), columns=[f"dim{i + 1}" for i in range(d)]).to_csv(
        out / "milo_input_embedding.csv", float_format="%.6g")
    cov = list(P.get("covariates") or [])
    sheet = adata.obs[[P["sample"], P["factor"]] + cov].astype(str).drop_duplicates(P["sample"]).rename(columns={P["sample"]: "sampleName", P["factor"]: "group"})
    sheet = sheet[sheet.group.isin([P["numerator"], P["denominator"]])]; sheet.to_csv(out / "milo_sample_sheet.csv", index=False)
    return d


def read_results(out_dir, adata, P):
    out = Path(out_dir)
    da = pd.read_csv(out / "milo_da_results.csv"); edges = pd.read_csv(out / "milo_nhood_graph_edges.csv")
    xy = pd.DataFrame(np.asarray(adata.obsm[P["umap"]])[:, :2], index=adata.obs_names.astype(str), columns=["x", "y"]).loc[da.index_cell.astype(str)].values
    da["x"], da["y"] = xy[:, 0], xy[:, 1]
    return da, edges


def plots(da, edges, P, celltype_colors=None, up_col="#C669FF", down_col="#3264B9"):
    """returns dict of matplotlib figures: size_hist, graph_celltype, graph_logfc, beeswarm, volcano_ma"""
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    figs = {}; alpha = P["spatial_fdr"]; dd = da.set_index("Nhood")
    cc = dict(celltype_colors or {}); cc.setdefault("Mixed", "#D9D9D9")
    f, ax = plt.subplots(figsize=(7, 4)); ax.hist(da.nhood_size, bins=50, color="#4066AA")
    ax.set_xlabel("cells per neighbourhood"); ax.set_ylabel("neighbourhoods"); figs["size_hist"] = f
    e = edges[edges.weight >= edges.weight.quantile(0.5)]
    seg = np.stack([dd.loc[e["from"].values, ["x", "y"]].values, dd.loc[e["to"].values, ["x", "y"]].values], axis=1)
    s = 4 + 40 * dd.nhood_size / dd.nhood_size.max()
    for key in ("celltype", "logfc"):
        f, ax = plt.subplots(figsize=(9, 7.5)); ax.add_collection(LineCollection(seg, colors="grey", linewidths=0.15, alpha=0.25, zorder=1))
        if key == "celltype":
            ax.scatter(dd.x, dd.y, s=s, c=dd.celltype.map(cc).fillna("#BEBEBE"), edgecolors="grey", linewidths=0.2, zorder=2)
        else:
            v = np.where(dd.DA != "n.s.", dd.logFC, 0); lim = max(1e-6, np.abs(v).max())
            sc = ax.scatter(dd.x, dd.y, s=s, c=v, cmap="RdBu_r", vmin=-lim, vmax=lim, edgecolors="grey", linewidths=0.2, zorder=2)
            plt.colorbar(sc, ax=ax, shrink=0.6, label=f"logFC (SpatialFDR < {alpha}; n.s. = 0)")
        ax.set_xticks([]); ax.set_yticks([]); figs[f"graph_{key}"] = f
    order = da.groupby("celltype").logFC.median().sort_values().index.tolist()
    col = np.where(da.DA == "up", up_col, np.where(da.DA == "down", down_col, "#BBBBBB"))
    f, ax = plt.subplots(figsize=(8, max(6, 0.25 * len(order))))
    yy = da.celltype.map({c: i for i, c in enumerate(order)}).values + np.random.default_rng(0).uniform(-0.3, 0.3, len(da))
    ax.scatter(da.logFC, yy, c=col, s=6, linewidths=0); ax.axvline(0, c="black", lw=0.6)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=7); ax.set_xlabel("log fold change"); figs["beeswarm"] = f
    f, axs = plt.subplots(1, 3, figsize=(16, 4.5))
    axs[0].scatter(da.logFC, -np.log10(da.SpatialFDR.clip(lower=1e-10)), c=col, s=5, linewidths=0); axs[0].axhline(-np.log10(alpha), c="#E3001A", ls="--", lw=0.7)
    axs[0].set_xlabel("logFC"); axs[0].set_ylabel("-log10 SpatialFDR")
    axs[1].scatter(da.logCPM, da.logFC, c=col, s=5, linewidths=0); axs[1].axhline(0, c="black", lw=0.6); axs[1].set_xlabel("logCPM"); axs[1].set_ylabel("logFC")
    axs[2].hist(da.PValue.dropna(), bins=40, color="#707173"); axs[2].set_xlabel("P value"); figs["volcano_ma"] = f
    return figs


def per_celltype(da):
    return da.groupby("celltype").agg(n_nhoods=("Nhood", "size"), n_DA_up=("DA", lambda x: int((x == "up").sum())),
                                      n_DA_down=("DA", lambda x: int((x == "down").sum())), median_logFC=("logFC", "median"),
                                      min_SpatialFDR=("SpatialFDR", "min")).reset_index().sort_values("median_logFC")
