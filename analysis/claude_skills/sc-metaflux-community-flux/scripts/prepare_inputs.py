"""prepare_inputs.py - METAFlux community-model inputs from an AnnData (skill sc-metaflux-community-flux).

Run as a cluster job / notebook chapter on the HPC cluster (default: Crick NEMO), not in an interactive sandbox.
    from prepare_inputs import prepare_metaflux_inputs
    summary, samples = prepare_metaflux_inputs(adata, params["metaflux"], run_dir)

Parameters (design-file section "metaflux", see params.yaml): group_col, sample_col, condition_col,
batch_col (optional), subject_col (optional), layer, compartments, medium, n_bootstrap, seed,
min_cells_group, min_cells_sample, array_parallel.
samples.csv columns: sample, condition, batch, subject, n_cells, groups (batch/subject empty when not set).
"""
import gzip, json, pathlib
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp


def prepare_metaflux_inputs(adata, p, run_dir):
    run = pathlib.Path(run_dir); (run / "inputs").mkdir(parents=True, exist_ok=True)
    comps = list(p["compartments"])
    cmap = {ct: c for c, cts in p["compartments"].items() for ct in cts}
    o = adata.obs.copy()
    o["mf_compartment"] = o[p["group_col"]].astype(str).map(cmap)
    unmapped = sorted(set(o[p["group_col"]].astype(str)) - set(cmap))
    if unmapped: print("cell types without compartment (excluded):", unmapped)
    sc, cc = p.get("sample_col", "sampleName"), p["condition_col"]
    bc, uc = p.get("batch_col"), p.get("subject_col")
    meta_cols = [c for c in (cc, bc, uc) if c]
    cnt = pd.crosstab(o[sc], o.mf_compartment).reindex(columns=comps, fill_value=0)
    meta = o.groupby(sc, observed=True)[meta_cols].first()
    keep = cnt.where(cnt >= p["min_cells_group"], 0)
    ok = keep.sum(axis=1) >= p["min_cells_sample"]
    frac = keep.div(keep.sum(axis=1).replace(0, np.nan), axis=0)
    summary = (cnt.add_prefix("cells_").join(frac.round(4).add_prefix("fraction_")).join(meta)
               .assign(modelled=ok, compartments=(keep > 0).sum(axis=1)).reset_index())
    summary.to_csv(run / "sample_compartments.csv", index=False)
    L = adata.layers[p.get("layer", "lognorm")]
    X = L.tocsr() if sp.issparse(L) else sp.csr_matrix(L)
    genes = adata.var_names.astype(str).tolist(); rows = []
    for s in keep.index[ok]:
        present = [c for c in comps if keep.loc[s, c] > 0]
        m = ((o[sc] == s) & o.mf_compartment.isin(present)).values
        d = run / "inputs" / str(s); d.mkdir(parents=True, exist_ok=True)
        with gzip.open(d / "X.mtx.gz", "wb") as fh:
            scipy.io.mmwrite(fh, X[m].T.tocoo())                      # genes x cells
        (d / "genes.txt").write_text("\n".join(genes) + "\n")
        (d / "groups.txt").write_text("\n".join(present) + "\n")     # model order of the compartments
        pd.DataFrame({"cell": adata.obs_names[m], "group": o.mf_compartment.values[m]}).to_csv(d / "cells.csv", index=False)
        rows.append(dict(sample=s, condition=meta.loc[s, cc],
                         batch=meta.loc[s, bc] if bc else "", subject=meta.loc[s, uc] if uc else "",
                         n_cells=int(m.sum()), groups=";".join(present)))
    samples = pd.DataFrame(rows); samples.to_csv(run / "samples.csv", index=False)
    json.dump(dict(medium=p["medium"], n_bootstrap=p["n_bootstrap"], seed=p["seed"], compartments=comps,
                   min_cells_group=p["min_cells_group"], min_cells_sample=p["min_cells_sample"],
                   group_col=p["group_col"], sample_col=sc, condition_col=cc, reference=p.get("reference"),
                   batch_col=bc, subject_col=uc, layer=p.get("layer", "lognorm")),
              open(run / "run_params.json", "w"), indent=1)
    print(f"samples modelled: {int(ok.sum())} of {len(ok)}; compartments per sample:",
          (keep[ok] > 0).sum(axis=1).value_counts().sort_index().to_dict())
    print("cluster array job: sbatch --array=1-%d%%%d --export=ALL,RUN_DIR=%s metaflux_array.sh"
          % (len(rows), p.get("array_parallel", 20), run))
    return summary, samples
