#!/usr/bin/env python3
"""run_scib.py - scib-metrics benchmark and graph-based metrics in a CLEAN python process (jax / XLA crashed with 'LLVM compilation error: Cannot
allocate memory' inside the rpy2/numba/torch notebook kernel on the 50,000-nucleus sketch).
  python run_scib.py <in.h5ad> <out_dir> <batch_key> <label_key> <n_jobs> <label_min> <variant>
Input: h5ad with obs[batch, label], obsm = the embeddings (names X_*), obsp['bbknn_distances_<variant>'] for BBKNN graphs, uns['reps'] = json {"method|variant": obsm key}.
Output: scib_scores_raw.csv, scib_metric_types.csv, graph_metrics_raw.csv, scib_labelset.json in <out_dir>."""
import sys, json, os
import numpy as np, pandas as pd, anndata as ad
inp, out, BATCH, LABEL, ncpu, label_min, VAR = sys.argv[1:8]; ncpu = int(ncpu); label_min = int(label_min)   # one cell-cycle variant per process (jax JIT code accumulates: >10 embeddings in one process failed)
out = os.path.join(out, VAR); os.makedirs(out, exist_ok=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from snipf632 import patch_umap_contiguous, patch_scib_umap
a = ad.read_h5ad(inp); REPS = {tuple(k.split("|")): v for k, v in json.loads(a.uns["reps"]).items() if k.split("|")[1] == VAR}
VARIANTS = [VAR]
nlab = a.obs[LABEL].astype(str).value_counts(); keep_labels = set(nlab[nlab >= label_min].index)
labd = a[a.obs[LABEL].astype(str).isin(keep_labels)].copy(); labd.obs[LABEL] = labd.obs[LABEL].astype(str).astype("category")
print(f"scib label set: {len(keep_labels)} of {len(nlab)} labels with >= {label_min} nuclei; excluded {sorted(set(nlab.index) - keep_labels)}; {labd.n_obs} nuclei", flush=True)
from scib_metrics.benchmark import Benchmarker
import scib_metrics
from scib_metrics.nearest_neighbors import NeighborsResults
from sklearn.neighbors import NearestNeighbors
patch_scib_umap()
bm = Benchmarker(labd, batch_key=BATCH, label_key=LABEL, embedding_obsm_keys=[v for (m, _), v in REPS.items() if m != "bbknn"],
                 pre_integrated_embedding_obsm_key=f"X_pca_{VAR}", n_jobs=ncpu)
bm.benchmark(); res = bm.get_results(min_max_scale=False)
res.loc["Metric Type"].to_csv(os.path.join(out, "scib_metric_types.csv"))
res.drop(index="Metric Type").astype(float).to_csv(os.path.join(out, "scib_scores_raw.csv")); print("scib done", flush=True)
K = 30
m_lab = a.obs[LABEL].astype(str).isin(keep_labels).values; keep = np.where(m_lab)[0]
lab_codes = a.obs[LABEL].astype(str).values[keep]; bat = a.obs[BATCH].astype(str).values[keep]
def nn_emb(X):
    d, i = NearestNeighbors(n_neighbors=K, n_jobs=ncpu).fit(X).kneighbors(X); return NeighborsResults(indices=i, distances=d.astype(np.float32))
def nn_graph(D):
    D = D.tocsr(); idx = np.zeros((D.shape[0], K), dtype=np.int64); dist = np.zeros((D.shape[0], K), dtype=np.float32)
    for i in range(D.shape[0]):
        s, e = D.indptr[i], D.indptr[i + 1]; c, v_ = D.indices[s:e], D.data[s:e]; o = np.argsort(v_)[: K - 1]
        c = np.concatenate([[i], c[o]]); v_ = np.concatenate([[0.0], v_[o]])
        if len(c) < K: c = np.pad(c, (0, K - len(c)), mode="edge"); v_ = np.pad(v_, (0, K - len(v_)), mode="edge")
        idx[i], dist[i] = c, v_
    return NeighborsResults(indices=idx, distances=dist)
grows = []
for v in VARIANTS:
    for m in ["unintegrated", "harmony", "bbknn", "scVI", "scANVI"]:
        nl = nn_graph(a.obsp[f"bbknn_distances_{v}"][keep][:, keep]) if m == "bbknn" else nn_emb(np.asarray(a.obsm[REPS[(m, v)]])[keep])
        def safe_metric(f, *args, **kw):
            try: return f(*args, **kw)
            except Exception as e: print(f"{m}/{v}: {getattr(f, '__name__', f)} failed: {type(e).__name__}", flush=True); return np.nan
        r = dict(method=m, variant=v, iLISI=float(safe_metric(scib_metrics.ilisi_knn, nl, bat)), cLISI=float(safe_metric(scib_metrics.clisi_knn, nl, lab_codes)),
                 graph_connectivity=float(safe_metric(scib_metrics.graph_connectivity, nl, lab_codes)), kBET=float(safe_metric(scib_metrics.kbet_per_label, nl, bat, lab_codes)))
        na = safe_metric(scib_metrics.nmi_ari_cluster_labels_leiden, nl, lab_codes, optimize_resolution=True, n_jobs=ncpu)
        r.update(NMI=float(na["nmi"]) if isinstance(na, dict) else np.nan, ARI=float(na["ari"]) if isinstance(na, dict) else np.nan); grows.append(r)
        print("graph metrics", m, v, flush=True)
pd.DataFrame(grows).to_csv(os.path.join(out, "graph_metrics_raw.csv"), index=False)
json.dump(dict(n_labels=len(keep_labels), n_labelled=int(labd.n_obs), excluded=sorted(set(nlab.index) - keep_labels)), open(os.path.join(out, "scib_labelset.json"), "w"))
print("SCIB_OK", flush=True)
