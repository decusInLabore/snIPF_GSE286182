"""Timing diagnostic 2: BBKNN + UMAP and scANVI on the geosketch (no project object is modified)."""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "lib"))
os.chdir(os.path.join(os.path.dirname(__file__), "..", "..", "01_main_analysis"))
from snipf632 import *
patch_scanpy_neighbors(); patch_umap_contiguous()
import scanpy as sc, anndata as ad, bbknn, scvi, torch
d, s = load_ipf_design(); a, _ = load_input(d, ROOT, use_geosketch=True)
def T(msg, t0): print(f"{msg}: {time.time()-t0:.1f} s", flush=True)
print(a.obs.sampleName.value_counts().describe(), flush=True)
bb = ad.AnnData(obs=a.obs[["sampleName"]].copy(), obsm={"X_pca": a.obsm["X_pca"]})
t0 = time.time(); bbknn.bbknn(bb, batch_key="sampleName", use_rep="X_pca", n_pcs=30, neighbors_within_batch=3); T("bbknn graph", t0)
print("edges", bb.obsp["connectivities"].nnz, flush=True)
t0 = time.time(); sc.tl.umap(bb, random_state=0, maxiter=20); T("umap on bbknn graph, 20 epochs", t0)
t0 = time.time(); sc.pp.neighbors(a, use_rep="X_pca", key_added="nn_t", random_state=0); T("neighbors X_pca", t0)
t0 = time.time(); sc.tl.umap(a, neighbors_key="nn_t", random_state=0, maxiter=20); T("umap X_pca 20 epochs", t0)
hvg = a.var_names[a.var.highly_variable]; hv = a[:, hvg].copy(); hv.layers["ci"] = hv.layers["decontX_counts"].copy(); hv.layers["ci"].data = np.round(hv.layers["ci"].data)
torch.set_num_threads(8)
scvi.model.SCVI.setup_anndata(hv, layer="ci", batch_key="sampleName", categorical_covariate_keys=["meta_Dataset"])
m = scvi.model.SCVI(hv, n_latent=30, n_layers=2); m.train(max_epochs=1, accelerator="cpu", batch_size=512)
l = scvi.model.SCANVI.from_scvi_model(m, unlabeled_category="Unknown", labels_key="cta_author_harmonised")
t0 = time.time(); l.train(max_epochs=1, n_samples_per_label=100, accelerator="cpu", batch_size=512); T("scANVI 1 epoch", t0)
t0 = time.time(); p = l.predict(soft=True); T("scANVI predict", t0)
print("DONE", flush=True)
